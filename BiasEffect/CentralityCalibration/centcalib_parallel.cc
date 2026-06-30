// Centrality calibration via SORTED weighted quantiles (no histogram CDF).
//
// Reads:  ../hadded/output_MB_merged.root  (TTree "tree")
// Writes:
//     Centrality_calib_nparcharged.txt   (kNcent+1 boundaries; widened extreme edges)
//     centcalib_output.root              (QA hists + projection in 1% cent bins)
//
// Procedure:
//   1. Single pass over MB tree → vector<E>{smeared_total, weight, pass_sel, smeared_pmt}
//   2. Sort vector ascending by smeared_total
//   3. Walk weighted CDF; boundary[k] = the smeared value at which cum_weight first
//      reaches (k/kNcent) * total_weight  (k = 1..kNcent-1)
//   4. Project to hcent_inclusive / hcent_eventsel via the same boundaries
//
// Widened outer edges: boundary[0] = -5, boundary[kNcent] = 400 (downstream safety buffer).
//
// Weight subtlety acknowledged: a single sample with weight > 1 can push cum past
// the target in one jump → tiny per-bin imbalance (≤ max_weight / total_weight ≈ 1e-8
// for current sample). Far smaller than histogram-snap quantization.

#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <string>
#include <cstdio>
#include <cmath>

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TRandom3.h"

using namespace std;

static const char  *kInputFile        = "../hadded/output_MB_merged.root";
static const char  *kInputTreeName    = "tree";
static const char  *kBoundariesTxt    = "Centrality_calib_nparcharged.txt";
static const char  *kFinalOutput      = "centcalib_output.root";
static const int    kNcent            = 100;
static const double kSigN0            = 0.15;     // sigma when true N = 0
static const double kSigPart          = 0.16;     // sqrt(N)*kSigPart for N>=1
static const double kFBCut            = 0.5;
static const int    kRngSeed          = 12345;
static const int    kPmtIndex         = 0;
static const int    kNPMT             = 128;
static const double kEdgeLo           = -5.0;     // widened lower buffer
static const double kEdgeHi           = 400.0;    // widened upper buffer
// QA histograms (NOT used for boundary derivation; only for plots)
static const int    kSmearNbins       = 4020;
static const double kSmearXmin        = -0.5;
static const double kSmearXmax        = 200.5;
static const int    kPmtNbins         = 600;
static const double kPmtXmin          = -0.5;
static const double kPmtXmax          = 29.5;

struct E {
    double smeared;       // total smeared nparcharged
    double weight;
    double smeared_pmt;   // single-PMT smeared (kPmtIndex)
    bool   pass_sel;      // smeared_f && smeared_b > kFBCut
};

// =====================================================================
// driver: single-threaded sort-based quantile calibration
// =====================================================================
void centcalib_parallel(int /*ignored_nthreads*/ = 1)
{
    // Open output FIRST so all subsequently-created histograms own it as their
    // directory; otherwise they'd attach to the input file and be lost on close.
    TFile *fout = new TFile(kFinalOutput, "RECREATE");

    TFile *fin = TFile::Open(kInputFile, "READ");
    if(!fin || fin->IsZombie()){
        cerr << "Cannot open " << kInputFile << endl;
        return;
    }
    TTree *t = (TTree*) fin->Get(kInputTreeName);
    if(!t){
        cerr << "Cannot find tree " << kInputTreeName << endl;
        fin->Close();
        return;
    }

    Int_t    nparcharged       = 0;
    Int_t    nparchargedf      = 0;
    Int_t    nparchargedb      = 0;
    Int_t    nparcharged_pmt[kNPMT] = {0};
    Double_t weight            = 1.0;

    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("nparcharged",      1);
    t->SetBranchStatus("nparchargedf",     1);
    t->SetBranchStatus("nparchargedb",     1);
    t->SetBranchStatus("nparcharged_pmt",  1);
    t->SetBranchStatus("weight",           1);
    t->SetBranchAddress("nparcharged",      &nparcharged);
    t->SetBranchAddress("nparchargedf",     &nparchargedf);
    t->SetBranchAddress("nparchargedb",     &nparchargedb);
    t->SetBranchAddress("nparcharged_pmt",   nparcharged_pmt);
    t->SetBranchAddress("weight",           &weight);

    const Long64_t N = t->GetEntries();
    cout << "Total entries: " << N << endl;
    cout << "Loading + smearing..." << flush;

    // QA histograms (plotting only; NOT used for boundary derivation)
    TH1D *h_incl    = new TH1D("h_nparcharged_incl",  ";smeared nparcharged;weighted entries",
                               kSmearNbins, kSmearXmin, kSmearXmax);
    TH1D *h_sel     = new TH1D("h_nparcharged_sel",   ";smeared nparcharged;weighted entries",
                               kSmearNbins, kSmearXmin, kSmearXmax);
    TH1D *h_pmt_one = new TH1D("h_pmt_nparcharged_one",
                               Form(";smeared nparcharged (PMT %d);weighted entries", kPmtIndex),
                               kPmtNbins, kPmtXmin, kPmtXmax);
    h_incl   ->Sumw2();
    h_sel    ->Sumw2();
    h_pmt_one->Sumw2();
    h_incl   ->SetDirectory(fout);
    h_sel    ->SetDirectory(fout);
    h_pmt_one->SetDirectory(fout);

    // Reserve big vector
    vector<E> events;
    events.reserve(N);

    TRandom3 rng(kRngSeed);
    Long64_t progress_every = (N / 20 > 0) ? N / 20 : 1;

    for(Long64_t i=0; i<N; ++i){
        t->GetEntry(i);
        if(i % progress_every == 0){
            cout << "\rLoading + smearing... " << (100*i/N) << "%   " << flush;
        }

        const double sig_t   = (nparcharged           == 0) ? kSigN0 : kSigPart * sqrt((double)nparcharged);
        const double sig_f   = (nparchargedf          == 0) ? kSigN0 : kSigPart * sqrt((double)nparchargedf);
        const double sig_b   = (nparchargedb          == 0) ? kSigN0 : kSigPart * sqrt((double)nparchargedb);
        const int    npmt    = nparcharged_pmt[kPmtIndex];
        const double sig_pmt = (npmt == 0) ? kSigN0 : kSigPart * sqrt((double)npmt);

        const double sm_t   = rng.Gaus((double)nparcharged,  sig_t);
        const double sm_f   = rng.Gaus((double)nparchargedf, sig_f);
        const double sm_b   = rng.Gaus((double)nparchargedb, sig_b);
        const double sm_pmt = rng.Gaus((double)npmt,         sig_pmt);
        const bool   sel    = (sm_f > kFBCut && sm_b > kFBCut);

        h_incl->Fill(sm_t, weight);
        if(sel) h_sel->Fill(sm_t, weight);
        h_pmt_one->Fill(sm_pmt, weight);

        events.push_back({sm_t, weight, sm_pmt, sel});
    }
    cout << "\rLoading + smearing... done (" << N << " events)" << endl;
    fin->Close();

    // ---- Sort by smeared total ----
    cout << "Sorting..." << flush;
    std::sort(events.begin(), events.end(),
              [](const E& a, const E& b){ return a.smeared < b.smeared; });
    cout << " done." << endl;

    // ---- Compute total weight ----
    long double total_w = 0;
    for(const auto& e : events) total_w += e.weight;
    cout << "Total weight = " << (double)total_w << "  (entries = " << N << ")" << endl;

    // ---- Walk sorted weights, find exact percentile boundaries ----
    vector<double> boundaries(kNcent+1);
    boundaries[0]      = kEdgeLo;
    boundaries[kNcent] = kEdgeHi;

    long double cum  = 0.0L;
    int          k   = 1;
    for(Long64_t i=0; i<(Long64_t)events.size() && k < kNcent; ++i){
        cum += events[i].weight;
        // While cum crosses the next target k/kNcent * total_w, record boundary
        while(k < kNcent && cum >= (long double)k / kNcent * total_w){
            boundaries[k] = events[i].smeared;
            ++k;
        }
    }
    while(k < kNcent){    // safety pad
        boundaries[k] = boundaries[kNcent];
        ++k;
    }

    // ---- Write boundaries text file ----
    {
        ofstream out(kBoundariesTxt);
        for(double b : boundaries) out << b << "\n";
        out.close();
        cout << "Wrote " << boundaries.size() << " boundaries to " << kBoundariesTxt << endl;
    }

    // ---- Project sorted events into 1%-wide centrality histograms ----
    TH1D *hcent_incl = new TH1D("hcent_inclusive",
                                ";Centrality (%);Events / 1% (inclusive MB)",
                                kNcent, 0, 100);
    TH1D *hcent_sel  = new TH1D("hcent_eventsel",
                                Form(";Centrality (%%);Events / 1%% (sm_{f,b} > %.1f)", kFBCut),
                                kNcent, 0, 100);
    hcent_incl->Sumw2();
    hcent_sel ->Sumw2();

    // Lookup: same as headers.h::get_quantile_bin, mapped to centrality (0=central)
    auto centOf = [&](double val) -> int {
        auto it = std::upper_bound(boundaries.begin(), boundaries.end(), val);
        int b = (int)(it - boundaries.begin()) - 1;
        if(b < 0) b = 0;
        if(b > kNcent - 1) b = kNcent - 1;
        return (kNcent - 1) - b;   // flip → 0=central
    };

    for(const auto& e : events){
        const int c = centOf(e.smeared);
        const int ib = c + 1;
        hcent_incl->SetBinContent(ib, hcent_incl->GetBinContent(ib) + e.weight);
        hcent_incl->SetBinError  (ib, sqrt(pow(hcent_incl->GetBinError(ib), 2) + e.weight*e.weight));
        if(e.pass_sel){
            hcent_sel->SetBinContent(ib, hcent_sel->GetBinContent(ib) + e.weight);
            hcent_sel->SetBinError  (ib, sqrt(pow(hcent_sel->GetBinError(ib), 2) + e.weight*e.weight));
        }
    }

    // Ratio (event-selection efficiency vs centrality)
    TH1D *hratio = (TH1D*) hcent_sel->Clone("hcent_ratio");
    hratio->SetTitle(";Centrality (%);#varepsilon_{evt-sel}");
    hratio->Divide(hcent_sel, hcent_incl, 1.0, 1.0, "B");

    // ---- Save outputs (fout was opened at start of function) ----
    hcent_incl->SetDirectory(fout);
    hcent_sel ->SetDirectory(fout);
    hratio    ->SetDirectory(fout);
    fout->cd();
    h_incl     ->Write();
    h_sel      ->Write();
    h_pmt_one  ->Write();
    hcent_incl ->Write();
    hcent_sel  ->Write();
    hratio     ->Write();
    fout->Close();
    cout << "Wrote " << kFinalOutput << endl;
    cout << "Done." << endl;
}
