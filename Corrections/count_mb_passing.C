#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <cmath>
#include <fstream>
#include <iostream>

#include "../Headers/truth_sumet_weight.h"

namespace {
double get_hist_weight(TH1D* h, double x)
{
    if (!h) return 1.0;
    const int b = h->GetXaxis()->FindBin(x);
    if (b < 1 || b > h->GetNbinsX()) return 1.0;
    const double v = h->GetBinContent(b);
    return (v > 0.0) ? v : 1.0;
}
}

void count_mb_passing(
    const char *infile  = "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/TTrees/MC/outtree_MB_merged.root",
    const char *vzfile  = "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root",
    const char *outtxt  = "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/mb_passing_count.txt")
{
    TFile *f = TFile::Open(infile);
    if (!f || f->IsZombie()) { std::cerr << "Cannot open " << infile << std::endl; return; }
    TTree *t = (TTree*)f->Get("towerntup");
    if (!t) { std::cerr << "Cannot find towerntup" << std::endl; return; }

    TFile *fvz = TFile::Open(vzfile, "READ");
    if (!fvz || fvz->IsZombie()) { std::cerr << "Cannot open " << vzfile << std::endl; return; }
    TH1D *h_vz_ratio = (TH1D*)fvz->Get("h_vz_ratio");
    if (!h_vz_ratio) { std::cerr << "Missing h_vz_ratio in " << vzfile << std::endl; return; }
    h_vz_ratio->SetDirectory(nullptr);

    Float_t vz, truth_vz, truth_sumet;
    Short_t mbd_n_south, mbd_n_north;
    t->SetBranchAddress("vz",              &vz);
    t->SetBranchAddress("truth_vz",        &truth_vz);
    t->SetBranchAddress("truth_sumet",     &truth_sumet);
    t->SetBranchAddress("mbd_nhits_south", &mbd_n_south);
    t->SetBranchAddress("mbd_nhits_north", &mbd_n_north);

    const Long64_t nTotal = t->GetEntries();
    Long64_t nPassRaw = 0;
    double   wPass    = 0.0;
    double   wTotal   = 0.0;
    for (Long64_t i = 0; i < nTotal; ++i) {
        t->GetEntry(i);
        const double w_vz   = get_hist_weight(h_vz_ratio, truth_vz);
        const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(truth_sumet));
        const double w      = w_vz * w_calo;
        wTotal += w;
        if (std::abs(vz) < 60.0f && mbd_n_south >= 1 && mbd_n_north >= 1) {
            ++nPassRaw;
            wPass += w;
        }
    }

    const double frac = (wTotal > 0.0) ? wPass / wTotal : 0.0;

    std::cout << "Total events (raw):                       " << nTotal   << std::endl;
    std::cout << "Total weight sum (vz x calo):             " << wTotal   << std::endl;
    std::cout << "Passing (raw):                            " << nPassRaw << std::endl;
    std::cout << "Passing (vz x calo weighted):             " << wPass    << std::endl;
    std::cout << "Fraction (raw):                           " << (double)nPassRaw / (double)nTotal << std::endl;
    std::cout << "Fraction (vz x calo weighted):            " << frac     << std::endl;

    std::ofstream ofs(outtxt);
    ofs.setf(std::ios::fixed);
    ofs.precision(6);
    ofs << frac << std::endl;
    ofs.close();
    std::cout << "Wrote " << outtxt << std::endl;

    fvz->Close();
    f->Close();
}
