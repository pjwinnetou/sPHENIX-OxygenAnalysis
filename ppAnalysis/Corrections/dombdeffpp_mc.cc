#include <iostream>
#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>

#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TGraphAsymmErrors.h>
#include "TROOT.h"
#include "TSystem.h"
#include <TMath.h>

#include "../../Headers/basicplotutils.h"
#include "../../Corrections/eff_kbjeffrey_helper.h"

using namespace std;

// pp MC reco-vz-acceptance efficiency vs truth jet pt.
//
// Two parallel constructions written to the same output file:
//
// (A) Per-jet  [hnumall, hdenall, heffall, g_heffall]
//     One fill per truth jet passing |eta|<0.7, binned by that jet's pT.
//
// (B) Per-event [hnumall_evt, hdenall_evt, heffall_evt, g_heffall_evt]
//     One fill per event with >=1 truth jet passing |eta|<0.7, binned by
//     the leading such jet's pT. MBD firing is an event-level effect
//     driven by the hardest scatter, so this is the physically motivated
//     construction; (A) is kept for comparison.
//
// (C) Per-event, reco-side [hnumall_reco, hdenall_reco, heffall_reco, g_heffall_reco]
//     One fill per event with >=1 subtracted reco jet passing |eta|<0.7,
//     binned by the leading reco-sub jet's ENERGY (jet_reco_sub_e).
//     No MBD/Nhit cut, no jet-level reco cuts beyond |eta|<0.7.
//     Denominator: events with such a jet.
//     Numerator:   denominator AND |vz| < 200 (reco vz).
//
// Selection in (A)/(B):
//   Denominator: truth jet(s) with |eta|<0.7 (no vz cut).
//   Numerator:   denominator AND |vz| < 200 (reco vz).
//
// Per-event weight: w = weight * h_vz_ratio(truthvz). Applied to BOTH
// numerator and denominator (z-vertex reweighting always uses truthvz).
//
// Binning: ptbinjet_truth from Headers/basicplotutils.h (the truth binning
// used by the pp unfolding response — same as h_efficiency / h_truth*).

namespace {

constexpr const char* kInputFile =
    "../../TTrees/ppMC/outree_skimjet_thisana_inclusive_jet_merged.root";
constexpr const char* kTreeName = "tree";
constexpr const char* kVzRatioFile = "weightoutput/out_weights_datamc_vzweight.root";
constexpr const char* kVzRatioHist = "h_vz_ratio";
constexpr const char* kOutputFile  = "mbdeff_mc_pp.root";

constexpr int    kMaxJets = 10000;
constexpr float  kTruthEtaCut = 0.7f;
constexpr float  kVzCut       = 200.0f;

// Fine binning for the reco-side (leading reco-sub jet ENERGY).
// Uniform 1 GeV bins from 0 to 100 GeV — fine enough to resolve the turn-on,
// high-E noise is absorbed by the logistic fit downstream.
constexpr int    kNRecoEBins = 100;
constexpr double kRecoEMin   = 0.0;
constexpr double kRecoEMax   = 100.0;

struct HistSet {
    // Per-jet: one fill per truth jet passing |eta|<0.7, binned by that jet's pT
    TH1D* hnumall = nullptr;
    TH1D* hdenall = nullptr;
    // Per-event (truth): one fill per event with >=1 truth jet passing |eta|<0.7,
    // binned by the leading truth jet pT (within |eta|<0.7)
    TH1D* hnumall_evt = nullptr;
    TH1D* hdenall_evt = nullptr;
    // Per-event (reco): one fill per event with >=1 subtracted reco jet passing
    // |eta|<0.7, binned by the leading reco-sub jet ENERGY
    TH1D* hnumall_reco = nullptr;
    TH1D* hdenall_reco = nullptr;
};

void make_hist_set(HistSet& hs, const std::string& suffix = "")
{
    hs.hnumall = new TH1D(Form("hnumall%s", suffix.c_str()),
                          ";truth jet p_{T} [GeV];Weighted truth jets",
                          n_ptbinjet_truth, ptbinjet_truth);
    hs.hdenall = new TH1D(Form("hdenall%s", suffix.c_str()),
                          ";truth jet p_{T} [GeV];Weighted truth jets",
                          n_ptbinjet_truth, ptbinjet_truth);
    hs.hnumall_evt = new TH1D(Form("hnumall_evt%s", suffix.c_str()),
                              ";leading truth jet p_{T} [GeV];Weighted events",
                              n_ptbinjet_truth, ptbinjet_truth);
    hs.hdenall_evt = new TH1D(Form("hdenall_evt%s", suffix.c_str()),
                              ";leading truth jet p_{T} [GeV];Weighted events",
                              n_ptbinjet_truth, ptbinjet_truth);
    hs.hnumall_reco = new TH1D(Form("hnumall_reco%s", suffix.c_str()),
                               ";leading reco-sub jet E [GeV];Weighted events",
                               kNRecoEBins, kRecoEMin, kRecoEMax);
    hs.hdenall_reco = new TH1D(Form("hdenall_reco%s", suffix.c_str()),
                               ";leading reco-sub jet E [GeV];Weighted events",
                               kNRecoEBins, kRecoEMin, kRecoEMax);
    for (TH1D* h : {hs.hnumall, hs.hdenall, hs.hnumall_evt, hs.hdenall_evt,
                    hs.hnumall_reco, hs.hdenall_reco}) {
        h->Sumw2();
        h->SetDirectory(nullptr);
    }
}

void delete_hist_set(HistSet& hs)
{
    delete hs.hnumall;      hs.hnumall = nullptr;
    delete hs.hdenall;      hs.hdenall = nullptr;
    delete hs.hnumall_evt;  hs.hnumall_evt = nullptr;
    delete hs.hdenall_evt;  hs.hdenall_evt = nullptr;
    delete hs.hnumall_reco; hs.hnumall_reco = nullptr;
    delete hs.hdenall_reco; hs.hdenall_reco = nullptr;
}

void write_hist_set(TFile* fdest, const HistSet& hs)
{
    fdest->cd();
    for (TH1D* h : {hs.hnumall, hs.hdenall, hs.hnumall_evt, hs.hdenall_evt,
                    hs.hnumall_reco, hs.hdenall_reco}) {
        h->Write(h->GetName(), TObject::kOverwrite);
    }
}

bool read_hist_set_into(TFile* fsrc, HistSet& hs, const std::string& suffix)
{
    if (!fsrc || fsrc->IsZombie()) return false;
    hs.hnumall      = static_cast<TH1D*>(fsrc->Get(Form("hnumall%s",      suffix.c_str())));
    hs.hdenall      = static_cast<TH1D*>(fsrc->Get(Form("hdenall%s",      suffix.c_str())));
    hs.hnumall_evt  = static_cast<TH1D*>(fsrc->Get(Form("hnumall_evt%s",  suffix.c_str())));
    hs.hdenall_evt  = static_cast<TH1D*>(fsrc->Get(Form("hdenall_evt%s",  suffix.c_str())));
    hs.hnumall_reco = static_cast<TH1D*>(fsrc->Get(Form("hnumall_reco%s", suffix.c_str())));
    hs.hdenall_reco = static_cast<TH1D*>(fsrc->Get(Form("hdenall_reco%s", suffix.c_str())));
    if (!hs.hnumall || !hs.hdenall || !hs.hnumall_evt || !hs.hdenall_evt ||
        !hs.hnumall_reco || !hs.hdenall_reco) return false;
    for (TH1D* h : {hs.hnumall, hs.hdenall, hs.hnumall_evt, hs.hdenall_evt,
                    hs.hnumall_reco, hs.hdenall_reco}) h->SetDirectory(nullptr);
    return true;
}

void add_hist_set(HistSet& dst, const HistSet& src)
{
    dst.hnumall->Add(src.hnumall);
    dst.hdenall->Add(src.hdenall);
    dst.hnumall_evt->Add(src.hnumall_evt);
    dst.hdenall_evt->Add(src.hdenall_evt);
    dst.hnumall_reco->Add(src.hnumall_reco);
    dst.hdenall_reco->Add(src.hdenall_reco);
}

inline double get_hist_weight_local(TH1D* h, double x)
{
    if (!h) return 1.0;
    const int b = h->GetXaxis()->FindBin(x);
    if (b < 1 || b > h->GetNbinsX()) return 1.0;
    const double v = h->GetBinContent(b);
    return (v > 0.0) ? v : 1.0;
}

bool run_range(Long64_t start, Long64_t end, HistSet& hs, TH1D* h_vz_ratio_proto)
{
    TFile* f = TFile::Open(kInputFile, "READ");
    if (!f || f->IsZombie()) { std::cerr << "cannot open " << kInputFile << std::endl; return false; }
    TTree* t = static_cast<TTree*>(f->Get(kTreeName));
    if (!t) { std::cerr << "missing tree" << std::endl; f->Close(); return false; }

    TH1D* h_vz = h_vz_ratio_proto ? static_cast<TH1D*>(h_vz_ratio_proto->Clone("h_vz_ratio_local"))
                                  : nullptr;
    if (h_vz) h_vz->SetDirectory(nullptr);

    Float_t  vz;
    Float_t  truthvz;
    Double_t weight;
    Int_t    nJetsTruth;
    Float_t  jet_truth_pt[kMaxJets];
    Float_t  jet_truth_eta[kMaxJets];
    Int_t    nJetsRecoSub;
    Float_t  jet_reco_sub_e[kMaxJets];
    Float_t  jet_reco_sub_eta[kMaxJets];

    t->SetBranchStatus("*", 0);
    for (const char* b : {"vz","truthvz","weight",
                          "nJetsTruth","jet_truth_pt","jet_truth_eta",
                          "nJetsRecoSub","jet_reco_sub_e","jet_reco_sub_eta"}) {
        t->SetBranchStatus(b, 1);
    }
    t->SetBranchAddress("vz",               &vz);
    t->SetBranchAddress("truthvz",          &truthvz);
    t->SetBranchAddress("weight",           &weight);
    t->SetBranchAddress("nJetsTruth",       &nJetsTruth);
    t->SetBranchAddress("jet_truth_pt",     jet_truth_pt);
    t->SetBranchAddress("jet_truth_eta",    jet_truth_eta);
    t->SetBranchAddress("nJetsRecoSub",     &nJetsRecoSub);
    t->SetBranchAddress("jet_reco_sub_e",   jet_reco_sub_e);
    t->SetBranchAddress("jet_reco_sub_eta", jet_reco_sub_eta);

    const Long64_t nentries = t->GetEntries();
    if (end > nentries) end = nentries;

    for (Long64_t i = start; i < end; ++i) {
        t->GetEntry(i);
        if (i % 1000000 == 0) {
            std::cout << "[pid " << getpid() << "] entry " << i << "/" << nentries << std::endl;
        }

        const double w_event = static_cast<double>(weight) * get_hist_weight_local(h_vz, truthvz);
        if (!(w_event > 0.0) || !std::isfinite(w_event)) continue;

        const bool vz_in = (std::fabs(vz) < kVzCut);

        double pt_lead = -1.0;
        for (int j = 0; j < nJetsTruth; ++j) {
            if (std::fabs(jet_truth_eta[j]) > kTruthEtaCut) continue;
            const double pt = jet_truth_pt[j];
            hs.hdenall->Fill(pt, w_event);
            if (vz_in) hs.hnumall->Fill(pt, w_event);
            if (pt > pt_lead) pt_lead = pt;
        }
        if (pt_lead > 0.0) {
            hs.hdenall_evt->Fill(pt_lead, w_event);
            if (vz_in) hs.hnumall_evt->Fill(pt_lead, w_event);
        }

        double e_lead_reco = -1.0;
        for (int j = 0; j < nJetsRecoSub; ++j) {
            if (std::fabs(jet_reco_sub_eta[j]) > kTruthEtaCut) continue;
            const double e = jet_reco_sub_e[j];
            if (e > e_lead_reco) e_lead_reco = e;
        }
        if (e_lead_reco > 0.0) {
            hs.hdenall_reco->Fill(e_lead_reco, w_event);
            if (vz_in) hs.hnumall_reco->Fill(e_lead_reco, w_event);
        }
    }

    if (h_vz) delete h_vz;
    f->Close();
    return true;
}

void compute_efficiency(const HistSet& hs, TH1D*& heffall, TGraphAsymmErrors*& geffall)
{
    auto pe = mbdeff::compute_eff_pair(hs.hnumall, hs.hdenall, "heffall");
    heffall = pe.h;
    geffall = pe.g;
}

void compute_efficiency_evt(const HistSet& hs, TH1D*& heffall, TGraphAsymmErrors*& geffall)
{
    auto pe = mbdeff::compute_eff_pair(hs.hnumall_evt, hs.hdenall_evt, "heffall_evt");
    heffall = pe.h;
    geffall = pe.g;
}

void compute_efficiency_reco(const HistSet& hs, TH1D*& heffall, TGraphAsymmErrors*& geffall)
{
    auto pe = mbdeff::compute_eff_pair(hs.hnumall_reco, hs.hdenall_reco, "heffall_reco");
    heffall = pe.h;
    geffall = pe.g;
}

}  // namespace

void dombdeffpp_mc(int nworkers = 32)
{
    TFile* fvz = TFile::Open(kVzRatioFile, "READ");
    if (!fvz || fvz->IsZombie()) { std::cerr << "cannot open " << kVzRatioFile << std::endl; return; }
    TH1D* h_vz_in = static_cast<TH1D*>(fvz->Get(kVzRatioHist));
    if (!h_vz_in) { std::cerr << "missing " << kVzRatioHist << " in " << kVzRatioFile << std::endl;
                    fvz->Close(); return; }
    TH1D* h_vz_ratio = static_cast<TH1D*>(h_vz_in->Clone("h_vz_ratio_master"));
    h_vz_ratio->SetDirectory(nullptr);
    fvz->Close();

    TFile* fprobe = TFile::Open(kInputFile, "READ");
    if (!fprobe || fprobe->IsZombie()) { std::cerr << "cannot open " << kInputFile << std::endl;
                                         delete h_vz_ratio; return; }
    TTree* tprobe = static_cast<TTree*>(fprobe->Get(kTreeName));
    const Long64_t nentries = tprobe ? tprobe->GetEntries() : 0;
    fprobe->Close();
    if (nentries == 0) { std::cerr << "empty tree" << std::endl; delete h_vz_ratio; return; }

    if (nworkers < 1) nworkers = 1;
    if (nworkers > nentries) nworkers = static_cast<int>(nentries);

    HistSet merged{};
    make_hist_set(merged);

    if (nworkers == 1) {
        std::cout << "dombdeffpp_mc: serial, nentries=" << nentries << std::endl;
        if (!run_range(0, nentries, merged, h_vz_ratio)) {
            std::cerr << "serial run failed" << std::endl;
            delete_hist_set(merged); delete h_vz_ratio; return;
        }
    } else {
        std::vector<Long64_t> starts(nworkers), ends(nworkers);
        for (int iw = 0; iw < nworkers; ++iw) {
            starts[iw] = (nentries * iw) / nworkers;
            ends[iw]   = (nentries * (iw + 1)) / nworkers;
        }

        std::vector<pid_t>       pids(nworkers, 0);
        std::vector<std::string> partials(nworkers);
        std::cout << "dombdeffpp_mc: launching " << nworkers << " workers for "
                  << nentries << " entries" << std::endl;
        for (int iw = 0; iw < nworkers; ++iw) {
            partials[iw] = Form("parallel_tmp_mbdeff_mc_pp_worker%d.root", iw);
            const pid_t pid = fork();
            if (pid < 0) { std::cerr << "fork() failed worker " << iw << std::endl; pids[iw] = -1; continue; }
            if (pid == 0) {
                HistSet worker{};
                make_hist_set(worker, Form("_worker%d", iw));
                const bool ok = run_range(starts[iw], ends[iw], worker, h_vz_ratio);
                TFile* fpart = TFile::Open(partials[iw].c_str(), "RECREATE");
                if (fpart && !fpart->IsZombie()) {
                    write_hist_set(fpart, worker);
                    fpart->Close();
                }
                delete_hist_set(worker);
                gSystem->Exit(ok ? 0 : 1);
            }
            pids[iw] = pid;
        }

        bool ok = true;
        for (int iw = 0; iw < nworkers; ++iw) {
            if (pids[iw] <= 0) { ok = false; continue; }
            int status = 0;
            waitpid(pids[iw], &status, 0);
            if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
                std::cerr << "worker " << iw << " exit " << status << std::endl;
                ok = false;
            }
        }
        if (!ok) { std::cerr << "worker failure" << std::endl;
                   delete_hist_set(merged); delete h_vz_ratio; return; }

        for (int iw = 0; iw < nworkers; ++iw) {
            TFile* fpart = TFile::Open(partials[iw].c_str(), "READ");
            HistSet wr{};
            if (!read_hist_set_into(fpart, wr, Form("_worker%d", iw))) {
                std::cerr << "Failed read partial " << partials[iw] << std::endl;
                if (fpart) fpart->Close();
                delete_hist_set(merged); delete h_vz_ratio; return;
            }
            add_hist_set(merged, wr);
            delete_hist_set(wr);
            fpart->Close();
            std::remove(partials[iw].c_str());
        }
    }

    TH1D* heffall = nullptr;
    TGraphAsymmErrors* geffall = nullptr;
    compute_efficiency(merged, heffall, geffall);

    TH1D* heffall_evt = nullptr;
    TGraphAsymmErrors* geffall_evt = nullptr;
    compute_efficiency_evt(merged, heffall_evt, geffall_evt);

    TH1D* heffall_reco = nullptr;
    TGraphAsymmErrors* geffall_reco = nullptr;
    compute_efficiency_reco(merged, heffall_reco, geffall_reco);

    TFile* fout = new TFile(kOutputFile, "recreate");
    fout->cd();
    merged.hnumall->Write("hnumall",           TObject::kOverwrite);
    merged.hdenall->Write("hdenall",           TObject::kOverwrite);
    merged.hnumall_evt->Write("hnumall_evt",   TObject::kOverwrite);
    merged.hdenall_evt->Write("hdenall_evt",   TObject::kOverwrite);
    merged.hnumall_reco->Write("hnumall_reco", TObject::kOverwrite);
    merged.hdenall_reco->Write("hdenall_reco", TObject::kOverwrite);
    if (heffall)      heffall->Write("heffall",           TObject::kOverwrite);
    if (geffall)      geffall->Write("g_heffall",         TObject::kOverwrite);
    if (heffall_evt)  heffall_evt->Write("heffall_evt",   TObject::kOverwrite);
    if (geffall_evt)  geffall_evt->Write("g_heffall_evt", TObject::kOverwrite);
    if (heffall_reco) heffall_reco->Write("heffall_reco", TObject::kOverwrite);
    if (geffall_reco) geffall_reco->Write("g_heffall_reco", TObject::kOverwrite);
    fout->Close();

    delete heffall;
    delete geffall;
    delete heffall_evt;
    delete geffall_evt;
    delete heffall_reco;
    delete geffall_reco;
    delete_hist_set(merged);
    delete h_vz_ratio;

    std::cout << "dombdeffpp_mc: wrote " << kOutputFile << std::endl;
}
