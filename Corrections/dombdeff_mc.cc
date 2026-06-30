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
#include <TRandom3.h>
#include "TROOT.h"
#include "TSystem.h"
#include <TMath.h>

#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/truth_sumet_weight.h"
#include "eff_kbjeffrey_helper.h"

using namespace std;

// MC-based MBD-coincidence efficiency, event-level (one entry per event).
//
// Per event:
//   1. Pick leading reco subjet by energy with |eta|<0.7.
//   2. Match to truth jet:
//        MBD coinc  → ΔR = sqrt(Δη² + Δφ²) < 0.3
//        no coinc   → |Δφ| < 0.3   (η dropped: no vertex → reco η unreliable)
//      Closest match within the window. If no truth match → skip event.
//   3. Apply JER smearing to the leading reco quantities:
//        E_new  = max(0, E_reco  + N(0, kAdditionalJERSmear · E_truth))
//        pT_new = max(0, pT_reco + N(0, kAdditionalJERSmear · pT_truth))
//      with E_truth = pT_truth · cosh(η_truth).
//   4. Fill hdenall_* (denominator, all events). Fill hnumall_* (numerator)
//      only if MBD coincidence (vz>-990 && north>0 && south>0).
//
// Histogram names are preserved (hnumall / hdenall / heffall) so that
// fit_mbdeff_effall_mc.C and the HistMaker consumers do not need to change.
// Semantic shift: they now count events keyed on the leading-jet smeared E/pT,
// no longer per-jet quantities.
//
// dijet1 variant additionally requires the event's pre-computed isdijet == 1.

namespace {

constexpr const char* kInputFile =
    "../TTrees/MC/outree_skimjet_inclusive_merged.root";
constexpr const char* kMbdRatioFile =
    "../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root";
constexpr const char* kMbdRatioHist = "h_ratio_mbd_charge_sum";

constexpr float  kMatchDR = 0.3f;
constexpr int    kCentBins = nCentBins + 1;

struct HistSet {
    TH1D* hnumall[kCentBins]    = {nullptr};
    TH1D* hdenall[kCentBins]    = {nullptr};
    TH1D* hnumall_pt[kCentBins] = {nullptr};
    TH1D* hdenall_pt[kCentBins] = {nullptr};
};

void make_hist_set(HistSet& hs, const std::string& suffix = "")
{
    for (int i = 0; i < kCentBins; ++i) {
        const std::string cent_tag = (i == nCentBins) ? "all" : Form("cent%d", i);
        hs.hnumall[i]    = new TH1D(Form("hnumall_%s%s",    cent_tag.c_str(), suffix.c_str()),
                                    ";leading jet energy [GeV];Counts", 100, 0, 100);
        hs.hdenall[i]    = new TH1D(Form("hdenall_%s%s",    cent_tag.c_str(), suffix.c_str()),
                                    ";leading jet energy [GeV];Counts", 100, 0, 100);
        hs.hnumall_pt[i] = new TH1D(Form("hnumall_pt_%s%s", cent_tag.c_str(), suffix.c_str()),
                                    ";leading jet p_{T}^{calib} [GeV];Counts", 100, 0, 100);
        hs.hdenall_pt[i] = new TH1D(Form("hdenall_pt_%s%s", cent_tag.c_str(), suffix.c_str()),
                                    ";leading jet p_{T}^{calib} [GeV];Counts", 100, 0, 100);
        for (TH1D* h : {hs.hnumall[i], hs.hdenall[i], hs.hnumall_pt[i], hs.hdenall_pt[i]}) {
            h->Sumw2();
            h->SetDirectory(nullptr);
        }
    }
}

void delete_hist_set(HistSet& hs)
{
    for (int i = 0; i < kCentBins; ++i) {
        delete hs.hnumall[i];    hs.hnumall[i]    = nullptr;
        delete hs.hdenall[i];    hs.hdenall[i]    = nullptr;
        delete hs.hnumall_pt[i]; hs.hnumall_pt[i] = nullptr;
        delete hs.hdenall_pt[i]; hs.hdenall_pt[i] = nullptr;
    }
}

void write_hist_set(TFile* fdest, const HistSet& hs)
{
    fdest->cd();
    for (int i = 0; i < kCentBins; ++i) {
        for (TH1D* h : {hs.hnumall[i], hs.hdenall[i], hs.hnumall_pt[i], hs.hdenall_pt[i]}) {
            h->Write(h->GetName(), TObject::kOverwrite);
        }
    }
}

bool read_hist_set_into(TFile* fsrc, HistSet& hs, const std::string& suffix)
{
    if (!fsrc || fsrc->IsZombie()) return false;
    for (int i = 0; i < kCentBins; ++i) {
        const std::string cent_tag = (i == nCentBins) ? "all" : Form("cent%d", i);
        hs.hnumall[i]    = static_cast<TH1D*>(fsrc->Get(Form("hnumall_%s%s",    cent_tag.c_str(), suffix.c_str())));
        hs.hdenall[i]    = static_cast<TH1D*>(fsrc->Get(Form("hdenall_%s%s",    cent_tag.c_str(), suffix.c_str())));
        hs.hnumall_pt[i] = static_cast<TH1D*>(fsrc->Get(Form("hnumall_pt_%s%s", cent_tag.c_str(), suffix.c_str())));
        hs.hdenall_pt[i] = static_cast<TH1D*>(fsrc->Get(Form("hdenall_pt_%s%s", cent_tag.c_str(), suffix.c_str())));
        if (!hs.hnumall[i] || !hs.hdenall[i] || !hs.hnumall_pt[i] || !hs.hdenall_pt[i]) return false;
        for (TH1D* h : {hs.hnumall[i], hs.hdenall[i], hs.hnumall_pt[i], hs.hdenall_pt[i]}) h->SetDirectory(nullptr);
    }
    return true;
}

void add_hist_set(HistSet& dst, const HistSet& src)
{
    for (int i = 0; i < kCentBins; ++i) {
        dst.hnumall[i]   ->Add(src.hnumall[i]);
        dst.hdenall[i]   ->Add(src.hdenall[i]);
        dst.hnumall_pt[i]->Add(src.hnumall_pt[i]);
        dst.hdenall_pt[i]->Add(src.hdenall_pt[i]);
    }
}

inline double get_hist_weight_local(TH1D* h, double x)
{
    if (!h) return 1.0;
    const int b = h->GetXaxis()->FindBin(x);
    if (b < 1 || b > h->GetNbinsX()) return 1.0;
    const double v = h->GetBinContent(b);
    return (v > 0.0) ? v : 1.0;
}

bool run_range(Long64_t start, Long64_t end, HistSet& hs,
               TH1D* h_vz_ratio_proto, TH1D* h_mbd_ratio_proto,
               const double mbd_q_scale, const bool applyDijetCut)
{
    TFile* f = TFile::Open(kInputFile, "READ");
    if (!f || f->IsZombie()) { std::cerr << "cannot open " << kInputFile << std::endl; return false; }
    TTree* t = static_cast<TTree*>(f->Get("tree"));
    if (!t) { std::cerr << "missing tree" << std::endl; f->Close(); return false; }

    // Local clones of the reweight hists for this child process.
    TH1D* h_vz  = h_vz_ratio_proto  ? static_cast<TH1D*>(h_vz_ratio_proto ->Clone("h_vz_ratio_local")) : nullptr;
    TH1D* h_mbd = h_mbd_ratio_proto ? static_cast<TH1D*>(h_mbd_ratio_proto->Clone("h_mbd_ratio_local")) : nullptr;
    if (h_vz)  h_vz ->SetDirectory(nullptr);
    if (h_mbd) h_mbd->SetDirectory(nullptr);

    t->SetBranchStatus("*", 0);
    for (const char* b : {"vz","truthvz","mbd_charge_sum","mbd_nhits_north","mbd_nhits_south",
                          "weight","isdijet","totaltruth_et",
                          "nJetsReco","jet_reco_e","jet_reco_pt_calib","jet_reco_eta","jet_reco_phi",
                          "nJetsTruth","jet_truth_pt","jet_truth_eta","jet_truth_phi"}) {
        t->SetBranchStatus(b, 1);
    }

    Float_t vz, truthvz, mbd_charge_sum, totaltruth_et;
    Double_t weight;
    Short_t mbd_nhits_north, mbd_nhits_south;
    Bool_t  isdijet;
    Int_t   nJetsReco, nJetsTruth;
    Float_t jet_reco_e[300], jet_reco_pt_calib[300], jet_reco_eta[300], jet_reco_phi[300];
    Float_t jet_truth_pt[300], jet_truth_eta[300], jet_truth_phi[300];

    t->SetBranchAddress("vz",                &vz);
    t->SetBranchAddress("truthvz",           &truthvz);
    t->SetBranchAddress("mbd_charge_sum",    &mbd_charge_sum);
    t->SetBranchAddress("mbd_nhits_north",   &mbd_nhits_north);
    t->SetBranchAddress("mbd_nhits_south",   &mbd_nhits_south);
    t->SetBranchAddress("weight",            &weight);
    t->SetBranchAddress("totaltruth_et",     &totaltruth_et);
    t->SetBranchAddress("isdijet",           &isdijet);
    t->SetBranchAddress("nJetsReco",         &nJetsReco);
    t->SetBranchAddress("jet_reco_e",        jet_reco_e);
    t->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
    t->SetBranchAddress("jet_reco_eta",      jet_reco_eta);
    t->SetBranchAddress("jet_reco_phi",      jet_reco_phi);
    t->SetBranchAddress("nJetsTruth",        &nJetsTruth);
    t->SetBranchAddress("jet_truth_pt",      jet_truth_pt);
    t->SetBranchAddress("jet_truth_eta",     jet_truth_eta);
    t->SetBranchAddress("jet_truth_phi",     jet_truth_phi);

    const Long64_t nentries = t->GetEntries();
    if (end > nentries) end = nentries;

    // Per-process RNG (fork() gives each worker its own copy).
    static TRandom3 rng(123);

    for (Long64_t i = start; i < end; ++i) {
        t->GetEntry(i);
        if (i % 1000000 == 0) {
            std::cout << "[pid " << getpid() << "] entry " << i << "/" << nentries << std::endl;
        }

        if (applyDijetCut && !isdijet) continue;

        const bool vertex_exists = (vz > -990.0f);
        const bool mbd_coinc = vertex_exists && (mbd_nhits_north > 0) && (mbd_nhits_south > 0);

        // Weight #1: calo-ET truth-smear. Then vz and MBD data/MC ratios.
        const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
        const double w_event = static_cast<double>(weight) * w_calo
                             * get_hist_weight_local(h_vz,  truthvz)
                             * get_hist_weight_local(h_mbd, mbd_charge_sum * mbd_q_scale);
        if (!(w_event > 0.0) || !std::isfinite(w_event)) continue;

        // Leading reco jet (max E, |eta|<0.7).
        int leadidx = -1;
        float maxe = -1.0f;
        for (int ir = 0; ir < nJetsReco; ++ir) {
            if (std::abs(jet_reco_eta[ir]) >= 0.7f) continue;
            if (jet_reco_e[ir] > maxe) { maxe = jet_reco_e[ir]; leadidx = ir; }
        }
        if (leadidx < 0) continue;

        // Truth match for the leading jet only.
        // Coinc events: full ΔR<0.3. No-coinc events: |Δφ|<0.3 (η unreliable).
        int   bestit   = -1;
        float bestdist = kMatchDR;
        for (int it = 0; it < nJetsTruth; ++it) {
            double dphi = jet_reco_phi[leadidx] - jet_truth_phi[it];
            while (dphi >  M_PI) dphi -= 2.0 * M_PI;
            while (dphi < -M_PI) dphi += 2.0 * M_PI;
            double dist;
            if (mbd_coinc) {
                const double deta = jet_reco_eta[leadidx] - jet_truth_eta[it];
                dist = std::sqrt(dphi*dphi + deta*deta);
            } else {
                dist = std::abs(dphi);
            }
            if (dist < bestdist) { bestdist = static_cast<float>(dist); bestit = it; }
        }
        // If a truth match is found, JER-smear; otherwise (fake jet) keep
        // the raw reco values and still count the event.
        double e_smear, pt_smear;
        if (bestit >= 0) {
            const double truth_pt = jet_truth_pt[bestit];
            const double truth_e  = truth_pt * std::cosh(jet_truth_eta[bestit]);
            const double sig_e    = kAdditionalJERSmear * truth_e;
            const double sig_pt   = kAdditionalJERSmear * truth_pt;
            e_smear  = static_cast<double>(jet_reco_e[leadidx])        + rng.Gaus(0.0, sig_e);
            pt_smear = static_cast<double>(jet_reco_pt_calib[leadidx]) + rng.Gaus(0.0, sig_pt);
            if (e_smear  < 0.0) e_smear  = 0.0;
            if (pt_smear < 0.0) pt_smear = 0.0;
        } else {
            e_smear  = jet_reco_e[leadidx];
            pt_smear = jet_reco_pt_calib[leadidx];
        }

        // Use MC-scaled MBD-charge centrality binning (FindCentBinMC), same as Unfolding.
        const int cb = FindCentBinMC(mbd_charge_sum);

        hs.hdenall[nCentBins]   ->Fill(e_smear,  w_event);
        hs.hdenall_pt[nCentBins]->Fill(pt_smear, w_event);
        if (cb >= 0) {
            hs.hdenall[cb]   ->Fill(e_smear,  w_event);
            hs.hdenall_pt[cb]->Fill(pt_smear, w_event);
        }
        if (mbd_coinc) {
            hs.hnumall[nCentBins]   ->Fill(e_smear,  w_event);
            hs.hnumall_pt[nCentBins]->Fill(pt_smear, w_event);
            if (cb >= 0) {
                hs.hnumall[cb]   ->Fill(e_smear,  w_event);
                hs.hnumall_pt[cb]->Fill(pt_smear, w_event);
            }
        }
    }

    if (h_vz)  delete h_vz;
    if (h_mbd) delete h_mbd;
    f->Close();
    return true;
}

void compute_efficiencies(const HistSet& hs,
                          std::vector<TH1D*>& heffall,
                          std::vector<TH1D*>& heffall_pt,
                          std::vector<TGraphAsymmErrors*>& geffall,
                          std::vector<TGraphAsymmErrors*>& geffall_pt)
{
    heffall   .assign(kCentBins, nullptr);
    heffall_pt.assign(kCentBins, nullptr);
    geffall   .assign(kCentBins, nullptr);
    geffall_pt.assign(kCentBins, nullptr);
    for (int i = 0; i < kCentBins; ++i) {
        const std::string cent_tag = (i == nCentBins) ? "all" : Form("cent%d", i);
        auto pe  = mbdeff::compute_eff_pair(hs.hnumall[i],    hs.hdenall[i],
                                            std::string("heffall_")    + cent_tag);
        auto ppt = mbdeff::compute_eff_pair(hs.hnumall_pt[i], hs.hdenall_pt[i],
                                            std::string("heffall_pt_") + cent_tag);
        heffall   [i] = pe .h; geffall   [i] = pe .g;
        heffall_pt[i] = ppt.h; geffall_pt[i] = ppt.g;
    }
}

}  // namespace

void dombdeff_mc(const bool applyDijetCut = false, int nworkers = 32)
{
    const std::string fout_name = applyDijetCut ? "mbdeff_mc_dijet1.root"
                                                : "mbdeff_mc_dijet0.root";
    const std::string tag       = applyDijetCut ? "dijet1" : "dijet0";

    // Per-configuration vz reweight file.
    const std::string vz_file = std::string("weightoutput/out_weights_datamc_vzweight_") + tag + ".root";

    TFile* fvz = TFile::Open(vz_file.c_str(), "READ");
    if (!fvz || fvz->IsZombie()) { std::cerr << "cannot open " << vz_file << std::endl; return; }
    TH1D* h_vz_in = static_cast<TH1D*>(fvz->Get("h_vz_ratio"));
    if (!h_vz_in) { std::cerr << "missing h_vz_ratio in " << vz_file << std::endl; fvz->Close(); return; }
    TH1D* h_vz_ratio = static_cast<TH1D*>(h_vz_in->Clone("h_vz_ratio_master"));
    h_vz_ratio->SetDirectory(nullptr);
    fvz->Close();

    TFile* fmbd = TFile::Open(kMbdRatioFile, "READ");
    TH1D* h_mbd_ratio = nullptr;
    if (fmbd && !fmbd->IsZombie()) {
        TH1D* h_mbd_in = static_cast<TH1D*>(fmbd->Get(kMbdRatioHist));
        if (h_mbd_in) {
            h_mbd_ratio = static_cast<TH1D*>(h_mbd_in->Clone("h_mbd_ratio_master"));
            h_mbd_ratio->SetDirectory(nullptr);
        }
        fmbd->Close();
    }
    if (!h_mbd_ratio) std::cerr << "WARNING: missing h_ratio_mbd_charge_sum; MBD reweight = 1" << std::endl;

    const double mbd_q_scale = GetMbdChargeSumScaleMC();

    TFile* fprobe = TFile::Open(kInputFile, "READ");
    if (!fprobe || fprobe->IsZombie()) { std::cerr << "cannot open " << kInputFile << std::endl; return; }
    TTree* tprobe = static_cast<TTree*>(fprobe->Get("tree"));
    const Long64_t nentries = tprobe ? tprobe->GetEntries() : 0;
    fprobe->Close();
    if (nentries == 0) { std::cerr << "empty tree" << std::endl; return; }

    if (nworkers < 1) nworkers = 1;
    if (nworkers > nentries) nworkers = static_cast<int>(nentries);

    HistSet merged{};
    make_hist_set(merged);

    if (nworkers == 1) {
        std::cout << "dombdeff_mc: serial, nentries=" << nentries << std::endl;
        if (!run_range(0, nentries, merged, h_vz_ratio, h_mbd_ratio, mbd_q_scale, applyDijetCut)) {
            std::cerr << "serial run failed" << std::endl;
            delete_hist_set(merged); return;
        }
    } else {
        std::vector<Long64_t> starts(nworkers), ends(nworkers);
        for (int iw = 0; iw < nworkers; ++iw) {
            starts[iw] = (nentries * iw) / nworkers;
            ends[iw]   = (nentries * (iw + 1)) / nworkers;
        }

        std::vector<pid_t> pids(nworkers, 0);
        std::vector<std::string> partials(nworkers);
        std::cout << "dombdeff_mc: launching " << nworkers << " workers for "
                  << nentries << " entries (" << tag << ")" << std::endl;
        for (int iw = 0; iw < nworkers; ++iw) {
            partials[iw] = Form("parallel_tmp_mbdeff_mc_%s_worker%d.root", tag.c_str(), iw);
            const pid_t pid = fork();
            if (pid < 0) { std::cerr << "fork() failed worker " << iw << std::endl; pids[iw] = -1; continue; }
            if (pid == 0) {
                HistSet worker{};
                make_hist_set(worker, Form("_worker%d", iw));
                const bool ok = run_range(starts[iw], ends[iw], worker,
                                          h_vz_ratio, h_mbd_ratio, mbd_q_scale, applyDijetCut);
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
        if (!ok) { std::cerr << "worker failure" << std::endl; delete_hist_set(merged);
                   delete h_vz_ratio; delete h_mbd_ratio; return; }

        for (int iw = 0; iw < nworkers; ++iw) {
            TFile* fpart = TFile::Open(partials[iw].c_str(), "READ");
            HistSet wr{};
            if (!read_hist_set_into(fpart, wr, Form("_worker%d", iw))) {
                std::cerr << "Failed read partial " << partials[iw] << std::endl;
                if (fpart) fpart->Close();
                delete_hist_set(merged);
                delete h_vz_ratio; delete h_mbd_ratio; return;
            }
            add_hist_set(merged, wr);
            delete_hist_set(wr);
            fpart->Close();
            std::remove(partials[iw].c_str());
        }
    }

    std::vector<TH1D*>              heffall, heffall_pt;
    std::vector<TGraphAsymmErrors*> geffall, geffall_pt;
    compute_efficiencies(merged, heffall, heffall_pt, geffall, geffall_pt);

    TFile* fout = new TFile(fout_name.c_str(), "recreate");
    fout->cd();
    for (int i = 0; i < kCentBins; ++i) {
        const std::string cent_tag = (i == nCentBins) ? "all" : Form("cent%d", i);
        merged.hnumall[i]   ->Write(Form("hnumall_%s",    cent_tag.c_str()), TObject::kOverwrite);
        merged.hdenall[i]   ->Write(Form("hdenall_%s",    cent_tag.c_str()), TObject::kOverwrite);
        heffall[i]          ->Write(Form("heffall_%s",    cent_tag.c_str()), TObject::kOverwrite);
        geffall[i]          ->Write(Form("g_heffall_%s",  cent_tag.c_str()), TObject::kOverwrite);
        merged.hnumall_pt[i]->Write(Form("hnumall_pt_%s",   cent_tag.c_str()), TObject::kOverwrite);
        merged.hdenall_pt[i]->Write(Form("hdenall_pt_%s",   cent_tag.c_str()), TObject::kOverwrite);
        heffall_pt[i]       ->Write(Form("heffall_pt_%s",   cent_tag.c_str()), TObject::kOverwrite);
        geffall_pt[i]       ->Write(Form("g_heffall_pt_%s", cent_tag.c_str()), TObject::kOverwrite);
    }
    fout->Close();

    for (TH1D* h               : heffall)    delete h;
    for (TH1D* h               : heffall_pt) delete h;
    for (TGraphAsymmErrors* g  : geffall)    delete g;
    for (TGraphAsymmErrors* g  : geffall_pt) delete g;
    delete_hist_set(merged);
    delete h_vz_ratio;
    if (h_mbd_ratio) delete h_mbd_ratio;

    std::cout << "dombdeff_mc: wrote " << fout_name << std::endl;
}
