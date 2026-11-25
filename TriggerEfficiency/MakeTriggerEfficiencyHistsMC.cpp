#include <cmath>
#include <iostream>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>
#include "TFile.h"
#include "TTree.h"
#include "TH2D.h"
#include "TSystem.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/jersmear.h"
#include "../Headers/truth_sumet_weight.h"

namespace {
    double trigeff_hist_weight(TH1D* h, double x)
    {
        if (!h) return 1.0;
        const int b = h->FindBin(x);
        if (b < 1 || b > h->GetNbinsX()) return 1.0;
        const double w = h->GetBinContent(b);
        return (w > 0.0) ? w : 1.0;
    }
}

static bool MakeTriggerEfficiencyHistsMC_worker(Long64_t start, Long64_t end, int thread, const std::string& partial)
{
    TFile* fvz = TFile::Open("../Corrections/weightoutput/out_weights_datamc_vzweight_dijet1.root", "READ");
    TH1D* h_vz_ratio = (fvz && !fvz->IsZombie()) ? static_cast<TH1D*>(fvz->Get("h_vz_ratio")) : nullptr;
    if (h_vz_ratio) { h_vz_ratio = static_cast<TH1D*>(h_vz_ratio->Clone("h_vz_ratio_trigeff")); h_vz_ratio->SetDirectory(nullptr); }
    if (fvz) fvz->Close();
    if (!h_vz_ratio) std::cerr << "WARNING: no vz weight loaded; vz weight = 1" << std::endl;
    TFile* fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    TH1D* h_cent_ratio = (fmbd && !fmbd->IsZombie()) ? static_cast<TH1D*>(fmbd->Get("h_ratio_cent")) : nullptr;
    if (h_cent_ratio) { h_cent_ratio = static_cast<TH1D*>(h_cent_ratio->Clone("h_cent_ratio_trigeff")); h_cent_ratio->SetDirectory(nullptr); }
    if (fmbd) fmbd->Close();
    if (!h_cent_ratio) std::cerr << "WARNING: no centbin weight loaded; centbin weight = 1" << std::endl;

    TFile* f = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
    if (!f || f->IsZombie()) { std::cerr << "Cannot open MC skim" << std::endl; return false; }
    TTree* t = static_cast<TTree*>(f->Get("tree"));
    if (!t) { std::cerr << "Cannot get tree" << std::endl; return false; }
    jettreesetup(t, true);
    Bool_t trig_jet12 = false;
    t->SetBranchAddress("trig_jet12", &trig_jet12);

    const char* var[2] = {"raw", "smear"};
    const char* sel[2] = {"all", "trig"};
    TH2D* h[kNR][2][2];
    for (int r = 0; r < kNR; ++r)
        for (int v = 0; v < 2; ++v)
            for (int s = 0; s < 2; ++s) {
                h[r][v][s] = new TH2D(Form("h_lead_reco_%s_%s_%s", var[v], sel[s], kJetRSuffix[r]),
                                      ";leading reco jet p_{T}^{calib} [GeV];centbin", 80, 0, 80, 100, 0, 100);
                h[r][v][s]->Sumw2();
            }
    Float_t pt_sm[kMaxJetTreeBranch];
    for (Long64_t i = start; i < end; ++i) {
        t->GetEntry(i);
        if ((i - start) % 1000000 == 0) std::cout << "Thread " << thread << " entry " << (i - start) << " / " << (end - start) << std::endl;
        if (!PassAnalysisVzCut(vz)) continue;
        const double w = weight * GetTruthSumETSmearWeight(totaltruth_et)
                       * trigeff_hist_weight(h_vz_ratio, vz) * trigeff_hist_weight(h_cent_ratio, centbin + 0.5);
        if (!(w > 0.0)) continue;
        const double cb = centbin + 0.5;
        for (int r = 0; r < kNR; ++r) {
            jer_smear_event(nJetsReco[r], jet_reco_pt_calib[r], jet_reco_eta[r], jet_reco_phi[r],
                            nJetsTruth[r], jet_truth_pt[r], jet_truth_eta[r], jet_truth_phi[r], nullptr, pt_sm);
            float lead[2] = {-1.f, -1.f}; int ilead[2] = {-1, -1};
            for (int j = 0; j < nJetsReco[r]; ++j) {
                if (jet_reco_e[r][j] < 0) continue;
                if (jet_reco_pt_calib[r][j] > lead[0]) { lead[0] = jet_reco_pt_calib[r][j]; ilead[0] = j; }
                if (pt_sm[j] > lead[1]) { lead[1] = pt_sm[j]; ilead[1] = j; }
            }
            for (int v = 0; v < 2; ++v)
                if (ilead[v] >= 0 && std::abs(jet_reco_eta[r][ilead[v]]) >= jet_eta_cut_r[r]) lead[v] = -1.f;
            for (int v = 0; v < 2; ++v) {
                if (lead[v] < 0) continue;
                h[r][v][0]->Fill(lead[v], cb, w);
                if (trig_jet12) h[r][v][1]->Fill(lead[v], cb, w);
            }
        }
    }
    TFile* fo = new TFile(partial.c_str(), "RECREATE");
    for (int r = 0; r < kNR; ++r) for (int v = 0; v < 2; ++v) for (int s = 0; s < 2; ++s) h[r][v][s]->Write();
    fo->Close();
    f->Close();
    return true;
}

void MakeTriggerEfficiencyHistsMC(int nthreads = 1)
{
    if (nthreads < 1) nthreads = 1;
    Long64_t nentries = 0;
    {
        TFile* fp = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
        if (!fp || fp->IsZombie()) { std::cerr << "Cannot open MC skim" << std::endl; return; }
        TTree* tp = static_cast<TTree*>(fp->Get("tree"));
        if (!tp) { std::cerr << "Cannot get tree" << std::endl; return; }
        nentries = tp->GetEntries();
        fp->Close();
    }
    const std::string prefix = "tmp_trigeff_mc";
    const std::string merged = "trigeff_mc_hists.root";
    std::vector<pid_t> pids;
    for (int i = 0; i < nthreads; ++i) {
        const Long64_t per = nentries / nthreads;
        const Long64_t start = i * per;
        const Long64_t end = (i == nthreads - 1) ? nentries : (i + 1) * per;
        const pid_t pid = fork();
        if (pid == 0) {
            const bool ok = MakeTriggerEfficiencyHistsMC_worker(start, end, i, Form("%s_thread%d.root", prefix.c_str(), i));
            _exit(ok ? 0 : 1);
        } else if (pid < 0) { std::cerr << "Fork failed!" << std::endl; return; }
        pids.push_back(pid);
    }
    bool all_success = true;
    for (pid_t pid : pids) {
        int status = 0;
        if (waitpid(pid, &status, 0) == -1 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) { std::cerr << "Process " << pid << " exited with error!" << std::endl; all_success = false; }
    }
    if (!all_success) { std::cerr << "One or more threads failed..." << std::endl; return; }
    const std::string merge_cmd = Form("hadd -d $TMPDIR -f %s %s_thread*.root", merged.c_str(), prefix.c_str());
    std::cout << "Merging output files with command: " << merge_cmd << std::endl;
    if (system(merge_cmd.c_str()) != 0) { std::cerr << "Error merging files!" << std::endl; return; }
    system(Form("rm %s_thread*.root", prefix.c_str()));
    std::cout << "Done. Output: " << merged << std::endl;
}
