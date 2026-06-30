#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include "TFile.h"
#include "TH1D.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

namespace
{
constexpr int kMaxJets = 10000;
constexpr float kVzCut = 60.0f;
constexpr float kJetEtaCut = 0.7f;
constexpr float kSubJetCalibPtCut = 16.0f;
const char *kInputPath = "../../TTrees/ppMC/outree_skimjet_thisana_inclusive_jet_merged.root";
const char *kTreeName = "tree";
const char *kOutputPath = "hist_ppMC_vz_jetpt.root";

void fill_thread_histograms(Long64_t start, Long64_t end, int thread)
{
    TFile *fin = TFile::Open(kInputPath, "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "ERROR: thread " << thread << " cannot open " << kInputPath << std::endl;
        _exit(1);
    }

    TTree *t = static_cast<TTree *>(fin->Get(kTreeName));
    if (!t) {
        std::cerr << "ERROR: thread " << thread << " cannot find tree " << kTreeName << std::endl;
        fin->Close();
        _exit(1);
    }

    Float_t vz = 0;
    Short_t mbd_nhits_north = 0;
    Short_t mbd_nhits_south = 0;
    Double_t weight = 0;
    Bool_t isdijet = false;
    Int_t nJetsRecoSub = 0;
    Float_t jet_reco_sub_pt[kMaxJets] = {0};
    Float_t jet_reco_sub_eta[kMaxJets] = {0};
    Float_t jet_reco_sub_pt_calib[kMaxJets] = {0};
    Int_t nJetsTruth = 0;
    Float_t jet_truth_pt[kMaxJets] = {0};
    Float_t jet_truth_eta[kMaxJets] = {0};

    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("vz", 1);
    t->SetBranchStatus("mbd_nhits_north", 1);
    t->SetBranchStatus("mbd_nhits_south", 1);
    t->SetBranchStatus("weight", 1);
    t->SetBranchStatus("isdijet", 1);
    t->SetBranchStatus("nJetsRecoSub", 1);
    t->SetBranchStatus("jet_reco_sub_pt", 1);
    t->SetBranchStatus("jet_reco_sub_eta", 1);
    t->SetBranchStatus("jet_reco_sub_pt_calib", 1);
    t->SetBranchStatus("nJetsTruth", 1);
    t->SetBranchStatus("jet_truth_pt", 1);
    t->SetBranchStatus("jet_truth_eta", 1);

    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
    t->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
    t->SetBranchAddress("weight", &weight);
    t->SetBranchAddress("isdijet", &isdijet);
    t->SetBranchAddress("nJetsRecoSub", &nJetsRecoSub);
    t->SetBranchAddress("jet_reco_sub_pt", jet_reco_sub_pt);
    t->SetBranchAddress("jet_reco_sub_eta", jet_reco_sub_eta);
    t->SetBranchAddress("jet_reco_sub_pt_calib", jet_reco_sub_pt_calib);
    t->SetBranchAddress("nJetsTruth", &nJetsTruth);
    t->SetBranchAddress("jet_truth_pt", jet_truth_pt);
    t->SetBranchAddress("jet_truth_eta", jet_truth_eta);

    const std::string thread_out = Form("hist_ppMC_vz_jetpt_thread%d.root", thread);
    TFile *fout = TFile::Open(thread_out.c_str(), "RECREATE");
    if (!fout || fout->IsZombie()) {
        std::cerr << "ERROR: thread " << thread << " cannot create " << thread_out << std::endl;
        fin->Close();
        _exit(1);
    }

    TH1D *h_vz = new TH1D("h_vz", ";v_{z} [cm];Weighted events", 76, -152, 152);
    TH1D *h_sub_jet_pt = new TH1D("h_sub_jet_pt", ";Subtracted jet p_{T} [GeV];Weighted jets", 100, 0, 100);
    TH1D *h_sub_jet_pt_calib = new TH1D("h_sub_jet_pt_calib", ";Subtracted calibrated jet p_{T} [GeV];Weighted jets", 100, 0, 100);
    TH1D *h_truth_jet_pt = new TH1D("h_truth_jet_pt", ";Truth jet p_{T} [GeV];Weighted jets", 100, 0, 100);
    h_vz->Sumw2();
    h_sub_jet_pt->Sumw2();
    h_sub_jet_pt_calib->Sumw2();
    h_truth_jet_pt->Sumw2();

    const Long64_t total = end - start;
    Long64_t processed = 0;
    for (Long64_t i = start; i < end; ++i) {
        t->GetEntry(i);
        if (processed % 100000 == 0) {
            std::cout << "MC pp histmaker thread " << thread << ": " << processed
                      << " / " << total << " (" << Form("%.2f", 100. * processed / std::max<Long64_t>(1, total)) << "%)" << std::endl;
        }
        ++processed;

        if (!isdijet) continue;
        if (std::abs(vz) >= kVzCut) continue;

        bool pass_subjet_cut = false;
        for (int j = 0; j < nJetsRecoSub; ++j) {
            if (jet_reco_sub_pt_calib[j] > kSubJetCalibPtCut) {
                pass_subjet_cut = true;
                break;
            }
        }
        if (pass_subjet_cut) h_vz->Fill(vz, weight);
        for (int j = 0; j < nJetsRecoSub; ++j) {
            if (std::abs(jet_reco_sub_eta[j]) >= kJetEtaCut) continue;
            h_sub_jet_pt->Fill(jet_reco_sub_pt[j], weight);
            h_sub_jet_pt_calib->Fill(jet_reco_sub_pt_calib[j], weight);
        }
        for (int j = 0; j < nJetsTruth; ++j) {
            if (std::abs(jet_truth_eta[j]) >= kJetEtaCut) continue;
            h_truth_jet_pt->Fill(jet_truth_pt[j], weight);
        }
    }

    h_vz->Write();
    h_sub_jet_pt->Write();
    h_sub_jet_pt_calib->Write();
    h_truth_jet_pt->Write();
    fout->Close();
    fin->Close();
}
}

void MakeVzJetPtMCPP(int nthreads = 4)
{
    gStyle->SetOptStat(0);
    TFile *fin = TFile::Open(kInputPath, "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "ERROR: cannot open " << kInputPath << std::endl;
        return;
    }
    TTree *t = static_cast<TTree *>(fin->Get(kTreeName));
    if (!t) {
        std::cerr << "ERROR: tree not found in merged pp MC skim" << std::endl;
        fin->Close();
        return;
    }

    const Long64_t nentries = t->GetEntries();
    fin->Close();
    if (nentries <= 0) {
        std::cerr << "ERROR: no entries in " << kInputPath << std::endl;
        return;
    }

    if (nthreads < 1) nthreads = 1;
    if (nthreads > nentries) nthreads = static_cast<int>(nentries);

    if (nthreads == 1) {
        fill_thread_histograms(0, nentries, 0);
        gSystem->Rename("hist_ppMC_vz_jetpt_thread0.root", kOutputPath);
        std::cout << "Single-thread output written to " << kOutputPath << std::endl;
        return;
    }

    const Long64_t chunk = (nentries + nthreads - 1) / nthreads;
    std::vector<pid_t> pids;
    std::vector<std::string> partfiles;
    for (int thread = 0; thread < nthreads; ++thread) {
        const Long64_t start = thread * chunk;
        const Long64_t end = std::min(nentries, start + chunk);
        if (start >= end) break;

        const pid_t pid = fork();
        if (pid == 0) {
            fill_thread_histograms(start, end, thread);
            _exit(0);
        }
        if (pid < 0) {
            std::cerr << "fork failed for thread " << thread << std::endl;
            return;
        }
        pids.push_back(pid);
        partfiles.push_back(Form("hist_ppMC_vz_jetpt_thread%d.root", thread));
    }

    bool failed = false;
    for (pid_t pid : pids) {
        int status = 0;
        if (waitpid(pid, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) failed = true;
    }
    if (failed) {
        std::cerr << "One or more MC histmaker threads failed." << std::endl;
        return;
    }

    std::string hadd_cmd = Form("hadd -f %s", kOutputPath);
    for (const auto &partfile : partfiles) hadd_cmd += " " + partfile;
    if (gSystem->Exec(hadd_cmd.c_str()) != 0) {
        std::cerr << "hadd failed for " << kOutputPath << std::endl;
        return;
    }

    for (const auto &partfile : partfiles) gSystem->Unlink(partfile.c_str());
    std::cout << "Merged output written to " << kOutputPath << " using " << nthreads << " threads." << std::endl;
}
