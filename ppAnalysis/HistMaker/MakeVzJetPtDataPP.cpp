#include <cmath>
#include <iostream>

#include "TFile.h"
#include "TH1D.h"
#include "TTree.h"
#include "TStyle.h"

namespace
{
constexpr int kMaxJets = 10000;
constexpr float kVzCut = 60.0f;
constexpr float kJetEtaCut = 0.7f;
constexpr float kSubJetCalibPtCut = 16.0f;
}

void MakeVzJetPtDataPP()
{
    gStyle->SetOptStat(0);
    TFile *fin = TFile::Open("../Skimmer/outtree_skimjetpp_data_trigger_jet10_merged.root", "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "ERROR: cannot open ../Skimmer/outtree_skimjetpp_data_trigger_jet10_merged.root" << std::endl;
        return;
    }

    TTree *t = static_cast<TTree *>(fin->Get("tree"));
    if (!t) {
        std::cerr << "ERROR: tree not found in merged pp data skim" << std::endl;
        fin->Close();
        return;
    }

    Float_t vz = 0;
    Short_t mbd_nhits_north = 0;
    Short_t mbd_nhits_south = 0;
    Short_t nJetsSub = 0;
    Float_t jet_sub_pt[kMaxJets] = {0};
    Float_t jet_sub_eta[kMaxJets] = {0};
    Float_t jet_sub_calib_pt[kMaxJets] = {0};

    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("vz", 1);
    t->SetBranchStatus("mbd_nhits_north", 1);
    t->SetBranchStatus("mbd_nhits_south", 1);
    t->SetBranchStatus("nJetsSub", 1);
    t->SetBranchStatus("jet_sub_pt", 1);
    t->SetBranchStatus("jet_sub_eta", 1);
    t->SetBranchStatus("jet_sub_calib_pt", 1);

    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
    t->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
    t->SetBranchAddress("nJetsSub", &nJetsSub);
    t->SetBranchAddress("jet_sub_pt", jet_sub_pt);
    t->SetBranchAddress("jet_sub_eta", jet_sub_eta);
    t->SetBranchAddress("jet_sub_calib_pt", jet_sub_calib_pt);

    TFile *fout = TFile::Open("hist_ppData_vz_jetpt.root", "RECREATE");
    TH1D *h_vz = new TH1D("h_vz", ";v_{z} [cm];Events", 76, -152, 152);
    TH1D *h_sub_jet_pt = new TH1D("h_sub_jet_pt", ";Subtracted jet p_{T} [GeV];Jets", 100, 0, 100);
    TH1D *h_sub_jet_pt_calib = new TH1D("h_sub_jet_pt_calib", ";Subtracted calibrated jet p_{T} [GeV];Jets", 100, 0, 100);

    const Long64_t nentries = t->GetEntries();
    for (Long64_t i = 0; i < nentries; ++i) {
        t->GetEntry(i);
        if (i % 100000 == 0) {
            std::cout << "Data pp histmaker: " << i << " / " << nentries
                      << " (" << Form("%.2f", 100. * i / nentries) << "%)" << std::endl;
        }

        if (std::abs(vz) >= kVzCut) continue;

        bool pass_subjet_cut = false;
        for (int j = 0; j < nJetsSub; ++j) {
            if (jet_sub_calib_pt[j] > kSubJetCalibPtCut) {
                pass_subjet_cut = true;
                break;
            }
        }
        if (pass_subjet_cut) h_vz->Fill(vz);
        for (int j = 0; j < nJetsSub; ++j) {
            if (std::abs(jet_sub_eta[j]) >= kJetEtaCut) continue;
            h_sub_jet_pt->Fill(jet_sub_pt[j]);
            h_sub_jet_pt_calib->Fill(jet_sub_calib_pt[j]);
        }
    }

    h_vz->Write();
    h_sub_jet_pt->Write();
    h_sub_jet_pt_calib->Write();
    fout->Close();
    fin->Close();
}
