#include <cmath>
#include <iostream>

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TTree.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

// pp-specific constants
static const float  kEtaCut_pp   = 0.7f;
static const int    kMaxNJets_pp = 200;
static const float  kEMFracCut_pp = 0.9f;

void MakeBasicHistsJets_pp(bool apply_reco_emfrac_cut = false)
{
  TFile* fdata = TFile::Open(UnfoldingWorkflowPP::data_tree_file(), "READ");
  if (!fdata || fdata->IsZombie()) {
    std::cerr << "Cannot open data tree file" << std::endl;
    return;
  }

  TTree* tree = static_cast<TTree*>(fdata->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree in data file" << std::endl;
    fdata->Close();
    return;
  }

  Float16_t vz = 0.f;
  Short_t   nJets = 0;
  Float_t   jet_pt[kMaxNJets_pp]       = {0.f};
  Float_t   jet_pt_calib[kMaxNJets_pp] = {0.f};
  Float_t   jet_e[kMaxNJets_pp]        = {0.f};
  Float_t   jet_eta[kMaxNJets_pp]      = {0.f};
  Float_t   jet_phi[kMaxNJets_pp]      = {0.f};
  Float_t   jet_emfrac[kMaxNJets_pp]   = {0.f};

  tree->SetBranchStatus("*", 0);
  tree->SetBranchStatus("vz",           1); tree->SetBranchAddress("vz",           &vz);
  tree->SetBranchStatus("nJets",        1); tree->SetBranchAddress("nJets",        &nJets);
  tree->SetBranchStatus("jet_pt",       1); tree->SetBranchAddress("jet_pt",       jet_pt);
  tree->SetBranchStatus("jet_pt_calib", 1); tree->SetBranchAddress("jet_pt_calib", jet_pt_calib);
  tree->SetBranchStatus("jet_e",        1); tree->SetBranchAddress("jet_e",        jet_e);
  tree->SetBranchStatus("jet_eta",      1); tree->SetBranchAddress("jet_eta",      jet_eta);
  tree->SetBranchStatus("jet_phi",      1); tree->SetBranchAddress("jet_phi",      jet_phi);
  tree->SetBranchStatus("jet_emfrac",   1); tree->SetBranchAddress("jet_emfrac",   jet_emfrac);

  // QA histograms
  TH1D* h_vz          = new TH1D("h_vz",          ";v_{z} [cm];Events", 80, -200., 200.);
  TH1D* h_nJets       = new TH1D("h_nJets",       ";N_{jets};Events", 20, -0.5, 19.5);
  TH1D* h_jet_pt_calib_all = new TH1D("h_jet_pt_calib_all", ";p_{T}^{calib} [GeV];Counts", 100, 0., 200.);
  TH1D* h_jet_eta_all = new TH1D("h_jet_eta_all", ";#eta^{jet};Counts", 60, -3., 3.);
  TH1D* h_jet_phi_all = new TH1D("h_jet_phi_all", ";#phi^{jet};Counts", 64, -M_PI, M_PI);

  // Sumw2
  h_vz->Sumw2();
  h_nJets->Sumw2();
  h_jet_pt_calib_all->Sumw2();
  h_jet_eta_all->Sumw2();
  h_jet_phi_all->Sumw2();
  h_vz->SetDirectory(nullptr);
  h_nJets->SetDirectory(nullptr);
  h_jet_pt_calib_all->SetDirectory(nullptr);
  h_jet_eta_all->SetDirectory(nullptr);
  h_jet_phi_all->SetDirectory(nullptr);

  const Long64_t nentries = tree->GetEntries();
  std::cout << "MakeBasicHistsJets_pp: " << nentries << " entries" << std::endl;

  for (Long64_t i = 0; i < nentries; ++i) {
    tree->GetEntry(i);
    if (i % 500000 == 0)
      std::cout << "  entry " << i << " / " << nentries << std::endl;

    h_nJets->Fill(static_cast<double>(nJets));

    bool has_good_reco = false;
    for (int j = 0; j < static_cast<int>(nJets) && j < kMaxNJets_pp; ++j) {
      if (jet_e[j] < 0.f) continue;
      h_jet_eta_all->Fill(static_cast<double>(jet_eta[j]));
      h_jet_phi_all->Fill(static_cast<double>(jet_phi[j]));
      if (std::abs(static_cast<double>(jet_eta[j])) >= static_cast<double>(kEtaCut_pp)) continue;
      if (apply_reco_emfrac_cut && jet_emfrac[j] >= kEMFracCut_pp) continue;
      has_good_reco = true;
      h_jet_pt_calib_all->Fill(static_cast<double>(jet_pt_calib[j]));
    }
    if (has_good_reco) h_vz->Fill(static_cast<double>(vz));
  }

  fdata->Close();

  TFile* fout = TFile::Open(UnfoldingWorkflowPP::basichistdata_file(apply_reco_emfrac_cut), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Cannot create " << UnfoldingWorkflowPP::basichistdata_file(apply_reco_emfrac_cut) << std::endl;
    return;
  }

  fout->cd();
  h_vz->Write();
  h_nJets->Write();
  h_jet_pt_calib_all->Write();
  h_jet_eta_all->Write();
  h_jet_phi_all->Write();
  fout->Close();

  std::cout << "MakeBasicHistsJets_pp: done, output -> "
            << UnfoldingWorkflowPP::basichistdata_file(apply_reco_emfrac_cut) << std::endl;
}
