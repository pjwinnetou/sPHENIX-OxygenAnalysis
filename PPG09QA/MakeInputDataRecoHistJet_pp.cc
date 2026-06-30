#include <cmath>
#include <iostream>

#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TTree.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

// pp-specific constants
static const float  kEtaCut_data = 0.7f;
static const int    kMaxNJets_data = 200;
static const float  kEMFracCut_data = 0.9f;

void MakeInputDataRecoHistJet_pp(bool apply_reco_emfrac_cut = false)
{
  // Load trigger efficiency function
  TFile* feff = TFile::Open(
    "/sphenix/user/hanpuj/CaloDataAna24_ppg09/offline/analysis_unfold_test/output_jetefficiency.root",
    "READ");
  if (!feff || feff->IsZombie()) {
    std::cerr << "Cannot open jet efficiency file" << std::endl;
    return;
  }
  TF1* feff_func = static_cast<TF1*>(feff->Get("jettrig_04_pt_nominal"));
  if (!feff_func) {
    std::cerr << "Cannot find jettrig_04_pt_nominal in efficiency file" << std::endl;
    feff->Close();
    return;
  }
  TF1* f_eff = static_cast<TF1*>(feff_func->Clone("f_eff_local"));
  feff->Close();

  // Open data tree
  TFile* fdata = TFile::Open(UnfoldingWorkflowPP::data_tree_file(), "READ");
  if (!fdata || fdata->IsZombie()) {
    std::cerr << "Cannot open data tree file" << std::endl;
    delete f_eff;
    return;
  }
  TTree* tree = static_cast<TTree*>(fdata->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree" << std::endl;
    fdata->Close();
    delete f_eff;
    return;
  }

  Float16_t vz = 0.f;
  Short_t   nJets = 0;
  Float_t   jet_pt[kMaxNJets_data]       = {0.f};
  Float_t   jet_pt_calib[kMaxNJets_data] = {0.f};
  Float_t   jet_e[kMaxNJets_data]        = {0.f};
  Float_t   jet_eta[kMaxNJets_data]      = {0.f};
  Float_t   jet_phi[kMaxNJets_data]      = {0.f};
  Float_t   jet_emfrac[kMaxNJets_data]   = {0.f};
  Float_t   leading_jet_raw_pt;

  tree->SetBranchStatus("*", 0);
  tree->SetBranchStatus("vz",           1); tree->SetBranchAddress("vz",           &vz);
  tree->SetBranchStatus("nJets",        1); tree->SetBranchAddress("nJets",        &nJets);
  tree->SetBranchStatus("jet_pt",       1); tree->SetBranchAddress("jet_pt",       jet_pt);
  tree->SetBranchStatus("jet_pt_calib", 1); tree->SetBranchAddress("jet_pt_calib", jet_pt_calib);
  tree->SetBranchStatus("jet_e",        1); tree->SetBranchAddress("jet_e",        jet_e);
  tree->SetBranchStatus("jet_eta",      1); tree->SetBranchAddress("jet_eta",      jet_eta);
  tree->SetBranchStatus("jet_phi",      1); tree->SetBranchAddress("jet_phi",      jet_phi);
  tree->SetBranchStatus("jet_emfrac",   1); tree->SetBranchAddress("jet_emfrac",   jet_emfrac);
  tree->SetBranchStatus("leading_jet_raw_pt",      1); tree->SetBranchAddress("leading_jet_raw_pt",      &leading_jet_raw_pt);

  // Output histograms using pp calib binning
  TH1D* h_sub_jet_pt_calib_all = new TH1D(
    "h_sub_jet_pt_calib_all",
    ";p_{T}^{reco, calib} [GeV];Counts / GeV (trigger-eff corrected)",
    n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);

  TH1D* h_sub_jet_pt_calib_all_raw = new TH1D(
    "h_sub_jet_pt_calib_all_raw",
    ";p_{T}^{reco, calib} [GeV];Counts / GeV (raw)",
    n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);

  TH1D* h_calibjet_pt_record_all = new TH1D(
    "h_calibjet_pt_record_all",
    ";p_{T}^{reco, calib} [GeV];counts (trigger-eff corrected)",
    1000, 0, 100);

  h_sub_jet_pt_calib_all->Sumw2();
  h_sub_jet_pt_calib_all_raw->Sumw2();
  h_calibjet_pt_record_all->Sumw2();
  h_sub_jet_pt_calib_all->SetDirectory(nullptr);
  h_sub_jet_pt_calib_all_raw->SetDirectory(nullptr);
  h_calibjet_pt_record_all->SetDirectory(nullptr);

  const double pt_lo = ptbinjet_calib_jettrig_pp[0];
  const double pt_hi = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];

  const Long64_t nentries = tree->GetEntries();
  std::cout << "MakeInputDataRecoHistJet_pp: " << nentries << " entries" << std::endl;

  for (Long64_t i = 0; i < nentries; ++i) {
    tree->GetEntry(i);
    if (i % 500000 == 0)
      std::cout << "  entry " << i << " / " << nentries << std::endl;

    float leadingjetpt = leading_jet_raw_pt;
    for (int j = 0; j < static_cast<int>(nJets) && j < kMaxNJets_data; ++j) {
      if (jet_e[j] < 0.f) continue;
      if (std::abs(static_cast<double>(jet_eta[j])) >= static_cast<double>(kEtaCut_data)) continue;
      if (apply_reco_emfrac_cut && jet_emfrac[j] >= kEMFracCut_data) continue;

      const double pt_c = static_cast<double>(jet_pt_calib[j]);

      // Trigger efficiency weight (computed before pT range cut for record histogram)
      const double eff = f_eff->Eval(leadingjetpt);
      const double w   = (eff > 0.0) ? 1.0 / eff : 0.0;

      if (pt_c >= 19.0) h_calibjet_pt_record_all->Fill(pt_c, w);

      if (pt_c < pt_lo || pt_c >= pt_hi) continue;

      h_sub_jet_pt_calib_all->Fill(pt_c, w);
      h_sub_jet_pt_calib_all_raw->Fill(pt_c, 1.0);
    }
  }

  h_sub_jet_pt_calib_all->Scale(1/0.95);
  h_calibjet_pt_record_all->Scale(1/0.95);

  fdata->Close();
  delete f_eff;

  TFile* fout = TFile::Open(UnfoldingWorkflowPP::inputdata_file(apply_reco_emfrac_cut), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Cannot create " << UnfoldingWorkflowPP::inputdata_file(apply_reco_emfrac_cut) << std::endl;
    return;
  }
  fout->cd();
  h_sub_jet_pt_calib_all->Write();
  h_sub_jet_pt_calib_all_raw->Write();
  h_calibjet_pt_record_all->Write();
  fout->Close();

  std::cout << "MakeInputDataRecoHistJet_pp: done -> "
            << UnfoldingWorkflowPP::inputdata_file(apply_reco_emfrac_cut) << std::endl;
}
