#include <cmath>
#include <iostream>

#include "TFile.h"
#include "TH1D.h"
#include "TRandom3.h"
#include "TTree.h"

#include "../Headers/basicplotutils.h"

const int kMaxJets = 300;

namespace {

TRandom3 gJetSmearRandom(1234);

double get_vz_weight_jetpp(TH1D* h, const double x)
{
  if (!h) return 1.0;
  const int bin = h->FindBin(x);
  if (bin < 1 || bin > h->GetNbinsX()) return 1.0;
  const double y = h->GetBinContent(bin);
  return (y > 0.0) ? y : 1.0;
}

float smear_calibrated_jet_pt(const float jet_pt_calib)
{
  const double smeared_pt = jet_pt_calib * (1.0 + gJetSmearRandom.Gaus(0.0, kAdditionalJERSmear));
  return smeared_pt > 0.0 ? static_cast<float>(smeared_pt) : 0.0;
}

}

void makeweighthist_jetpp()
{
  // ── Load data pT histogram (produced by makePPDataJetHist.cc) ─────────────
  TFile* fData = TFile::Open("outhist_pp_jetpthist_r04.root", "READ");
  if (!fData || fData->IsZombie()) {
    std::cerr << "Cannot open outhist_pp_jetpthist_r04.root" << std::endl;
    return;
  }
  TH1D* hData = static_cast<TH1D*>(fData->Get("h_jet04_pt_calib_w"));
  hData->SetDirectory(0);
  TH1D* hDatavz = (TH1D*) fData->Get("hvz");
  hDatavz->SetDirectory(0);
  fData->Close();

  // ── Load MC tree and fill pT histogram with the same binning ──────────────
  TFile* fMC = TFile::Open("../TTrees/ppMC/outree_skimjet_thisana_inclusive_jet_merged.root", "READ");
  if (!fMC || fMC->IsZombie()) {
    std::cerr << "Cannot open MC file" << std::endl;
    return;
  }
  TTree* tree = static_cast<TTree*>(fMC->Get("tree"));

  Float_t  vz = 0, truthvz=0;
  Double_t weight = 0;
  Int_t    nJetsReco = 0;
  Float_t  jet_reco_e[kMaxJets]       = {0};
  Float_t  jet_reco_pt[kMaxJets]       = {0};
  Float_t  jet_reco_pt_calib[kMaxJets] = {0};
  Float_t  jet_reco_eta[kMaxJets]      = {0};
  Float_t  jet_reco_phi[kMaxJets]      = {0};
  Float_t  jet_reco_pt_calib_smeared[kMaxJets] = {0};

  tree->SetBranchStatus("*",0);
  tree->SetBranchStatus("vz",1);
  tree->SetBranchStatus("truthvz",1);
  tree->SetBranchStatus("weight",1);
  tree->SetBranchStatus("nJetsReco",1);
  tree->SetBranchStatus("jet_reco_pt",1);
  tree->SetBranchStatus("jet_reco_pt_calib",1);
  tree->SetBranchStatus("jet_reco_phi",1);
  tree->SetBranchStatus("jet_reco_eta",1);
  tree->SetBranchStatus("jet_reco_e",1);
  tree->SetBranchAddress("vz",&vz);
  tree->SetBranchAddress("truthvz",&truthvz);
  tree->SetBranchAddress("weight",&weight);
  tree->SetBranchAddress("nJetsReco",&nJetsReco);
  tree->SetBranchAddress("jet_reco_e",jet_reco_e);
  tree->SetBranchAddress("jet_reco_pt",jet_reco_pt);
  tree->SetBranchAddress("jet_reco_pt_calib",jet_reco_pt_calib);
  tree->SetBranchAddress("jet_reco_eta",jet_reco_eta);
  tree->SetBranchAddress("jet_reco_phi",jet_reco_phi);

  TFile* wf = new TFile("out_weights_pp_jetpt.root", "RECREATE");
  TH1D* hMC = new TH1D("h_mc_pt_calib", ";p_{T}^{calib} [GeV];", 100,0,100);
  TH1D* hMCptraw = new TH1D("h_mc_ptraw", ";p_{T}^{calib} [GeV];", 1000,0,100);
  hMCptraw->SetDirectory(0);
  hMC->SetDirectory(0);
  hMC->Sumw2();
  TH1D* hMCvz = new TH1D("h_mc_vz", ";v_{z}^{truth} [cm];",80,-200,200);
  hMCvz->SetDirectory(0);
  hMCvz->Sumw2();
  
  const Long64_t nentries = tree->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    if (i % 100000 == 0) std::cout << "  " << i << "/" << nentries << " (" << Form("%.1f", 100.*i/nentries) << "%)" << std::endl;
    tree->GetEntry(i);

/*
    int njets = 0, leadidx = -1, subidx = -1;
    float maxe_lead = -1, maxe_sub = -1;
    for(int j = 0; j<nJetsReco; ++j) {
      if(jet_reco_e[j] < kEnergyCut) continue;
      ++njets;
    }
    if (njets > kMaxNJets)  continue;
    for(int j = 0; j<nJetsReco; ++j) {
      float e = jet_reco_e[j];
      if (e > maxe_lead) {
        maxe_sub  = maxe_lead;  
        subidx   = leadidx;
        maxe_lead = e;          
        leadidx  = j;
      } 
      else if (e > maxe_sub) {
        maxe_sub = e;  subidx = j;
      }
    }

    if (leadidx < 0 || subidx < 0) continue;

    float xj = jet_reco_e[subidx] / jet_reco_e[leadidx];
    if (xj < kXjCut) continue;

    float dphi = std::abs(jet_reco_phi[subidx] - jet_reco_phi[leadidx]);
    if (dphi > M_PI) dphi = 2*M_PI - dphi;
    if (dphi < -M_PI) dphi = 2*M_PI + dphi;
    if (dphi <= kDPhiCut) continue;
*/
    hMCvz->Fill(truthvz,weight);
  }

  TH1D* hDatavzNorm = (TH1D*) hDatavz->Clone("hDatavzNorm");
  TH1D* hMCvzNorm = (TH1D*) hMCvz->Clone("hMCvzNorm");
  hDatavzNorm->Scale(1./hDatavzNorm->Integral());
  hMCvzNorm->Scale(1./hMCvzNorm->Integral());

  TH1D* hWeightvz = (TH1D*) hDatavzNorm->Clone("h_vz_weight_pp");
  hWeightvz->Divide(hMCvzNorm);
  hWeightvz->SetBinContent(0, 1.0);
  hWeightvz->SetBinError(0, 0.0);
  hWeightvz->SetBinContent(hWeightvz->GetNbinsX() + 1, 1.0);
  hWeightvz->SetBinError(hWeightvz->GetNbinsX() + 1, 0.0);

  double weightvz = 1;
  for (Long64_t i = 0; i < nentries; ++i) {
    if (i % 100000 == 0) std::cout << "  " << i << "/" << nentries << " (" << Form("%.1f", 100.*i/nentries) << "%)" << std::endl;
    tree->GetEntry(i);

    for (int j = 0; j < nJetsReco && j < kMaxJets; ++j) {
      jet_reco_pt_calib_smeared[j] = smear_calibrated_jet_pt(jet_reco_pt_calib[j]);
    }

  /*  int njets = 0, leadidx = -1, subidx = -1;
    float maxe_lead = -1, maxe_sub = -1;
    for(int j = 0; j<nJetsReco; ++j) {
      if(jet_reco_e[j] < kEnergyCut) continue;
      ++njets;
    }
    if (njets > kMaxNJets)  continue;

    for(int j = 0; j<nJetsReco; ++j) {
      float e = jet_reco_e[j];
      if (e > maxe_lead) {
        maxe_sub  = maxe_lead;  
        subidx   = leadidx;
        maxe_lead = e;          
        leadidx  = j;
      } 
      else if (e > maxe_sub) {
        maxe_sub = e;  subidx = j;
      }
    }

    if (leadidx < 0 || subidx < 0) continue;

    float xj = jet_reco_e[subidx] / jet_reco_e[leadidx];
    if (xj < kXjCut) continue;

    float dphi = std::abs(jet_reco_phi[subidx] - jet_reco_phi[leadidx]);
    if (dphi > M_PI) dphi = 2*M_PI - dphi;
    if (dphi < -M_PI) dphi = 2*M_PI + dphi;
    if (dphi <= kDPhiCut) continue;
*/
    double getvzweight = get_vz_weight_jetpp(hWeightvz, truthvz);
    double totalweight = (getvzweight>0) ? weight * getvzweight: weight;

    double vz_for_bad_eta = (vz < -990) ? 0 : vz;
    for (int j = 0; j < nJetsReco; ++j) {
      if(jet_reco_e[j]<0) continue;
      if (std::abs(jet_reco_eta[j]) > kEtaCut) continue;
      if(check_bad_jet_eta(jet_reco_eta[j], vz_for_bad_eta, 0.4)) continue;
      hMCptraw->Fill(jet_reco_pt[j], weight);
      //if(jet_reco_e[j] < kEnergyCut) continue;
      if (jet_reco_pt_calib_smeared[j] < 15) continue;
      hMC->Fill(jet_reco_pt_calib_smeared[j], totalweight);
    }
  }

  fMC->Close();


  TH1D* hDataNorm = static_cast<TH1D*>(hData->Clone("h_data_pt_norm"));
  for (int b = 1; b <= hDataNorm->GetNbinsX(); ++b) {
    if (hDataNorm->GetBinCenter(b) < 15.) { hDataNorm->SetBinContent(b, 0.); hDataNorm->SetBinError(b, 0.); }
  }
  TH1D* hMCNorm = static_cast<TH1D*>(hMC->Clone("h_mc_pt_norm"));
  hDataNorm->Scale(1. / hDataNorm->Integral());
  hMCNorm  ->Scale(1. / hMCNorm  ->Integral());

  TH1D* hWeight = static_cast<TH1D*>(hDataNorm->Clone("h_jet_pt_weight_pp"));
  hWeight->SetTitle(";p_{T}^{calib} [GeV];Data/MC weight");
  hWeight->Divide(hMCNorm);

  hData   ->Write();
  hMC     ->Write();
  hMCNorm -> Write();
  hDataNorm->Write();
  hWeight ->Write();
  hDatavz->Write();
  hMCvz->Write();
  hDatavzNorm->Write();
  hMCvzNorm->Write();
  hWeightvz->Write();
  hMCptraw->Write();
  wf->Close();
}
