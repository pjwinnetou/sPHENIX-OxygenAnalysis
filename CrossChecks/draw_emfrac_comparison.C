#include <algorithm>
#include <cmath>
#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/caloetreweight.h"
#include "../Headers/jettreesetup.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace {
constexpr double kEmfracPtEdges[] = {19.0, 25.0, 30.0, 40.0, 50.0, 60.0, 70.0};
constexpr int kNEmfracPtBins = sizeof(kEmfracPtEdges) / sizeof(kEmfracPtEdges[0]) - 1;
constexpr int kEmfracRebinUniform = 4;
constexpr double kRatioYMax = 3.9;
constexpr int kPPMCMaxJets = 300;

int rebin_emfrac_uniform(bool /*usedijet*/, int /*ipt_spec*/) { return kEmfracRebinUniform; }

bool use_full_pt_range(double pt_lo, double pt_hi)
{
  return std::abs(pt_lo - kEmfracPtEdges[0]) < 1e-6 &&
         std::abs(pt_hi - kEmfracPtEdges[kNEmfracPtBins]) < 1e-6;
}

TH1D *build_data_hist(TFile *fdata, int cent, int ipt_spec, const char* rSuffix)
{
  if (ipt_spec < 0) {
    TH1D *hout = nullptr;
    for (int ipt = 0; ipt < kNEmfracPtBins; ++ipt) {
      const char *name = (cent < 0) ? Form("h_sub_jet_emcalfrac_timecut_ptbin_%d_%s", ipt, rSuffix)
                                     : Form("h_sub_jet_emcalfrac_timecut_ptbin_%d_cent_%d_%s", ipt, cent, rSuffix);
      TH1D *h = static_cast<TH1D *>(fdata->Get(name));
      if (!h) {
        std::cerr << "WARNING: missing " << name << std::endl;
        continue;
      }
      if (!hout) {
        hout = static_cast<TH1D *>(h->Clone(Form("h_emcalfrac_data_sum_cent%d_%s", cent, rSuffix)));
        hout->SetDirectory(nullptr);
        hout->Reset("ICES");
        hout->Sumw2();
      }
      hout->Add(h);
    }
    return hout;
  }

  const char *name = (cent < 0) ? Form("h_sub_jet_emcalfrac_timecut_ptbin_%d_%s", ipt_spec, rSuffix)
                                 : Form("h_sub_jet_emcalfrac_timecut_ptbin_%d_cent_%d_%s", ipt_spec, cent, rSuffix);
  TH1D *h = static_cast<TH1D *>(fdata->Get(name));
  if (!h) {
    std::cerr << "WARNING: missing " << name << std::endl;
    return nullptr;
  }
  TH1D *hout = static_cast<TH1D *>(h->Clone(Form("h_emcalfrac_data_cent%d_pt%d_%s", cent, ipt_spec, rSuffix)));
  hout->SetDirectory(nullptr);
  return hout;
}

void normalize(TH1D *h)
{
  if (!h) return;
  const double integral = h->Integral();
  if (integral > 0.0) h->Scale(1.0 / integral);
}

double pass_fraction(TH1D *h)
{
  if (!h) return 0.0;
  const double denom = h->Integral();
  if (denom <= 0.0) return 0.0;
  const int first = h->FindBin(std::nextafter(kJetEmcalMinFractionCut, kJetEmcalMaxFractionCut));
  const int last = h->FindBin(std::nextafter(kJetEmcalMaxFractionCut, kJetEmcalMinFractionCut));
  return h->Integral(first, last) / denom;
}

TH1D *make_ratio(TH1D *hdata, TH1D *hmc, const char *name)
{
  TH1D *hr = static_cast<TH1D *>(hdata->Clone(name));
  hr->SetDirectory(nullptr);
  for (int ib = 1; ib <= hr->GetNbinsX(); ++ib) {
    const double d = hdata->GetBinContent(ib);
    const double de = hdata->GetBinError(ib);
    const double m = hmc->GetBinContent(ib);
    const double me = hmc->GetBinError(ib);
    if (m <= 0.0) {
      hr->SetBinContent(ib, 0.0);
      hr->SetBinError(ib, 0.0);
      continue;
    }
    hr->SetBinContent(ib, d / m);
    hr->SetBinError(ib, std::hypot(de / m, d * me / (m * m)));
  }
  return hr;
}

TH1D *build_ppdata_hist_ptall()
{
  TFile *fpp = TFile::Open("../Skimmer/outree_skimppjet_merged.root", "READ");
  TTree *tpp = static_cast<TTree *>(fpp->Get("tree"));

  Short_t nJetsReco = 0;
  Float_t jet_reco_pt[kPPMCMaxJets] = {0.};
  Float_t jet_reco_e[kPPMCMaxJets] = {0.};
  Float_t jet_reco_eta[kPPMCMaxJets] = {0.};
  Float_t jet_reco_emfrac[kPPMCMaxJets] = {0.};
  Float_t vz = 0;

  tpp->SetBranchStatus("*", 0);
  tpp->SetBranchStatus("vz", 1);
  tpp->SetBranchStatus("nJets", 1);
  tpp->SetBranchStatus("jet_pt", 1);
  tpp->SetBranchStatus("jet_e", 1);
  tpp->SetBranchStatus("jet_eta", 1);
  tpp->SetBranchStatus("jet_emfrac", 1);

  tpp->SetBranchAddress("vz", &vz);
  tpp->SetBranchAddress("nJets", &nJetsReco);
  tpp->SetBranchAddress("jet_pt", jet_reco_pt);
  tpp->SetBranchAddress("jet_e", jet_reco_e);
  tpp->SetBranchAddress("jet_eta", jet_reco_eta);
  tpp->SetBranchAddress("jet_emfrac", jet_reco_emfrac);

  TH1D *hpp = new TH1D("h_emcalfrac_ppdata_ptall", ";EMCal energy fraction;Counts", 100, 0.0, 1.0);
  hpp->SetDirectory(nullptr);
  hpp->Sumw2();

  const Long64_t nentries = tpp->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    tpp->GetEntry(i);
    if(i %100000==0) std::cout << "ppMC entry " << i << " / " << nentries << "(" << (float) i/nentries*100 << "%)" << std::endl;
    if(abs(vz) > 60) continue;
    const float vz_for_bad_eta = (vz < -990) ? 0 : vz;

    const int nj = std::min<int>(nJetsReco, kPPMCMaxJets);
    for (int j = 0; j < nj; ++j) {
      if(jet_reco_e[j] < 0 ) continue;
      if (jet_reco_pt[j] < kEmfracPtEdges[0]) continue;
      if (check_bad_jet_eta(jet_reco_eta[j], vz_for_bad_eta, 0.4)) continue;
      if (std::abs(jet_reco_eta[j]) >= jet_eta_cut) continue;
      hpp->Fill(jet_reco_emfrac[j]);
    }
  }

  fpp->Close();
  return hpp;
}

TH1D *build_ppdata_hist_range(double pt_lo, double pt_hi)
{
  if (use_full_pt_range(pt_lo, pt_hi)) return build_ppdata_hist_ptall();

  TFile *fpp = TFile::Open("../Skimmer/outree_skimppjet_merged.root", "READ");
  TTree *tpp = fpp ? static_cast<TTree *>(fpp->Get("tree")) : nullptr;
  if (!fpp || fpp->IsZombie() || !tpp) {
    std::cerr << "ERROR: cannot open pp data tree for custom pT range" << std::endl;
    if (fpp) fpp->Close();
    return nullptr;
  }

  Short_t nJetsReco = 0;
  Float_t jet_reco_pt[kPPMCMaxJets] = {0.};
  Float_t jet_reco_e[kPPMCMaxJets] = {0.};
  Float_t jet_reco_eta[kPPMCMaxJets] = {0.};
  Float_t jet_reco_emfrac[kPPMCMaxJets] = {0.};
  Float_t vz = 0;

  tpp->SetBranchStatus("*", 0);
  tpp->SetBranchStatus("vz", 1);
  tpp->SetBranchStatus("nJets", 1);
  tpp->SetBranchStatus("jet_pt", 1);
  tpp->SetBranchStatus("jet_e", 1);
  tpp->SetBranchStatus("jet_eta", 1);
  tpp->SetBranchStatus("jet_emfrac", 1);

  tpp->SetBranchAddress("vz", &vz);
  tpp->SetBranchAddress("nJets", &nJetsReco);
  tpp->SetBranchAddress("jet_pt", jet_reco_pt);
  tpp->SetBranchAddress("jet_e", jet_reco_e);
  tpp->SetBranchAddress("jet_eta", jet_reco_eta);
  tpp->SetBranchAddress("jet_emfrac", jet_reco_emfrac);

  TH1D *hpp = new TH1D(Form("h_emcalfrac_ppdata_%.0fto%.0f", pt_lo, pt_hi),
                       ";EMCal energy fraction;Counts", 100, 0.0, 1.0);
  hpp->SetDirectory(nullptr);
  hpp->Sumw2();

  const Long64_t nentries = tpp->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    tpp->GetEntry(i);
    if (i % 100000 == 0) {
      std::cout << "pp data entry " << i << " / " << nentries
                << " (" << static_cast<float>(i) / nentries * 100 << "%)" << std::endl;
    }
    if (std::abs(vz) > 60) continue;
    const float vz_for_bad_eta = (vz < -990) ? 0 : vz;

    const int nj = std::min<int>(nJetsReco, kPPMCMaxJets);
    for (int j = 0; j < nj; ++j) {
      if (jet_reco_e[j] < 0) continue;
      if (jet_reco_pt[j] < pt_lo || jet_reco_pt[j] >= pt_hi) continue;
      if (check_bad_jet_eta(jet_reco_eta[j], vz_for_bad_eta, 0.4)) continue;
      if (std::abs(jet_reco_eta[j]) >= jet_eta_cut) continue;
      hpp->Fill(jet_reco_emfrac[j]);
    }
  }

  fpp->Close();
  return hpp;
}

TH1D *build_ppmc_hist_ptall()
{
  TFile *fpp = TFile::Open("../TTrees/ppMC/outree_skimjet_inclusive_jet_merged.root", "READ");
  TTree *tpp = static_cast<TTree *>(fpp->Get("tree"));

  Int_t nJetsReco = 0;
  Float_t jet_reco_pt[kPPMCMaxJets] = {0.};
  Float_t jet_reco_e[kPPMCMaxJets] = {0.};
  Float_t jet_reco_eta[kPPMCMaxJets] = {0.};
  Float_t jet_reco_emfrac[kPPMCMaxJets] = {0.};
  Double_t weight = 1.0;
  Float_t vz = 0;

  tpp->SetBranchStatus("*", 0);
  tpp->SetBranchStatus("vz", 1);
  tpp->SetBranchStatus("nJetsReco", 1);
  tpp->SetBranchStatus("jet_reco_pt", 1);
  tpp->SetBranchStatus("jet_reco_e", 1);
  tpp->SetBranchStatus("jet_reco_eta", 1);
  tpp->SetBranchStatus("jet_reco_emfrac", 1);
  if (tpp->GetBranch("weight")) tpp->SetBranchStatus("weight", 1);

  tpp->SetBranchAddress("vz", &vz);
  tpp->SetBranchAddress("nJetsReco", &nJetsReco);
  tpp->SetBranchAddress("jet_reco_pt", jet_reco_pt);
  tpp->SetBranchAddress("jet_reco_e", jet_reco_e);
  tpp->SetBranchAddress("jet_reco_eta", jet_reco_eta);
  tpp->SetBranchAddress("jet_reco_emfrac", jet_reco_emfrac);
  if (tpp->GetBranch("weight")) tpp->SetBranchAddress("weight", &weight);

  TH1D *hpp = new TH1D("h_emcalfrac_ppmc_ptall", ";EMCal energy fraction;Weighted counts", 100, 0.0, 1.0);
  hpp->SetDirectory(nullptr);
  hpp->Sumw2();

  const Long64_t nentries = tpp->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    tpp->GetEntry(i);
    if(i %100000==0) std::cout << "ppMC entry " << i << " / " << nentries << "(" << (float) i/nentries*100 << "%)" << std::endl;
    if(abs(vz) > 60) continue;
    const float vz_for_bad_eta = (vz < -990) ? 0 : vz;

    const int nj = std::min<int>(nJetsReco, kPPMCMaxJets);
    for (int j = 0; j < nj; ++j) {
      if(jet_reco_e[j] < 0 ) continue;
      if (jet_reco_pt[j] < kEmfracPtEdges[0]) continue;
      if (check_bad_jet_eta(jet_reco_eta[j], vz_for_bad_eta, 0.4)) continue;
      if (std::abs(jet_reco_eta[j]) >= jet_eta_cut) continue;
      hpp->Fill(jet_reco_emfrac[j], weight);
    }
  }

  fpp->Close();
  return hpp;
}

TH1D *build_ppmc_hist_range(double pt_lo, double pt_hi)
{
  if (use_full_pt_range(pt_lo, pt_hi)) return build_ppmc_hist_ptall();

  TFile *fpp = TFile::Open("../TTrees/ppMC/outree_skimjet_inclusive_jet_merged.root", "READ");
  TTree *tpp = fpp ? static_cast<TTree *>(fpp->Get("tree")) : nullptr;
  if (!fpp || fpp->IsZombie() || !tpp) {
    std::cerr << "ERROR: cannot open pp MC tree for custom pT range" << std::endl;
    if (fpp) fpp->Close();
    return nullptr;
  }

  Int_t nJetsReco = 0;
  Float_t jet_reco_pt[kPPMCMaxJets] = {0.};
  Float_t jet_reco_e[kPPMCMaxJets] = {0.};
  Float_t jet_reco_eta[kPPMCMaxJets] = {0.};
  Float_t jet_reco_emfrac[kPPMCMaxJets] = {0.};
  Double_t weight = 1.0;
  Float_t vz = 0;

  tpp->SetBranchStatus("*", 0);
  tpp->SetBranchStatus("vz", 1);
  tpp->SetBranchStatus("nJetsReco", 1);
  tpp->SetBranchStatus("jet_reco_pt", 1);
  tpp->SetBranchStatus("jet_reco_e", 1);
  tpp->SetBranchStatus("jet_reco_eta", 1);
  tpp->SetBranchStatus("jet_reco_emfrac", 1);
  if (tpp->GetBranch("weight")) tpp->SetBranchStatus("weight", 1);

  tpp->SetBranchAddress("vz", &vz);
  tpp->SetBranchAddress("nJetsReco", &nJetsReco);
  tpp->SetBranchAddress("jet_reco_pt", jet_reco_pt);
  tpp->SetBranchAddress("jet_reco_e", jet_reco_e);
  tpp->SetBranchAddress("jet_reco_eta", jet_reco_eta);
  tpp->SetBranchAddress("jet_reco_emfrac", jet_reco_emfrac);
  if (tpp->GetBranch("weight")) tpp->SetBranchAddress("weight", &weight);

  TH1D *hpp = new TH1D(Form("h_emcalfrac_ppmc_%.0fto%.0f", pt_lo, pt_hi),
                       ";EMCal energy fraction;Weighted counts", 100, 0.0, 1.0);
  hpp->SetDirectory(nullptr);
  hpp->Sumw2();

  const Long64_t nentries = tpp->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    tpp->GetEntry(i);
    if (i % 100000 == 0) {
      std::cout << "pp MC entry " << i << " / " << nentries
                << " (" << static_cast<float>(i) / nentries * 100 << "%)" << std::endl;
    }
    if (std::abs(vz) > 60) continue;
    const float vz_for_bad_eta = (vz < -990) ? 0 : vz;

    const int nj = std::min<int>(nJetsReco, kPPMCMaxJets);
    for (int j = 0; j < nj; ++j) {
      if (jet_reco_e[j] < 0) continue;
      if (jet_reco_pt[j] < pt_lo || jet_reco_pt[j] >= pt_hi) continue;
      if (check_bad_jet_eta(jet_reco_eta[j], vz_for_bad_eta, 0.4)) continue;
      if (std::abs(jet_reco_eta[j]) >= jet_eta_cut) continue;
      hpp->Fill(jet_reco_emfrac[j], weight);
    }
  }

  fpp->Close();
  return hpp;
}

double get_vz_weight(TH1D *h_vz_ratio, double vz_value)
{
  if (!h_vz_ratio) return 1.0;
  const double w_vz = h_vz_ratio->GetBinContent(h_vz_ratio->FindBin(vz_value));
  return (w_vz > 0.0) ? w_vz : 1.0;
}

TH1D *build_oo_data_hist_range(int cent, bool usedijet, double pt_lo, double pt_hi, int r_idx)
{
  TFile *fdata = TFile::Open("../Skimmer/outree_skimjet_data_trigger_jet12_merged.root", "READ");
  TTree *tdata = fdata ? static_cast<TTree *>(fdata->Get("tree")) : nullptr;
  if (!fdata || fdata->IsZombie() || !tdata) {
    std::cerr << "ERROR: cannot open O+O data skim for custom pT range" << std::endl;
    if (fdata) fdata->Close();
    return nullptr;
  }

  jettreesetup(tdata, false);
  const char* rSuffix = kJetRSuffix[r_idx];
  TH1D *h = new TH1D(Form("h_emcalfrac_oodata_cent%d_%.0fto%.0f_%s", cent, pt_lo, pt_hi, rSuffix),
                     ";EMCal energy fraction;Counts", 100, 0.0, 1.0);
  h->SetDirectory(nullptr);
  h->Sumw2();

  const Long64_t nentries = tdata->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    tdata->GetEntry(i);
    if (i % 100000 == 0) {
      std::cout << "O+O data entry " << i << " / " << nentries
                << " (" << Form("%.1f", 100.0 * i / nentries) << "%)" << std::endl;
    }
    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    if (usedijet && !isdijet[r_idx]) continue;

    const int centbin = FindCentBin(mbd_charge_sum);
    if (cent >= 0 && centbin != cent) continue;

    for (int j = 0; j < nJetsSub[r_idx]; ++j) {
      const double jet_sub_calib_pt_corr = ApplyOOInSituJESCorrection(jet_sub_calib_pt[r_idx][j]);
      if (jet_sub_calib_pt_corr < pt_lo || jet_sub_calib_pt_corr >= pt_hi) continue;
      if (std::abs(jet_sub_eta[r_idx][j]) >= jet_eta_cut_r[r_idx]) continue;
      if (jet_sub_mbd_time[r_idx][j] <= jet_time_cut_low || jet_sub_mbd_time[r_idx][j] >= jet_time_cut_high) continue;
      h->Fill(jet_sub_emcalfrac[r_idx][j]);
    }
  }

  fdata->Close();
  return h;
}

TH1D *build_oo_mc_hist_range(int cent, bool usedijet, double pt_lo, double pt_hi, int r_idx,
                             bool applyETWeight = true, bool applyVZWeight = true)
{
  const char* rSuffix = kJetRSuffix[r_idx];

  TH1D *h_vz_ratio = nullptr;
  if (applyVZWeight) {
    TFile *fweightvz = TFile::Open("../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root", "READ");
    if (fweightvz && !fweightvz->IsZombie()) {
      TH1D *h_tmp = static_cast<TH1D *>(fweightvz->Get("h_vz_ratio"));
      if (h_tmp) {
        h_vz_ratio = static_cast<TH1D *>(h_tmp->Clone(Form("h_vz_ratio_%.0fto%.0f_cent%d_%s", pt_lo, pt_hi, cent, rSuffix)));
        h_vz_ratio->SetDirectory(nullptr);
      }
      fweightvz->Close();
    }
  }

  TH1D *h_mbd_ratio = nullptr;
  {
    TFile *fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    if (fmbd && !fmbd->IsZombie()) {
      TH1D *h_tmp = static_cast<TH1D *>(fmbd->Get("h_ratio_mbd_charge_sum"));
      if (h_tmp) {
        h_mbd_ratio = static_cast<TH1D *>(h_tmp->Clone(Form("h_mbd_ratio_%.0fto%.0f_cent%d_%s", pt_lo, pt_hi, cent, rSuffix)));
        h_mbd_ratio->SetDirectory(nullptr);
      }
      fmbd->Close();
    }
  }

  TFile *fmc = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
  TTree *tmc = fmc ? static_cast<TTree *>(fmc->Get("tree")) : nullptr;
  if (!fmc || fmc->IsZombie() || !tmc) {
    std::cerr << "ERROR: cannot open O+O MC skim for custom pT range" << std::endl;
    if (fmc) fmc->Close();
    delete h_vz_ratio;
    return nullptr;
  }

  jettreesetup(tmc, true);
  TH1D *h = new TH1D(Form("h_emcalfrac_oomc_cent%d_%.0fto%.0f_%s", cent, pt_lo, pt_hi, rSuffix),
                     ";EMCal energy fraction;Weighted counts", 100, 0.0, 1.0);
  h->SetDirectory(nullptr);
  h->Sumw2();

  const Long64_t nentries = tmc->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    tmc->GetEntry(i);
    if (i % 100000 == 0) {
      std::cout << "O+O MC entry " << i << " / " << nentries
                << " (" << Form("%.1f", 100.0 * i / nentries) << "%)" << std::endl;
    }
    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    if (usedijet && !isdijet[r_idx]) continue;

    const int centbin = FindCentBinMC(mbd_charge_sum);
    if (cent >= 0 && centbin != cent) continue;

    double wtot = weight;
    if (applyVZWeight) wtot *= get_vz_weight(h_vz_ratio, vz);
    if (h_mbd_ratio) wtot *= get_vz_weight(h_mbd_ratio, mbd_charge_sum * GetMbdChargeSumScaleMC());
    if (wtot == 0.0) continue;

    for (int j = 0; j < nJetsReco[r_idx]; ++j) {
      if (jet_reco_e[r_idx][j] < 0.0) continue;
      if (jet_reco_pt_calib[r_idx][j] < pt_lo || jet_reco_pt_calib[r_idx][j] >= pt_hi) continue;
      if (std::abs(jet_reco_eta[r_idx][j]) >= jet_eta_cut_r[r_idx]) continue;
      h->Fill(jetfrac_emcal[r_idx][j], wtot);
    }
  }

  fmc->Close();
  delete h_vz_ratio;
  delete h_mbd_ratio;
  return h;
}

void style_ppmc_hist(TH1D *h)
{
  h->SetMarkerStyle(kOpenSquare);
  h->SetMarkerColor(kRed + 1);
  h->SetLineColor(kRed + 1);
  h->SetMarkerSize(1.05);
  h->SetLineWidth(3);
  h->SetFillStyle(0);
}

void style_ppdata_hist(TH1D *h)
{
  h->SetMarkerStyle(kOpenSquare);
  h->SetMarkerColor(kAzure + 2);
  h->SetLineColor(kAzure + 2);
  h->SetMarkerSize(1.05);
  h->SetLineWidth(3);
  h->SetFillStyle(0);
}

void draw_emfrac_overlay_only_panel(TH1D *hdata_raw, TH1D *hoo_mc_raw, TH1D *hpp_mc_raw, TH1D *hpp_data_raw,
                                    const char *cent_label, const char *pdf_path, bool usedijet,
                                    int rebin, double pt_lo, double pt_hi, const char* r_label)
{
  static int s_overlay_only_id = 0;
  const int pid = ++s_overlay_only_id;

  TH1D *hd = static_cast<TH1D *>(hdata_raw->Clone(Form("hd_overlay_only_%d", pid)));
  TH1D *hoo = static_cast<TH1D *>(hoo_mc_raw->Clone(Form("hoo_overlay_only_%d", pid)));
  TH1D *hpp = static_cast<TH1D *>(hpp_mc_raw->Clone(Form("hpp_mc_overlay_only_%d", pid)));
  TH1D *hpp_data = static_cast<TH1D *>(hpp_data_raw->Clone(Form("hpp_data_overlay_only_%d", pid)));
  hd->SetDirectory(nullptr);
  hoo->SetDirectory(nullptr);
  hpp->SetDirectory(nullptr);
  hpp_data->SetDirectory(nullptr);

  if (rebin > 1) {
    hd->Rebin(rebin);
    hoo->Rebin(rebin);
    hpp->Rebin(rebin);
    hpp_data->Rebin(rebin);
  }
  normalize(hd);
  normalize(hoo);
  normalize(hpp);
  normalize(hpp_data);

  hd->SetMarkerStyle(kFullCircle);
  hd->SetMarkerColor(kBlack);
  hd->SetLineColor(kBlack);
  hd->SetMarkerSize(1.05);
  hd->SetLineWidth(2);

  hoo->SetFillColorAlpha(kOrange - 3, 0.78);
  hoo->SetFillStyle(1001);
  hoo->SetLineColor(kOrange + 7);
  hoo->SetLineWidth(3);
  hoo->SetMarkerSize(0);

  style_ppmc_hist(hpp);
  style_ppdata_hist(hpp_data);

  TCanvas *c = new TCanvas(Form("c_overlay_only_%d", pid), "", 760, 620);
  c->SetTicks(1, 1);
  c->SetLeftMargin(0.14);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.07);
  c->SetBottomMargin(0.11);

  const double ymax = std::max({hd->GetMaximum(), hoo->GetMaximum(), hpp->GetMaximum()});
  TH1D *frame = new TH1D(Form("frame_emfrac_overlay_only_%d", pid), "", 100, 0.0, 1.0);
  frame->SetDirectory(nullptr);
  frame->SetStats(0);
  frame->GetYaxis()->SetRangeUser(0.0, 1.65 * ymax);
  frame->GetYaxis()->SetTitle("Normalized counts");
  frame->GetXaxis()->SetTitle("EMCal energy fraction");
  frame->GetXaxis()->CenterTitle();
  frame->GetYaxis()->CenterTitle();
  frame->GetYaxis()->SetTitleSize(0.052);
  frame->GetYaxis()->SetLabelSize(0.045);
  frame->GetYaxis()->SetTitleOffset(1.25);
  frame->GetXaxis()->SetTitleSize(0.048);
  frame->GetXaxis()->SetLabelSize(0.040);
  frame->Draw();

  hoo->Draw("L3 same");
  hpp->Draw("HIST same");
  hpp_data->Draw("HIST same");
  hd->Draw("PE same");

  TLegend *leg = new TLegend(0.57, 0.63, 0.92, 0.88);
  SetLegendStyle(leg);
  leg->SetTextSize(0.033);
  leg->AddEntry(hd, "O+O Data", "pe");
  leg->AddEntry(hoo, "O+O MC", "lf");
  leg->AddEntry(hpp_data, "pp Data", "l");
  leg->AddEntry(hpp, "pp MC", "l");
  leg->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal", 0.18, 0.87, 1, 20);
  drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.18, 0.80, 1, 18);
  drawText(Form("Centrality: %s", cent_label), 0.18, 0.73, 1, 18);
  drawText(Form("p_{T}^{jet} > %.0f GeV/c", pt_lo), 0.18, 0.66, 1, 17);
  drawText("|v_{z}| < 60 cm", 0.18, 0.59, 1, 17);
  drawText("|#eta^{jet}| < 0.7", 0.18, 0.52, 1, 17);
  (usedijet) ? drawText("Dijet selection", 0.18, 0.45, 1, 17)
             : drawText("No dijet selection", 0.18, 0.45, 1, 17);
  drawText(Form("%.0f < #kern[-0.35]{#Delta t} < %.0f ns", jet_time_cut_low, jet_time_cut_high),
           0.18, 0.38, 1, 17);
  drawText(Form("R=%s", r_label), 0.18, 0.31, 1, 17);

  c->SaveAs(pdf_path);

  delete leg;
  delete frame;
  delete c;
  delete hd;
  delete hoo;
  delete hpp;
  delete hpp_data;
}

void draw_emfrac_cent_panel(TH1D *hdata_raw, TH1D *hmc_raw, const char *cent_label,
                            const char *pdf_path, bool usedijet, int rebin, double pt_lo,
                            double pt_hi, const char* r_label)
{
  if (!hdata_raw || !hmc_raw) {
    std::cerr << "WARNING: draw_emfrac_cent_panel missing histogram for " << cent_label << std::endl;
    return;
  }

  static int s_panel_id = 0;
  const int pid = ++s_panel_id;

  TH1D *hd = static_cast<TH1D *>(hdata_raw->Clone(Form("hd_cent_panel_%d", pid)));
  hd->SetDirectory(nullptr);
  if (rebin > 1) hd->Rebin(rebin);
  normalize(hd);
  hd->SetMarkerStyle(kFullCircle);
  hd->SetMarkerColor(kBlack);
  hd->SetLineColor(kBlack);
  hd->SetMarkerSize(1.05);
  hd->SetLineWidth(2);

  TH1D *hm = static_cast<TH1D *>(hmc_raw->Clone(Form("hm_cent_panel_%d", pid)));
  hm->SetDirectory(nullptr);
  if (rebin > 1) hm->Rebin(rebin);
  normalize(hm);
  hm->SetFillColorAlpha(kOrange - 3, 0.78);
  hm->SetFillStyle(1001);
  hm->SetLineColor(kOrange + 7);
  hm->SetLineWidth(3);
  hm->SetMarkerSize(0);

  TCanvas *c = new TCanvas(Form("c_cent_panel_%d", pid), "", 760, 760);
  TPad *top = new TPad(Form("top_cp_%d", pid), "", 0.0, 0.35, 1.0, 1.0);
  TPad *bot = new TPad(Form("bot_cp_%d", pid), "", 0.0, 0.00, 1.0, 0.35);
  top->SetLeftMargin(0.14);
  top->SetRightMargin(0.05);
  top->SetTopMargin(0.07);
  top->SetBottomMargin(0.0);
  top->SetTicks(1, 1);
  bot->SetLeftMargin(0.14);
  bot->SetRightMargin(0.05);
  bot->SetTopMargin(0.0);
  bot->SetBottomMargin(0.28);
  bot->SetTicks(1, 1);
  bot->SetGridy();
  top->Draw();
  bot->Draw();

  top->cd();
  const double ymax = std::max(hm->GetMaximum(), hd->GetMaximum());
  TH1D *frame = new TH1D(Form("frame_emfrac_cent_panel_%d", pid), "", 100, 0.0, 1.0);
  frame->SetDirectory(nullptr);
  frame->GetYaxis()->SetRangeUser(0.0, 1.65 * ymax);
  frame->GetYaxis()->SetTitle("Normalized counts");
  frame->GetYaxis()->CenterTitle();
  frame->GetYaxis()->SetTitleSize(0.052);
  frame->GetYaxis()->SetLabelSize(0.045);
  frame->GetYaxis()->SetTitleOffset(1.25);
  frame->GetXaxis()->SetLabelSize(0.0);
  frame->Draw();

  hm->Draw("L3 same");
  hd->Draw("PE same");

  TLine *cutline_lo = new TLine(kJetEmcalMinFractionCut, 0.0, kJetEmcalMinFractionCut, ymax * 0.9);
  cutline_lo->SetLineColor(kGray + 2);
  cutline_lo->SetLineStyle(2);
  cutline_lo->Draw("same");
  TLine *cutline_hi = new TLine(kJetEmcalMaxFractionCut, 0.0, kJetEmcalMaxFractionCut, ymax * 0.9);
  cutline_hi->SetLineColor(kGray + 2);
  cutline_hi->SetLineStyle(2);
  cutline_hi->Draw("same");

  TLegend *leg = new TLegend(0.58, 0.74, 0.92, 0.88);
  SetLegendStyle(leg);
  leg->SetTextSize(0.033);
  leg->AddEntry(hd, "Data", "pe");
  leg->AddEntry(hm, "MC", "lf");
  leg->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal", 0.18, 0.87, 1, 20);
  drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.18, 0.80, 1, 18);
  drawText(Form("Centrality: %s", cent_label), 0.18, 0.73, 1, 18);
  drawText(Form("%.0f < p_{T}^{jet} < %.0f GeV/c", pt_lo, pt_hi), 0.18, 0.66, 1, 17);
  drawText("|v_{z}| < 60 cm", 0.18, 0.59, 1, 17);
  drawText("|#eta^{jet}| < 0.7", 0.18, 0.52, 1, 17);
  (usedijet) ? drawText("Dijet selection", 0.18, 0.45, 1, 17)
             : drawText("No dijet selection", 0.18, 0.45, 1, 17);
  drawText(Form("%.0f < #kern[-0.35]{#Delta t} < %.0f ns", jet_time_cut_low, jet_time_cut_high), 0.18,
           0.38, 1, 17);
  drawText(Form("R=%s", r_label), 0.18, 0.31, 1, 17);

  bot->cd();
  TH1D *hr = make_ratio(hd, hm, Form("hr_cent_panel_%d", pid));
  hr->GetXaxis()->SetRangeUser(0.0, 1.0);
  hr->GetYaxis()->SetRangeUser(0.0, kRatioYMax);
  hr->GetXaxis()->SetTitle("EMCal energy fraction");
  hr->GetYaxis()->SetTitle("Data / MC");
  hr->GetXaxis()->CenterTitle();
  hr->GetYaxis()->CenterTitle();
  hr->GetXaxis()->SetTitleSize(0.110);
  hr->GetXaxis()->SetLabelSize(0.090);
  hr->GetYaxis()->SetTitleSize(0.095);
  hr->GetYaxis()->SetLabelSize(0.080);
  hr->GetYaxis()->SetTitleOffset(0.72);
  hr->GetYaxis()->SetNdivisions(505);
  hr->Draw("EP");

  TLine *unity = new TLine(0.0, 1.0, 1.0, 1.0);
  unity->SetLineColor(kGray + 1);
  unity->SetLineStyle(2);
  unity->Draw("same");
  TLine *cutline_ratio_lo = new TLine(kJetEmcalMinFractionCut, 0.0, kJetEmcalMinFractionCut, kRatioYMax);
  cutline_ratio_lo->SetLineColor(kGray + 2);
  cutline_ratio_lo->SetLineStyle(2);
  cutline_ratio_lo->Draw("same");
  TLine *cutline_ratio_hi = new TLine(kJetEmcalMaxFractionCut, 0.0, kJetEmcalMaxFractionCut, kRatioYMax);
  cutline_ratio_hi->SetLineColor(kGray + 2);
  cutline_ratio_hi->SetLineStyle(2);
  cutline_ratio_hi->Draw("same");

  drawText(Form("%.2f < f_{EMCal} < %.2f:", kJetEmcalMinFractionCut, kJetEmcalMaxFractionCut), 0.24, 0.88, 1, 15);
  drawText(Form("MC = %.3f", pass_fraction(hmc_raw)), 0.45, 0.88, 1, 15);
  drawText(Form("Data = %.3f", pass_fraction(hdata_raw)), 0.45, 0.78, 1, 15);

  c->SaveAs(pdf_path);
}
} // namespace

void draw_emfrac_comparison(bool usedijet = false)
{
  gStyle->SetOptStat(0);
  gSystem->mkdir("plots_emfrac", true);

  TFile *fdata = TFile::Open(Form("../HistMaker/histjet_isMC0_isMB0_dijet%d.root", usedijet), "READ");
  TFile *fmc = TFile::Open(Form("emfrac_mc_dijet%d.root", usedijet), "READ");
  if (!fdata || !fmc || fdata->IsZombie() || fmc->IsZombie()) {
    std::cerr << "ERROR: cannot open data or MC file (dijet " << usedijet << ")" << std::endl;
    if (fdata) fdata->Close();
    if (fmc) fmc->Close();
    return;
  }

  const char *labels[nCentBins + 1] = {"0-100%", "0-20%", "20-40%", "40-60%", "60-80%"};
  const int marker[nCentBins + 1] = {kOpenCircle, kFullCircle, kFullSquare, kFullDiamond, kFullCross};
  const double msize[nCentBins + 1] = {1.05, 1.05, 1.05, 1.30, 1.25};
  const int dcolor[nCentBins + 1] = {kBlack, kRed, kBlue, kGreen + 2, kMagenta + 1};

  for (int ir = 0; ir < kNR; ++ir) {
    const char* rs = kJetRSuffix[ir];
    const float r_val = kJetR[ir];
    const std::string rl_str = Form("%.1f", r_val);
    const char* rl = rl_str.c_str();

    for (int ipt_spec = -1; ipt_spec < kNEmfracPtBins; ++ipt_spec) {
      const int rebin = rebin_emfrac_uniform(usedijet, ipt_spec);
      const double pt_lo = (ipt_spec < 0) ? kEmfracPtEdges[0] : kEmfracPtEdges[ipt_spec];
      const double pt_hi =
          (ipt_spec < 0) ? kEmfracPtEdges[kNEmfracPtBins] : kEmfracPtEdges[ipt_spec + 1];
      const TString ptsuf = (ipt_spec < 0) ? TString("_ptall") : TString(Form("_ptbin%d", ipt_spec));
      const int tag = ir * 10000 + usedijet * 100 + (ipt_spec + 1);

      TH1D *hdata_raw[nCentBins + 1];
      for (int i = 0; i < nCentBins + 1; ++i) {
        const int cent = (i == 0) ? -1 : (i - 1);
        hdata_raw[i] = build_data_hist(fdata, cent, ipt_spec, rs);
      }

      TH1D *hmc_raw = nullptr;
      if (ipt_spec < 0) {
        hmc_raw = static_cast<TH1D *>(fmc->Get(Form("h_emcalfrac_mc_all_%s", rs)));
      } else {
        hmc_raw = static_cast<TH1D *>(fmc->Get(Form("h_emcalfrac_mc_ptbin%d_%s", ipt_spec, rs)));
      }

      bool data_ok = true;
      for (int i = 0; i < nCentBins + 1; ++i) {
        if (!hdata_raw[i]) data_ok = false;
      }
      if (!data_ok || !hmc_raw) {
        if (!data_ok) {
          std::cerr << "ERROR: missing data histogram(s) for pt slice " << ipt_spec
                    << " R " << rs << std::endl;
        }
        if (!hmc_raw) {
          std::cerr << "ERROR: missing MC histogram for pt slice " << ipt_spec
                    << " R " << rs
                    << " (rerun make_emfrac_hists for emfrac_mc_dijet" << usedijet << ".root)" << std::endl;
        }
        for (int i = 0; i < nCentBins + 1; ++i) {
          if (hdata_raw[i]) delete hdata_raw[i];
        }
        continue;
      }

      TH1D *hdata[nCentBins + 1];
      for (int i = 0; i < nCentBins + 1; ++i) {
        hdata[i] = static_cast<TH1D *>(hdata_raw[i]->Clone(Form("hdata_draw_%d_%d", tag, i)));
        hdata[i]->SetDirectory(nullptr);
        if (rebin > 1) hdata[i]->Rebin(rebin);
        normalize(hdata[i]);
        hdata[i]->SetMarkerStyle(marker[i]);
        hdata[i]->SetMarkerColor(dcolor[i]);
        hdata[i]->SetLineColor(dcolor[i]);
        hdata[i]->SetMarkerSize(msize[i]);
        hdata[i]->SetLineWidth(i == 0 ? 3 : 2);
      }

      TH1D *hmc = static_cast<TH1D *>(hmc_raw->Clone(Form("hmc_draw_%d", tag)));
      hmc->SetDirectory(nullptr);
      if (rebin > 1) hmc->Rebin(rebin);
      normalize(hmc);
      hmc->SetFillColorAlpha(kOrange - 3, 0.78);
      hmc->SetFillStyle(1001);
      hmc->SetLineColor(kOrange + 7);
      hmc->SetLineWidth(3);
      hmc->SetMarkerSize(0);

      TCanvas *c = new TCanvas(Form("c_ov_%d", tag), "", 760, 760);
      TPad *top = new TPad(Form("top_ov_%d", tag), "", 0.0, 0.35, 1.0, 1.0);
      TPad *bot = new TPad(Form("bot_ov_%d", tag), "", 0.0, 0.00, 1.0, 0.35);
      top->SetLeftMargin(0.14);
      top->SetRightMargin(0.05);
      top->SetTopMargin(0.07);
      top->SetBottomMargin(0.0);
      top->SetTicks(1, 1);
      bot->SetLeftMargin(0.14);
      bot->SetRightMargin(0.05);
      bot->SetTopMargin(0.0);
      bot->SetBottomMargin(0.28);
      bot->SetTicks(1, 1);
      bot->SetGridy();
      top->Draw();
      bot->Draw();

      top->cd();
      double ymax = hmc->GetMaximum();
      for (int i = 0; i < nCentBins + 1; ++i) {
        ymax = std::max(ymax, hdata[i]->GetMaximum());
      }
      TH1D *frame = new TH1D(Form("frame_emfrac_overlay_%d", tag), "", 100, 0.0, 1.0);
      frame->SetDirectory(nullptr);
      frame->GetYaxis()->SetRangeUser(0.0, 1.65 * ymax);
      frame->GetYaxis()->SetTitle("Normalized counts");
      frame->GetYaxis()->CenterTitle();
      frame->GetYaxis()->SetTitleSize(0.052);
      frame->GetYaxis()->SetLabelSize(0.045);
      frame->GetYaxis()->SetTitleOffset(1.25);
      frame->GetXaxis()->SetLabelSize(0.0);
      frame->Draw();

      hmc->Draw("L3 same");
      for (int i = 0; i < nCentBins + 1; ++i) {
        hdata[i]->Draw("PE same");
      }

      TLine *cutline_lo = new TLine(kJetEmcalMinFractionCut, 0.0, kJetEmcalMinFractionCut, ymax * 0.9);
      cutline_lo->SetLineColor(kGray + 2);
      cutline_lo->SetLineStyle(2);
      cutline_lo->Draw("same");
      TLine *cutline_hi = new TLine(kJetEmcalMaxFractionCut, 0.0, kJetEmcalMaxFractionCut, ymax * 0.9);
      cutline_hi->SetLineColor(kGray + 2);
      cutline_hi->SetLineStyle(2);
      cutline_hi->Draw("same");

      TLegend *leg = new TLegend(0.75, 0.77, 0.96, 0.89);
      SetLegendStyle(leg);
      leg->SetHeader("MC");
      leg->SetTextSize(0.033);
      leg->AddEntry(hmc, "0-100%", "lf");
      leg->Draw("same");

      TLegend *legd = new TLegend(0.50, 0.51, 0.94, 0.89);
      SetLegendStyle(legd);
      legd->SetHeader("Data");
      legd->SetTextSize(0.033);
      for (int i = 0; i < nCentBins + 1; ++i) {
        legd->AddEntry(hdata[i], labels[i], "pe");
      }
      legd->Draw("same");

      drawText("#bf{#it{sPHENIX}} Internal", 0.18, 0.87, 1, 20);
      drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.18, 0.80, 1, 18);
      drawText(Form("%.0f < p_{T}^{jet} < %.0f GeV/c", pt_lo, pt_hi), 0.18, 0.75, 1, 17);
      drawText("|v_{z}| < 60 cm", 0.18, 0.68, 1, 17);
      drawText("|#eta^{jet}| < 0.7", 0.18, 0.61, 1, 17);
      (usedijet) ? drawText("Dijet selection", 0.18, 0.54, 1, 17)
                 : drawText("No dijet selection", 0.18, 0.54, 1, 17);
      drawText(Form("%.0f < #kern[-0.35]{#Delta t} < %.0f ns", jet_time_cut_low, jet_time_cut_high), 0.18,
               0.47, 1, 17);
      drawText(Form("R=%s", rl), 0.18, 0.40, 1, 17);

      bot->cd();
      TH1D *hratio[nCentBins + 1];
      for (int i = 0; i < nCentBins + 1; ++i) {
        hratio[i] = make_ratio(hdata[i], hmc, Form("hratio_%d_%d", tag, i));
        hratio[i]->SetMarkerStyle(marker[i]);
        hratio[i]->SetMarkerColor(dcolor[i]);
        hratio[i]->SetLineColor(dcolor[i]);
        hratio[i]->SetMarkerSize(msize[i]);
        hratio[i]->SetLineWidth(i == 0 ? 3 : 2);
      }

      hratio[0]->GetXaxis()->SetRangeUser(0.0, 1.0);
      hratio[0]->GetYaxis()->SetRangeUser(0.0, kRatioYMax);
      hratio[0]->GetXaxis()->SetTitle("EMCal energy fraction");
      hratio[0]->GetYaxis()->SetTitle("Data / MC");
      hratio[0]->GetXaxis()->CenterTitle();
      hratio[0]->GetYaxis()->CenterTitle();
      hratio[0]->GetXaxis()->SetTitleSize(0.110);
      hratio[0]->GetXaxis()->SetLabelSize(0.090);
      hratio[0]->GetYaxis()->SetTitleSize(0.095);
      hratio[0]->GetYaxis()->SetLabelSize(0.080);
      hratio[0]->GetYaxis()->SetTitleOffset(0.72);
      hratio[0]->GetYaxis()->SetNdivisions(505);
      hratio[0]->Draw("EP");
      for (int i = 1; i < nCentBins + 1; ++i) {
        hratio[i]->Draw("EP same");
      }

      TLine *unity = new TLine(0.0, 1.0, 1.0, 1.0);
      unity->SetLineColor(kGray + 1);
      unity->SetLineStyle(2);
      unity->Draw("same");
      TLine *cutline_ratio_lo = new TLine(kJetEmcalMinFractionCut, 0.0, kJetEmcalMinFractionCut, kRatioYMax);
      cutline_ratio_lo->SetLineColor(kGray + 2);
      cutline_ratio_lo->SetLineStyle(2);
      cutline_ratio_lo->Draw("same");
      TLine *cutline_ratio_hi = new TLine(kJetEmcalMaxFractionCut, 0.0, kJetEmcalMaxFractionCut, kRatioYMax);
      cutline_ratio_hi->SetLineColor(kGray + 2);
      cutline_ratio_hi->SetLineStyle(2);
      cutline_ratio_hi->Draw("same");

      const double tdiff = 0.09;
      const double resy = 0.88;
      drawText(Form("%.2f < f_{EMCal} < %.2f:", kJetEmcalMinFractionCut, kJetEmcalMaxFractionCut), 0.22, 0.88, 1, 15);
      drawText(Form("MC = %.3f", pass_fraction(hmc_raw)), 0.45, resy, 1, 15);
      drawText(Form("0-100%% = %.3f", pass_fraction(hdata_raw[0])), 0.45, resy - tdiff, 1, 15);
      drawText(Form("0-20%% = %.3f", pass_fraction(hdata_raw[1])), 0.45, resy - tdiff * 2, 1, 15);
      drawText(Form("20-40%% = %.3f", pass_fraction(hdata_raw[2])), 0.61, resy, 1, 15);
      drawText(Form("40-60%% = %.3f", pass_fraction(hdata_raw[3])), 0.61, resy - tdiff, 1, 15);
      drawText(Form("60-80%% = %.3f", pass_fraction(hdata_raw[4])), 0.61, resy - tdiff * 2, 1, 15);

      c->SaveAs(Form("plots_emfrac/c_emfrac_dijet%d_overlay%s_%s.pdf", usedijet, ptsuf.Data(), rs));

      draw_emfrac_cent_panel(hdata_raw[0], hmc_raw, "0-100%",
                             Form("plots_emfrac/c_emfrac_dijet%d_centall%s_%s.pdf", usedijet, ptsuf.Data(), rs),
                             usedijet, rebin, pt_lo, pt_hi, rl);

      for (int ic = 0; ic < nCentBins; ++ic) {
        TH1D *hmc_cent_raw = nullptr;
        if (ipt_spec < 0) {
          hmc_cent_raw = static_cast<TH1D *>(fmc->Get(Form("h_emcalfrac_mc_cent%d_%s", ic, rs)));
        } else {
          hmc_cent_raw =
              static_cast<TH1D *>(fmc->Get(Form("h_emcalfrac_mc_cent%d_ptbin%d_%s", ic, ipt_spec, rs)));
        }
        draw_emfrac_cent_panel(hdata_raw[ic + 1], hmc_cent_raw, cent_str[ic].c_str(),
                               Form("plots_emfrac/c_emfrac_dijet%d_cent%d%s_%s.pdf", usedijet, ic, ptsuf.Data(), rs),
                               usedijet, rebin, pt_lo, pt_hi, rl);
      }

      delete c;
      for (int i = 0; i < nCentBins + 1; ++i) {
        delete hratio[i];
        delete hdata[i];
        delete hdata_raw[i];
      }
      delete hmc;
      delete frame;
    }
  }

  fdata->Close();
  fmc->Close();
}

void draw_emfrac_comparison_ppmc_overlay(bool usedijet = false, double pt_lo = 19.0,
                                        double pt_hi = 70.0, const char *ptsuf = "ptall")
{
  gStyle->SetOptStat(0);
  gSystem->mkdir("plots_emfrac", true);

  const bool custom_range = !use_full_pt_range(pt_lo, pt_hi);
  TFile *fdata = nullptr;
  TFile *fmc = nullptr;
  if (!custom_range) {
    fdata = TFile::Open(Form("../HistMaker/histjet_isMC0_isMB0_dijet%d.root", usedijet), "READ");
    fmc = TFile::Open(Form("emfrac_mc_dijet%d.root", usedijet), "READ");
    if (!fdata || !fmc || fdata->IsZombie() || fmc->IsZombie()) {
      std::cerr << "ERROR: cannot open data or O+O MC file (dijet " << usedijet << ")" << std::endl;
      if (fdata) fdata->Close();
      if (fmc) fmc->Close();
      return;
    }
  }

  // pp reference (R=0.4 fixed skim)
  TH1D *hppmc_raw = build_ppmc_hist_range(pt_lo, pt_hi);
  TH1D *hppdata_raw = build_ppdata_hist_range(pt_lo, pt_hi);
  if (!hppmc_raw || !hppdata_raw) {
    delete hppmc_raw;
    delete hppdata_raw;
    if (fdata) fdata->Close();
    if (fmc) fmc->Close();
    return;
  }

  const int ipt_spec = -1;
  const int rebin = rebin_emfrac_uniform(usedijet, ipt_spec);

  for (int ir = 0; ir < kNR; ++ir) {
    const char* rs = kJetRSuffix[ir];
    const float r_val = kJetR[ir];
    const std::string rl_str = Form("%.1f", r_val);
    const char* rl = rl_str.c_str();

    TH1D *hdata_centall = custom_range ? build_oo_data_hist_range(-1, usedijet, pt_lo, pt_hi, ir)
                                       : build_data_hist(fdata, -1, ipt_spec, rs);
    TH1D *hoo_mc_centall = custom_range ? build_oo_mc_hist_range(-1, usedijet, pt_lo, pt_hi, ir)
                                        : static_cast<TH1D *>(fmc->Get(Form("h_emcalfrac_mc_all_%s", rs)));
    draw_emfrac_overlay_only_panel(hdata_centall, hoo_mc_centall, hppmc_raw, hppdata_raw, "0-100%",
                                   Form("plots_emfrac/c_emfrac_dijet%d_ppmc_overlayonly_centall_%s_%s.pdf", usedijet, ptsuf, rs),
                                   usedijet, rebin, pt_lo, pt_hi, rl);

    for (int ic = 0; ic < nCentBins; ++ic) {
      TH1D *hdata_cent = custom_range ? build_oo_data_hist_range(ic, usedijet, pt_lo, pt_hi, ir)
                                      : build_data_hist(fdata, ic, ipt_spec, rs);
      TH1D *hoo_mc_cent = custom_range ? build_oo_mc_hist_range(ic, usedijet, pt_lo, pt_hi, ir)
                                       : static_cast<TH1D *>(fmc->Get(Form("h_emcalfrac_mc_cent%d_%s", ic, rs)));
      draw_emfrac_overlay_only_panel(hdata_cent, hoo_mc_cent, hppmc_raw, hppdata_raw, cent_str[ic].c_str(),
                                     Form("plots_emfrac/c_emfrac_dijet%d_ppmc_overlayonly_cent%d_%s_%s.pdf", usedijet, ic, ptsuf, rs),
                                     usedijet, rebin, pt_lo, pt_hi, rl);
      delete hdata_cent;
      if (custom_range) delete hoo_mc_cent;
    }

    delete hdata_centall;
    if (custom_range) delete hoo_mc_centall;
  }

  delete hppmc_raw;
  delete hppdata_raw;
  if (fdata) fdata->Close();
  if (fmc) fmc->Close();
}
