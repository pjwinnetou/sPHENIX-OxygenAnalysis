#include <algorithm>
#include <cstdio>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>

#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TRandom3.h"
#include "TTree.h"

#include "RooUnfoldResponse.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

static const float  kMatchDR_pp   = 0.3f;
static const int    kMCMaxJets_bl = 300;
static const float  kEtaCut_bl    = 0.7f;
static const float  kEMFracCut_bl = 0.9f;

struct MatchPairPP_bl {
  int ireco  = -1;
  int itruth = -1;
  float dr   = 999.f;
};

namespace {
  TRandom3 gJetSmear_bl(1234);

  double get_hist_weight_bl(TH1D* h, const double x)
  {
    if (!h) return 1.0;
    const int bin = h->FindBin(x);
    if (bin < 1 || bin > h->GetNbinsX()) return 1.0;
    const double y = h->GetBinContent(bin);
    return (y > 0.0) ? y : 1.0;
  }

  double get_fit_weight_bl(TF1* f, const double x)
  {
    if (!f) return 1.0;
    const double y = f->Eval(x);
    return (y > 0.0) ? y : 1.0;
  }

  float smear_pt_bl(const float pt_calib)
  {
    const double s = pt_calib * (1.0 + gJetSmear_bl.Gaus(0.0, kAdditionalJERSmear));
    return (s > 0.0) ? static_cast<float>(s) : 0.0f;
  }

  float get_dphi_bl(const float phi1, const float phi2)
  {
    float dphi = phi1 - phi2;
    while (dphi >  M_PI) dphi -= 2.0f * M_PI;
    while (dphi < -M_PI) dphi += 2.0f * M_PI;
    return dphi;
  }

  float get_deta_bl(const float eta1, const float eta2)
  {
    return eta1 - eta2;
  }

  float get_dR_ellipsoid_bl(const float eta1, const float phi1, const float eta2, const float phi2)
  {
    const float deta = get_deta_bl(eta1, eta2) / 3.0f;
    const float dphi = get_dphi_bl(phi1, phi2);
    return std::sqrt(deta * deta + dphi * dphi);
  }

  float get_match_metric_bl(const float eta1, const float phi1, const float eta2, const float phi2,
                            const float reco_vz)
  {
    if (reco_vz > -990.0f) {
      const float deta = get_deta_bl(eta1, eta2);
      const float dphi = get_dphi_bl(phi1, phi2);
      return std::sqrt(deta * deta + dphi * dphi);
    }
    return get_dR_ellipsoid_bl(eta1, phi1, eta2, phi2);
  }

}

void makeunfolding_baseline_pp(bool apply_reco_pt_reweight = true, int nworkers = 1,
                               bool apply_reco_emfrac_cut = false)
{
  // Load vz reweight from backup_59
  TFile* fb59vz_bl = TFile::Open("b59_input_zvertexreweight.root", "READ");
  if (!fb59vz_bl || fb59vz_bl->IsZombie()) {
    std::cerr << "Cannot open b59_input_zvertexreweight.root" << std::endl;
    return;
  }
  TH1D* h_vz_ratio_in = static_cast<TH1D*>(fb59vz_bl->Get("h_zvertex_reweight"));
  if (!h_vz_ratio_in) {
    std::cerr << "Missing h_zvertex_reweight in b59_input_zvertexreweight.root" << std::endl;
    fb59vz_bl->Close();
    return;
  }
  TH1D* h_vz_ratio = static_cast<TH1D*>(h_vz_ratio_in->Clone("h_vz_ratio_bl"));
  h_vz_ratio->SetDirectory(nullptr);
  fb59vz_bl->Close();

  // Load weights (pt ratio only)
  TFile* fweight = TFile::Open(UnfoldingWorkflowPP::weights_file(apply_reco_pt_reweight, apply_reco_emfrac_cut), "READ");
  if (!fweight || fweight->IsZombie()) {
    std::cerr << "Cannot open weights file" << std::endl;
    return;
  }
  TF1* f_pt_ratio = nullptr;
  if (apply_reco_pt_reweight) {
    TF1* f = static_cast<TF1*>(fweight->Get("f_pt_ratio_all_best"));
    if (!f) f = static_cast<TF1*>(fweight->Get("f_pt_ratio_all_pol1"));
    if (f) {
      f_pt_ratio = static_cast<TF1*>(f->Clone("f_pt_ratio_bl"));
    } else {
      std::cerr << "Missing pt ratio fit in weights file" << std::endl;
      fweight->Close();
      return;
    }
  }
  fweight->Close();

  // Load data histogram
  TFile* fdata = TFile::Open(UnfoldingWorkflowPP::inputdata_file(apply_reco_emfrac_cut), "READ");
  if (!fdata || fdata->IsZombie()) {
    std::cerr << "Cannot open inputdatarecohist_jet_pp.root" << std::endl;
    return;
  }
  TH1D* h_data_in = static_cast<TH1D*>(fdata->Get("h_sub_jet_pt_calib_all"));
  if (!h_data_in) {
    std::cerr << "Missing h_sub_jet_pt_calib_all" << std::endl;
    fdata->Close();
    return;
  }
  TH1D* h_data_reco = static_cast<TH1D*>(h_data_in->Clone("h_data_reco_all"));
  h_data_reco->SetDirectory(nullptr);
  fdata->Close();

  // Book histograms (full, half_response, half_test)
  auto make_reco_hist = [](const char* name, const char* title) -> TH1D* {
    TH1D* h = new TH1D(name, title, n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
    h->Sumw2();
    return h;
  };
  auto make_truth_hist = [](const char* name, const char* title) -> TH1D* {
    TH1D* h = new TH1D(name, title, n_ptbinjet_truth_pp, ptbinjet_truth_pp);
    h->Sumw2();
    return h;
  };
  auto make_resp_hist = [](const char* name) -> TH2D* {
    TH2D* h = new TH2D(name, ";p_{T}^{reco,calib} [GeV];p_{T}^{truth} [GeV]",
                        n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp,
                        n_ptbinjet_truth_pp, ptbinjet_truth_pp);
    h->Sumw2();
    return h;
  };

  // Full
  TH1D* h_reco_total_full       = make_reco_hist("h_reco_total_baseline",        ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_total_full      = make_truth_hist("h_truth_total_baseline",       ";p_{T}^{truth} [GeV];counts");
  TH1D* h_reco_matched_full     = make_reco_hist("h_reco_matched_baseline",       ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_matched_full    = make_truth_hist("h_truth_matched_baseline",     ";p_{T}^{truth} [GeV];counts");
  TH1D* h_purity_full           = make_reco_hist("h_purity_baseline",             ";p_{T}^{reco,calib} [GeV];Purity");
  TH1D* h_efficiency_full       = make_truth_hist("h_efficiency_baseline",        ";p_{T}^{truth} [GeV];Efficiency");
  TH2D* h_response_full         = make_resp_hist("h_response_baseline");
  TH1D* h_reco_sumw2_full       = make_reco_hist("h_reco_total_sumw2_baseline",   "");
  TH1D* h_truth_sumw2_full      = make_truth_hist("h_truth_total_sumw2_baseline", "");

  // Half response
  TH1D* h_reco_total_hresp      = make_reco_hist("h_reco_total_half_response_baseline",    ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_total_hresp     = make_truth_hist("h_truth_total_half_response_baseline",  ";p_{T}^{truth} [GeV];counts");
  TH1D* h_reco_matched_hresp    = make_reco_hist("h_reco_matched_half_response_baseline",  ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_matched_hresp   = make_truth_hist("h_truth_matched_half_response_baseline",";p_{T}^{truth} [GeV];counts");
  TH1D* h_purity_hresp          = make_reco_hist("h_purity_half_response_baseline",        ";p_{T}^{reco,calib} [GeV];Purity");
  TH1D* h_efficiency_hresp      = make_truth_hist("h_efficiency_half_response_baseline",   ";p_{T}^{truth} [GeV];Efficiency");
  TH2D* h_response_hresp        = make_resp_hist("h_response_half_response_baseline");
  TH1D* h_reco_sumw2_hresp      = make_reco_hist("h_reco_total_sumw2_half_response_baseline","");
  TH1D* h_truth_sumw2_hresp     = make_truth_hist("h_truth_total_sumw2_half_response_baseline","");

  // Half test
  TH1D* h_reco_total_htest      = make_reco_hist("h_reco_total_half_test_baseline",    ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_total_htest     = make_truth_hist("h_truth_total_half_test_baseline",  ";p_{T}^{truth} [GeV];counts");
  TH1D* h_reco_matched_htest    = make_reco_hist("h_reco_matched_half_test_baseline",  ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_matched_htest   = make_truth_hist("h_truth_matched_half_test_baseline",";p_{T}^{truth} [GeV];counts");
  TH1D* h_purity_htest          = make_reco_hist("h_purity_half_test_baseline",        ";p_{T}^{reco,calib} [GeV];Purity");
  TH1D* h_efficiency_htest      = make_truth_hist("h_efficiency_half_test_baseline",   ";p_{T}^{truth} [GeV];Efficiency");
  TH2D* h_response_htest        = make_resp_hist("h_response_half_test_baseline");
  TH1D* h_reco_sumw2_htest      = make_reco_hist("h_reco_total_sumw2_half_test_baseline","");
  TH1D* h_truth_sumw2_htest     = make_truth_hist("h_truth_total_sumw2_half_test_baseline","");

  const double reco_pt_lo  = ptbinjet_calib_jettrig_pp[0];
  const double reco_pt_hi  = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];
  const double truth_pt_lo = ptbinjet_truth_pp[0];
  const double truth_pt_hi = ptbinjet_truth_pp[n_ptbinjet_truth_pp];
  struct BaselineHistSet {
    TH1D* h_reco_total_full;
    TH1D* h_truth_total_full;
    TH1D* h_reco_matched_full;
    TH1D* h_truth_matched_full;
    TH1D* h_purity_full;
    TH1D* h_efficiency_full;
    TH2D* h_response_full;
    TH1D* h_reco_sumw2_full;
    TH1D* h_truth_sumw2_full;
    TH1D* h_reco_total_hresp;
    TH1D* h_truth_total_hresp;
    TH1D* h_reco_matched_hresp;
    TH1D* h_truth_matched_hresp;
    TH1D* h_purity_hresp;
    TH1D* h_efficiency_hresp;
    TH2D* h_response_hresp;
    TH1D* h_reco_sumw2_hresp;
    TH1D* h_truth_sumw2_hresp;
    TH1D* h_reco_total_htest;
    TH1D* h_truth_total_htest;
    TH1D* h_reco_matched_htest;
    TH1D* h_truth_matched_htest;
    TH1D* h_purity_htest;
    TH1D* h_efficiency_htest;
    TH2D* h_response_htest;
    TH1D* h_reco_sumw2_htest;
    TH1D* h_truth_sumw2_htest;
  };

  auto book_hist_set = [&]() -> BaselineHistSet {
    return {
      make_reco_hist("h_reco_total_baseline", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_total_baseline", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_reco_matched_baseline", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_matched_baseline", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_purity_baseline", ";p_{T}^{reco,calib} [GeV];Purity"),
      make_truth_hist("h_efficiency_baseline", ";p_{T}^{truth} [GeV];Efficiency"),
      make_resp_hist("h_response_baseline"),
      make_reco_hist("h_reco_total_sumw2_baseline", ""),
      make_truth_hist("h_truth_total_sumw2_baseline", ""),
      make_reco_hist("h_reco_total_half_response_baseline", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_total_half_response_baseline", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_reco_matched_half_response_baseline", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_matched_half_response_baseline", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_purity_half_response_baseline", ";p_{T}^{reco,calib} [GeV];Purity"),
      make_truth_hist("h_efficiency_half_response_baseline", ";p_{T}^{truth} [GeV];Efficiency"),
      make_resp_hist("h_response_half_response_baseline"),
      make_reco_hist("h_reco_total_sumw2_half_response_baseline", ""),
      make_truth_hist("h_truth_total_sumw2_half_response_baseline", ""),
      make_reco_hist("h_reco_total_half_test_baseline", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_total_half_test_baseline", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_reco_matched_half_test_baseline", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_matched_half_test_baseline", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_purity_half_test_baseline", ";p_{T}^{reco,calib} [GeV];Purity"),
      make_truth_hist("h_efficiency_half_test_baseline", ";p_{T}^{truth} [GeV];Efficiency"),
      make_resp_hist("h_response_half_test_baseline"),
      make_reco_hist("h_reco_total_sumw2_half_test_baseline", ""),
      make_truth_hist("h_truth_total_sumw2_half_test_baseline", "")
    };
  };

  auto write_hist_set = [&](TFile* fout, BaselineHistSet& hs) {
    fout->cd();
    hs.h_reco_total_full->Write();    hs.h_truth_total_full->Write();
    hs.h_reco_matched_full->Write();  hs.h_truth_matched_full->Write();
    hs.h_purity_full->Write();        hs.h_efficiency_full->Write();
    hs.h_response_full->Write();
    hs.h_reco_sumw2_full->Write();    hs.h_truth_sumw2_full->Write();
    hs.h_reco_total_hresp->Write();   hs.h_truth_total_hresp->Write();
    hs.h_reco_matched_hresp->Write(); hs.h_truth_matched_hresp->Write();
    hs.h_purity_hresp->Write();       hs.h_efficiency_hresp->Write();
    hs.h_response_hresp->Write();
    hs.h_reco_sumw2_hresp->Write();   hs.h_truth_sumw2_hresp->Write();
    hs.h_reco_total_htest->Write();   hs.h_truth_total_htest->Write();
    hs.h_reco_matched_htest->Write(); hs.h_truth_matched_htest->Write();
    hs.h_purity_htest->Write();       hs.h_efficiency_htest->Write();
    hs.h_response_htest->Write();
    hs.h_reco_sumw2_htest->Write();   hs.h_truth_sumw2_htest->Write();
  };

  auto add_hist_set = [&](BaselineHistSet& hs, TFile* fin) -> bool {
    auto add_h1 = [&](TH1D* h, const char* name) {
      TH1D* src = static_cast<TH1D*>(fin->Get(name));
      if (!src) return false;
      h->Add(src);
      return true;
    };
    auto add_h2 = [&](TH2D* h, const char* name) {
      TH2D* src = static_cast<TH2D*>(fin->Get(name));
      if (!src) return false;
      h->Add(src);
      return true;
    };
    return
      add_h1(hs.h_reco_total_full, "h_reco_total_baseline") &&
      add_h1(hs.h_truth_total_full, "h_truth_total_baseline") &&
      add_h1(hs.h_reco_matched_full, "h_reco_matched_baseline") &&
      add_h1(hs.h_truth_matched_full, "h_truth_matched_baseline") &&
      add_h1(hs.h_reco_sumw2_full, "h_reco_total_sumw2_baseline") &&
      add_h1(hs.h_truth_sumw2_full, "h_truth_total_sumw2_baseline") &&
      add_h2(hs.h_response_full, "h_response_baseline") &&
      add_h1(hs.h_reco_total_hresp, "h_reco_total_half_response_baseline") &&
      add_h1(hs.h_truth_total_hresp, "h_truth_total_half_response_baseline") &&
      add_h1(hs.h_reco_matched_hresp, "h_reco_matched_half_response_baseline") &&
      add_h1(hs.h_truth_matched_hresp, "h_truth_matched_half_response_baseline") &&
      add_h1(hs.h_reco_sumw2_hresp, "h_reco_total_sumw2_half_response_baseline") &&
      add_h1(hs.h_truth_sumw2_hresp, "h_truth_total_sumw2_half_response_baseline") &&
      add_h2(hs.h_response_hresp, "h_response_half_response_baseline") &&
      add_h1(hs.h_reco_total_htest, "h_reco_total_half_test_baseline") &&
      add_h1(hs.h_truth_total_htest, "h_truth_total_half_test_baseline") &&
      add_h1(hs.h_reco_matched_htest, "h_reco_matched_half_test_baseline") &&
      add_h1(hs.h_truth_matched_htest, "h_truth_matched_half_test_baseline") &&
      add_h1(hs.h_reco_sumw2_htest, "h_reco_total_sumw2_half_test_baseline") &&
      add_h1(hs.h_truth_sumw2_htest, "h_truth_total_sumw2_half_test_baseline") &&
      add_h2(hs.h_response_htest, "h_response_half_test_baseline");
  };

  auto advance_rng = [](TRandom3& rng, const Long64_t n_calls) {
    for (Long64_t i = 0; i < n_calls; ++i) rng.Gaus(0.0, kAdditionalJERSmear);
  };

  auto run_range = [&](const Long64_t start, const Long64_t end, const Long64_t skip_gaus,
                       BaselineHistSet& hs) -> bool {
    TFile* fmc = TFile::Open(UnfoldingWorkflowPP::mc_tree_file(), "READ");
    if (!fmc || fmc->IsZombie()) return false;
    TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
    if (!tree) {
      fmc->Close();
      return false;
    }

    Float_t  mc_vz = 0.f;
    Float_t  mc_truthvz = 0.f;
    Double_t mc_weight = 1.0;
    Int_t    nJetsReco = 0;
    Float_t  jet_reco_e[kMCMaxJets_bl] = {0.f};
    Float_t  jet_reco_pt[kMCMaxJets_bl] = {0.f};
    Float_t  jet_reco_pt_calib[kMCMaxJets_bl] = {0.f};
    Float_t  jet_reco_eta[kMCMaxJets_bl] = {0.f};
    Float_t  jet_reco_phi[kMCMaxJets_bl] = {0.f};
    Float_t  jet_reco_emfrac[kMCMaxJets_bl] = {0.f};
    Int_t    nJetsTruth = 0;
    Float_t  jet_truth_pt[kMCMaxJets_bl] = {0.f};
    Float_t  jet_truth_eta[kMCMaxJets_bl] = {0.f};
    Float_t  jet_truth_phi[kMCMaxJets_bl] = {0.f};
    Float_t  jet_reco_pt_smeared[kMCMaxJets_bl] = {0.f};

    tree->SetBranchStatus("*", 0);
    if (!tree->GetBranch("truthvz")) {
      fmc->Close();
      return false;
    }
    tree->SetBranchStatus("vz",               1); tree->SetBranchAddress("vz",               &mc_vz);
    tree->SetBranchStatus("truthvz",          1); tree->SetBranchAddress("truthvz",          &mc_truthvz);
    tree->SetBranchStatus("weight",           1); tree->SetBranchAddress("weight",           &mc_weight);
    tree->SetBranchStatus("nJetsReco",        1); tree->SetBranchAddress("nJetsReco",        &nJetsReco);
    tree->SetBranchStatus("jet_reco_e",       1); tree->SetBranchAddress("jet_reco_e",       jet_reco_e);
    tree->SetBranchStatus("jet_reco_pt",      1); tree->SetBranchAddress("jet_reco_pt",      jet_reco_pt);
    tree->SetBranchStatus("jet_reco_pt_calib",1); tree->SetBranchAddress("jet_reco_pt_calib",jet_reco_pt_calib);
    tree->SetBranchStatus("jet_reco_eta",     1); tree->SetBranchAddress("jet_reco_eta",     jet_reco_eta);
    tree->SetBranchStatus("jet_reco_phi",     1); tree->SetBranchAddress("jet_reco_phi",     jet_reco_phi);
    tree->SetBranchStatus("jet_reco_emfrac",  1); tree->SetBranchAddress("jet_reco_emfrac",  jet_reco_emfrac);
    tree->SetBranchStatus("nJetsTruth",       1); tree->SetBranchAddress("nJetsTruth",       &nJetsTruth);
    tree->SetBranchStatus("jet_truth_pt",     1); tree->SetBranchAddress("jet_truth_pt",     jet_truth_pt);
    tree->SetBranchStatus("jet_truth_eta",    1); tree->SetBranchAddress("jet_truth_eta",    jet_truth_eta);
    tree->SetBranchStatus("jet_truth_phi",    1); tree->SetBranchAddress("jet_truth_phi",    jet_truth_phi);

    TRandom3 rng(1234);
    advance_rng(rng, skip_gaus);

    for (Long64_t i = start; i < end; ++i) {
      tree->GetEntry(i);
      for (int j = 0; j < nJetsReco && j < kMCMaxJets_bl; ++j) {
        const double s = jet_reco_pt_calib[j] * (1.0 + rng.Gaus(0.0, kAdditionalJERSmear));
        jet_reco_pt_smeared[j] = (s > 0.0) ? static_cast<float>(s) : 0.0f;
      }

      const double w_vz    = get_hist_weight_bl(h_vz_ratio, static_cast<double>(mc_truthvz));
      const double w_event = mc_weight * w_vz;
      if (w_event <= 0.0) continue;

      std::vector<int> truth_ok;
      truth_ok.reserve(nJetsTruth);
      for (int j = 0; j < nJetsTruth && j < kMCMaxJets_bl; ++j) {
        if (jet_truth_pt[j] < truth_pt_lo || jet_truth_pt[j] >= truth_pt_hi) continue;
        if (std::abs(static_cast<double>(jet_truth_eta[j])) >= static_cast<double>(kEtaCut_bl)) continue;
        truth_ok.push_back(j);

        const double truth_pt = static_cast<double>(jet_truth_pt[j]);
        hs.h_truth_total_full->Fill(truth_pt, w_event);
        hs.h_truth_sumw2_full->Fill(truth_pt, w_event * w_event);
        if (i % 2 == 0) {
          hs.h_truth_total_hresp->Fill(truth_pt, w_event);
          hs.h_truth_sumw2_hresp->Fill(truth_pt, w_event * w_event);
        } else {
          hs.h_truth_total_htest->Fill(truth_pt, w_event);
          hs.h_truth_sumw2_htest->Fill(truth_pt, w_event * w_event);
        }
      }

      if (nJetsReco == 0) continue;

      const float vz_for_etacut = (mc_vz < -990.f) ? 0.f : mc_vz;
      std::vector<int> reco_ok;
      reco_ok.reserve(nJetsReco);
      for (int j = 0; j < nJetsReco && j < kMCMaxJets_bl; ++j) {
        if (jet_reco_e[j] < 0.f) continue;
        if (std::abs(static_cast<double>(jet_reco_eta[j])) >= static_cast<double>(kEtaCut_bl)) continue;
        if (apply_reco_emfrac_cut && jet_reco_emfrac[j] >= kEMFracCut_bl) continue;
        if (check_bad_jet_eta(jet_reco_eta[j], vz_for_etacut, 0.4f)) continue;
        const double pt_s = static_cast<double>(jet_reco_pt_smeared[j]);
        if (pt_s < reco_pt_lo || pt_s >= reco_pt_hi) continue;
        reco_ok.push_back(j);
      }

      std::vector<MatchPairPP_bl> pairs;
      pairs.reserve(reco_ok.size() * truth_ok.size());
      for (int ir : reco_ok) {
        for (int it : truth_ok) {
          const float dr = get_match_metric_bl(jet_reco_eta[ir], jet_reco_phi[ir],
                                               jet_truth_eta[it], jet_truth_phi[it], mc_vz);
          if (dr >= kMatchDR_pp) continue;
          pairs.push_back({ir, it, dr});
        }
      }
      std::sort(pairs.begin(), pairs.end(), [](const MatchPairPP_bl& a, const MatchPairPP_bl& b) {
        return a.dr < b.dr;
      });

      std::vector<bool> reco_used(nJetsReco, false);
      std::vector<bool> truth_used(nJetsTruth, false);
      const bool use_half_response = (i % 2 == 0);

      for (const MatchPairPP_bl& pair : pairs) {
        if (reco_used[pair.ireco] || truth_used[pair.itruth]) continue;
        reco_used[pair.ireco] = true;
        truth_used[pair.itruth] = true;

        const double reco_pt  = static_cast<double>(jet_reco_pt_smeared[pair.ireco]);
        const double truth_pt = static_cast<double>(jet_truth_pt[pair.itruth]);
        const double w_reco   = apply_reco_pt_reweight ? get_fit_weight_bl(f_pt_ratio, reco_pt) : 1.0;
        const double w_r      = w_event * w_reco;

        hs.h_reco_total_full->Fill(reco_pt, w_r);
        hs.h_reco_sumw2_full->Fill(reco_pt, w_r * w_r);
        hs.h_reco_matched_full->Fill(reco_pt, w_r);
        hs.h_response_full->Fill(reco_pt, truth_pt, w_r);
        hs.h_truth_matched_full->Fill(truth_pt, w_event);

        if (use_half_response) {
          hs.h_reco_total_hresp->Fill(reco_pt, w_r);
          hs.h_reco_sumw2_hresp->Fill(reco_pt, w_r * w_r);
          hs.h_reco_matched_hresp->Fill(reco_pt, w_r);
          hs.h_response_hresp->Fill(reco_pt, truth_pt, w_r);
          hs.h_truth_matched_hresp->Fill(truth_pt, w_event);
        } else {
          hs.h_reco_total_htest->Fill(reco_pt, w_r);
          hs.h_reco_sumw2_htest->Fill(reco_pt, w_r * w_r);
          hs.h_reco_matched_htest->Fill(reco_pt, w_r);
          hs.h_response_htest->Fill(reco_pt, truth_pt, w_r);
          hs.h_truth_matched_htest->Fill(truth_pt, w_event);
        }
      }

      for (int ir : reco_ok) {
        if (reco_used[ir]) continue;
        const double reco_pt = static_cast<double>(jet_reco_pt_smeared[ir]);
        const double w_reco  = apply_reco_pt_reweight ? get_fit_weight_bl(f_pt_ratio, reco_pt) : 1.0;
        const double w_r     = w_event * w_reco;
        hs.h_reco_total_full->Fill(reco_pt, w_r);
        hs.h_reco_sumw2_full->Fill(reco_pt, w_r * w_r);
        if (use_half_response) {
          hs.h_reco_total_hresp->Fill(reco_pt, w_r);
          hs.h_reco_sumw2_hresp->Fill(reco_pt, w_r * w_r);
        } else {
          hs.h_reco_total_htest->Fill(reco_pt, w_r);
          hs.h_reco_sumw2_htest->Fill(reco_pt, w_r * w_r);
        }
      }
    }
    fmc->Close();
    return true;
  };

  TFile* fmc_scan = TFile::Open(UnfoldingWorkflowPP::mc_tree_file(), "READ");
  if (!fmc_scan || fmc_scan->IsZombie()) {
    std::cerr << "Cannot open MC tree" << std::endl;
    return;
  }
  TTree* tree_scan = static_cast<TTree*>(fmc_scan->Get("tree"));
  if (!tree_scan) {
    std::cerr << "Cannot find tree in MC file" << std::endl;
    fmc_scan->Close();
    return;
  }
  const Long64_t nentries = tree_scan->GetEntries();
  std::cout << "makeunfolding_baseline_pp: " << nentries << " entries" << std::endl;

  BaselineHistSet merged = {h_reco_total_full, h_truth_total_full, h_reco_matched_full,
                            h_truth_matched_full, h_purity_full, h_efficiency_full, h_response_full,
                            h_reco_sumw2_full, h_truth_sumw2_full, h_reco_total_hresp, h_truth_total_hresp,
                            h_reco_matched_hresp, h_truth_matched_hresp, h_purity_hresp, h_efficiency_hresp,
                            h_response_hresp, h_reco_sumw2_hresp, h_truth_sumw2_hresp, h_reco_total_htest,
                            h_truth_total_htest, h_reco_matched_htest, h_truth_matched_htest, h_purity_htest,
                            h_efficiency_htest, h_response_htest, h_reco_sumw2_htest, h_truth_sumw2_htest};

  if (nworkers < 1) nworkers = 1;
  if (nworkers > nentries && nentries > 0) nworkers = static_cast<int>(nentries);

  if (nworkers == 1 || nentries == 0) {
    fmc_scan->Close();
    if (!run_range(0, nentries, 0, merged)) {
      std::cerr << "Serial pp baseline processing failed" << std::endl;
      return;
    }
  } else {
    Int_t nJetsReco_scan = 0;
    tree_scan->SetBranchStatus("*", 0);
    tree_scan->SetBranchStatus("nJetsReco", 1);
    tree_scan->SetBranchAddress("nJetsReco", &nJetsReco_scan);

    std::vector<Long64_t> starts(nworkers, 0);
    std::vector<Long64_t> ends(nworkers, 0);
    for (int iw = 0; iw < nworkers; ++iw) {
      starts[iw] = (nentries * iw) / nworkers;
      ends[iw] = (nentries * (iw + 1)) / nworkers;
    }

    std::vector<Long64_t> skip_gaus(nworkers, 0);
    Long64_t cumulative_smears = 0;
    int next_worker = 1;
    for (Long64_t i = 0; i < nentries; ++i) {
      while (next_worker < nworkers && i == starts[next_worker]) {
        skip_gaus[next_worker] = cumulative_smears;
        ++next_worker;
      }
      tree_scan->GetEntry(i);
      cumulative_smears += std::min<Int_t>(nJetsReco_scan, kMCMaxJets_bl);
    }
    fmc_scan->Close();

    std::vector<pid_t> pids;
    std::vector<std::string> partial_files;
    for (int iw = 0; iw < nworkers; ++iw) {
      const std::string partial = Form("parallel_tmp_unfolding_baseline_%s_worker%d.root",
                                       UnfoldingWorkflowPP::variant_tag(apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str(), iw);
      partial_files.push_back(partial);
      const pid_t pid = fork();
      if (pid < 0) {
        std::cerr << "fork() failed for worker " << iw << std::endl;
        return;
      }
      if (pid == 0) {
        BaselineHistSet worker = book_hist_set();
        const bool ok = run_range(starts[iw], ends[iw], skip_gaus[iw], worker);
        if (!ok) _exit(2);
        TFile* fpart = TFile::Open(partial.c_str(), "RECREATE");
        if (!fpart || fpart->IsZombie()) _exit(3);
        write_hist_set(fpart, worker);
        fpart->Close();
        _exit(0);
      }
      pids.push_back(pid);
    }

    bool workers_ok = true;
    for (pid_t pid : pids) {
      int status = 0;
      if (waitpid(pid, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        workers_ok = false;
      }
    }
    if (!workers_ok) {
      std::cerr << "At least one pp baseline worker failed" << std::endl;
      return;
    }

    for (const std::string& partial : partial_files) {
      TFile* fpart = TFile::Open(partial.c_str(), "READ");
      if (!fpart || fpart->IsZombie() || !add_hist_set(merged, fpart)) {
        std::cerr << "Failed to merge partial file " << partial << std::endl;
        return;
      }
      fpart->Close();
      std::remove(partial.c_str());
    }
  }

  // Compute purity and efficiency
  auto compute_purity = [](TH1D* h_total, TH1D* h_matched, TH1D* h_sumw2, TH1D* h_purity) {
    for (int ib = 1; ib <= h_total->GetNbinsX(); ++ib) {
      const double tot = h_total->GetBinContent(ib);
      const double mat = h_matched->GetBinContent(ib);
      if (tot > 0.0) {
        const double p = mat / tot;
        const double sumw2 = h_sumw2->GetBinContent(ib);
        double perr = 0.0;
        if (sumw2 > 0.0) {
          const double neff = tot * tot / sumw2;
          perr = std::sqrt(std::max(0.0, p * (1.0 - p) / neff));
        }
        h_purity->SetBinContent(ib, p);
        h_purity->SetBinError(ib, perr);
      }
    }
  };
  auto compute_efficiency = [](TH1D* h_total, TH1D* h_matched, TH1D* h_sumw2, TH1D* h_eff) {
    for (int ib = 1; ib <= h_total->GetNbinsX(); ++ib) {
      const double tot = h_total->GetBinContent(ib);
      const double mat = h_matched->GetBinContent(ib);
      if (tot > 0.0) {
        const double e = mat / tot;
        const double sumw2 = h_sumw2->GetBinContent(ib);
        double eerr = 0.0;
        if (sumw2 > 0.0) {
          const double neff = tot * tot / sumw2;
          eerr = std::sqrt(std::max(0.0, e * (1.0 - e) / neff));
        }
        h_eff->SetBinContent(ib, e);
        h_eff->SetBinError(ib, eerr);
      }
    }
  };

  compute_purity(h_reco_total_full, h_reco_matched_full, h_reco_sumw2_full, h_purity_full);
  compute_purity(h_reco_total_hresp, h_reco_matched_hresp, h_reco_sumw2_hresp, h_purity_hresp);
  compute_purity(h_reco_total_htest, h_reco_matched_htest, h_reco_sumw2_htest, h_purity_htest);
  compute_efficiency(h_truth_total_full, h_truth_matched_full, h_truth_sumw2_full, h_efficiency_full);
  compute_efficiency(h_truth_total_hresp, h_truth_matched_hresp, h_truth_sumw2_hresp, h_efficiency_hresp);
  compute_efficiency(h_truth_total_htest, h_truth_matched_htest, h_truth_sumw2_htest, h_efficiency_htest);

  // Write output
  const std::string outname = UnfoldingWorkflowPP::option_root("unfolding_baseline", apply_reco_pt_reweight, apply_reco_emfrac_cut);
  TFile* fout = TFile::Open(outname.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Cannot create " << outname << std::endl;
    return;
  }

  h_data_reco->Write("h_data_reco_all");

  h_reco_total_full->Write();    h_truth_total_full->Write();
  h_reco_matched_full->Write();  h_truth_matched_full->Write();
  h_purity_full->Write();        h_efficiency_full->Write();
  h_response_full->Write();
  h_reco_sumw2_full->Write();    h_truth_sumw2_full->Write();

  h_reco_total_hresp->Write();   h_truth_total_hresp->Write();
  h_reco_matched_hresp->Write(); h_truth_matched_hresp->Write();
  h_purity_hresp->Write();       h_efficiency_hresp->Write();
  h_response_hresp->Write();
  h_reco_sumw2_hresp->Write();   h_truth_sumw2_hresp->Write();

  h_reco_total_htest->Write();   h_truth_total_htest->Write();
  h_reco_matched_htest->Write(); h_truth_matched_htest->Write();
  h_purity_htest->Write();       h_efficiency_htest->Write();
  h_response_htest->Write();
  h_reco_sumw2_htest->Write();   h_truth_sumw2_htest->Write();

  RooUnfoldResponse response_full(h_reco_matched_full, h_truth_matched_full, h_response_full);
  response_full.Write("response_baseline");

  RooUnfoldResponse response_half(h_reco_matched_hresp, h_truth_matched_hresp, h_response_hresp);
  response_half.Write("response_half_response_baseline");

  fout->Close();
  std::cout << "makeunfolding_baseline_pp: done -> " << outname << std::endl;
}
