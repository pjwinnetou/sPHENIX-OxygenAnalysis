// makeunfolding_truthsmear_pp.cc
//
// Identical to makeunfolding_pp.cc except JER smearing is applied via a
// matched truth jet (dR<0.3 OR |dphi|<0.3, no truth eta/pT cut) rather than
// directly on reco pT.
//
//   smeared_pt_reco = pt_reco_calib + pt_truth_matched * Gaus(0, kAdditionalJERSmear)
//
// If no truth match is found, pt_reco_calib is used unsmeared.
// One Gaus draw per reco jet regardless (preserves RNG offset logic).
//
// Usage: makeunfolding_truthsmear_pp(apply_reco_pt_reweight, nworkers)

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

static const float  kMatchDR_tsnom   = 0.3f;
static const int    kMCMaxJets_tsnom = 300;
static const float  kEtaCut_tsnom    = 0.7f;
static const float  kEMFracCut_tsnom = 0.9f;

struct MatchPairPP_tsnom {
  int ireco  = -1;
  int itruth = -1;
  float dr   = 999.f;
};

namespace {

  double get_hist_weight_tsnom(TH1D* h, const double x)
  {
    if (!h) return 1.0;
    const int bin = h->FindBin(x);
    if (bin < 1 || bin > h->GetNbinsX()) return 1.0;
    const double y = h->GetBinContent(bin);
    return (y > 0.0) ? y : 1.0;
  }

  double get_fit_weight_tsnom(TF1* f, const double x)
  {
    if (!f) return 1.0;
    const double y = f->Eval(x);
    return (y > 0.0) ? y : 1.0;
  }

  float get_dphi_tsnom(const float phi1, const float phi2)
  {
    float dphi = phi1 - phi2;
    while (dphi >  M_PI) dphi -= 2.0f * M_PI;
    while (dphi < -M_PI) dphi += 2.0f * M_PI;
    return dphi;
  }

  float get_match_metric_tsnom(const float eta1, const float phi1,
                                const float eta2, const float phi2,
                                const float reco_vz)
  {
    const float deta = eta1 - eta2;
    const float dphi = get_dphi_tsnom(phi1, phi2);
    if (reco_vz > -990.0f)
      return std::sqrt(deta * deta + dphi * dphi);
    const float deta_ell = deta / 3.0f;
    return std::sqrt(deta_ell * deta_ell + dphi * dphi);
  }

} // namespace

void makeunfolding_truthsmear_pp(bool apply_reco_pt_reweight = false, int nworkers = 1,
                                 bool apply_reco_emfrac_cut = false)
{
  TFile* fb59vz = TFile::Open("b59_input_zvertexreweight.root", "READ");
  if (!fb59vz || fb59vz->IsZombie()) {
    std::cerr << "Cannot open b59_input_zvertexreweight.root" << std::endl; return;
  }
  TH1D* h_vz_ratio_in = static_cast<TH1D*>(fb59vz->Get("h_zvertex_reweight"));
  if (!h_vz_ratio_in) {
    std::cerr << "Missing h_zvertex_reweight" << std::endl;
    fb59vz->Close(); return;
  }
  TH1D* h_vz_ratio = static_cast<TH1D*>(h_vz_ratio_in->Clone("h_vz_ratio_tsnom"));
  h_vz_ratio->SetDirectory(nullptr);
  fb59vz->Close();

  TFile* fweight = TFile::Open(UnfoldingWorkflowPP::weights_file(apply_reco_pt_reweight, apply_reco_emfrac_cut), "READ");
  if (!fweight || fweight->IsZombie()) {
    std::cerr << "Cannot open weights file" << std::endl; return;
  }
  TF1* f_pt_ratio = nullptr;
  if (apply_reco_pt_reweight) {
    TF1* f = static_cast<TF1*>(fweight->Get("f_pt_ratio_all_best"));
    if (!f) f = static_cast<TF1*>(fweight->Get("f_pt_ratio_all_pol1"));
    if (f) {
      f_pt_ratio = static_cast<TF1*>(f->Clone("f_pt_ratio_tsnom"));
    } else {
      std::cerr << "Missing pt ratio fit in weights file" << std::endl;
      fweight->Close(); return;
    }
  }
  fweight->Close();

  // Prior weights from truthsmear baseline
  TFile* fprior = TFile::Open(UnfoldingWorkflowPP::option_root_truthsmear(
                                "baseline_prior_weights", apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str(), "READ");
  if (!fprior || fprior->IsZombie()) {
    std::cerr << "Cannot open baseline_prior_weights (truthsmear) file" << std::endl; return;
  }
  TH1D* h_prior_in = static_cast<TH1D*>(fprior->Get("h_prior_weight_all"));
  TF1*  f_prior_in = static_cast<TF1*>(fprior->Get("f_prior_weight_all_sigmoid"));
  if (!h_prior_in && !f_prior_in) {
    std::cerr << "Missing prior weights" << std::endl;
    fprior->Close(); return;
  }
  TH1D* h_prior_weight = h_prior_in ? static_cast<TH1D*>(h_prior_in->Clone("h_prior_weight_tsnom")) : nullptr;
  TF1*  f_prior_weight = f_prior_in ? static_cast<TF1*>(f_prior_in->Clone("f_prior_weight_tsnom"))  : nullptr;
  if (h_prior_weight) h_prior_weight->SetDirectory(nullptr);
  fprior->Close();

  TFile* fdata = TFile::Open(UnfoldingWorkflowPP::inputdata_file(apply_reco_emfrac_cut), "READ");
  if (!fdata || fdata->IsZombie()) {
    std::cerr << "Cannot open inputdata file" << std::endl; return;
  }
  TH1D* h_data_in = static_cast<TH1D*>(fdata->Get("h_sub_jet_pt_calib_all"));
  if (!h_data_in) {
    std::cerr << "Missing h_sub_jet_pt_calib_all" << std::endl;
    fdata->Close(); return;
  }
  TH1D* h_data_reco = static_cast<TH1D*>(h_data_in->Clone("h_data_reco_all"));
  h_data_reco->SetDirectory(nullptr);
  fdata->Close();

  auto get_prior = [&](const double truth_pt) -> double {
    if (f_prior_weight) {
      const double v = f_prior_weight->Eval(truth_pt);
      return (v > 1e-6 && std::isfinite(v)) ? v : 1e-6;
    }
    if (h_prior_weight) {
      const int bin = h_prior_weight->FindBin(truth_pt);
      const double v = h_prior_weight->GetBinContent(bin);
      return (v > 1e-6 && std::isfinite(v)) ? v : 1.0;
    }
    return 1.0;
  };

  auto make_reco_hist = [](const char* name, const char* title) -> TH1D* {
    TH1D* h = new TH1D(name, title, n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
    h->Sumw2(); return h;
  };
  auto make_truth_hist = [](const char* name, const char* title) -> TH1D* {
    TH1D* h = new TH1D(name, title, n_ptbinjet_truth_pp, ptbinjet_truth_pp);
    h->Sumw2(); return h;
  };
  auto make_resp_hist = [](const char* name) -> TH2D* {
    TH2D* h = new TH2D(name, ";p_{T}^{reco,calib} [GeV];p_{T}^{truth} [GeV]",
                        n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp,
                        n_ptbinjet_truth_pp, ptbinjet_truth_pp);
    h->Sumw2(); return h;
  };

  TH1D* h_reco_pt_record_all = new TH1D("h_reco_pt_record_all",
    ";p_{T}^{reco,calib} [GeV];counts", 1000, 0, 100);
  h_reco_pt_record_all->Sumw2();

  TH1D* h_reco_total_full     = make_reco_hist("h_reco_total_nominal",          ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_total_full    = make_truth_hist("h_truth_total_nominal",         ";p_{T}^{truth} [GeV];counts");
  TH1D* h_reco_matched_full   = make_reco_hist("h_reco_matched_nominal",         ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_matched_full  = make_truth_hist("h_truth_matched_nominal",       ";p_{T}^{truth} [GeV];counts");
  TH1D* h_purity_full         = make_reco_hist("h_purity_nominal",               ";p_{T}^{reco,calib} [GeV];Purity");
  TH1D* h_efficiency_full     = make_truth_hist("h_efficiency_nominal",           ";p_{T}^{truth} [GeV];Efficiency");
  TH2D* h_response_full       = make_resp_hist("h_response_nominal");
  TH1D* h_reco_sumw2_full     = make_reco_hist("h_reco_total_sumw2_nominal",     "");
  TH1D* h_truth_sumw2_full    = make_truth_hist("h_truth_total_sumw2_nominal",   "");

  TH1D* h_reco_total_hresp    = make_reco_hist("h_reco_total_half_response_nominal",    ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_total_hresp   = make_truth_hist("h_truth_total_half_response_nominal",  ";p_{T}^{truth} [GeV];counts");
  TH1D* h_reco_matched_hresp  = make_reco_hist("h_reco_matched_half_response_nominal",  ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_matched_hresp = make_truth_hist("h_truth_matched_half_response_nominal",";p_{T}^{truth} [GeV];counts");
  TH1D* h_purity_hresp        = make_reco_hist("h_purity_half_response_nominal",        ";p_{T}^{reco,calib} [GeV];Purity");
  TH1D* h_efficiency_hresp    = make_truth_hist("h_efficiency_half_response_nominal",   ";p_{T}^{truth} [GeV];Efficiency");
  TH2D* h_response_hresp      = make_resp_hist("h_response_half_response_nominal");
  TH1D* h_reco_sumw2_hresp    = make_reco_hist("h_reco_total_sumw2_half_response_nominal","");
  TH1D* h_truth_sumw2_hresp   = make_truth_hist("h_truth_total_sumw2_half_response_nominal","");

  TH1D* h_reco_total_htest    = make_reco_hist("h_reco_total_half_test_nominal",    ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_total_htest   = make_truth_hist("h_truth_total_half_test_nominal",  ";p_{T}^{truth} [GeV];counts");
  TH1D* h_reco_matched_htest  = make_reco_hist("h_reco_matched_half_test_nominal",  ";p_{T}^{reco,calib} [GeV];counts");
  TH1D* h_truth_matched_htest = make_truth_hist("h_truth_matched_half_test_nominal",";p_{T}^{truth} [GeV];counts");
  TH1D* h_purity_htest        = make_reco_hist("h_purity_half_test_nominal",        ";p_{T}^{reco,calib} [GeV];Purity");
  TH1D* h_efficiency_htest    = make_truth_hist("h_efficiency_half_test_nominal",   ";p_{T}^{truth} [GeV];Efficiency");
  TH2D* h_response_htest      = make_resp_hist("h_response_half_test_nominal");
  TH1D* h_reco_sumw2_htest    = make_reco_hist("h_reco_total_sumw2_half_test_nominal","");
  TH1D* h_truth_sumw2_htest   = make_truth_hist("h_truth_total_sumw2_half_test_nominal","");

  const double reco_pt_lo  = ptbinjet_calib_jettrig_pp[0];
  const double reco_pt_hi  = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];
  const double truth_pt_lo = ptbinjet_truth_pp[0];
  const double truth_pt_hi = ptbinjet_truth_pp[n_ptbinjet_truth_pp];

  struct NomHistSet {
    TH1D* h_reco_pt_record_all;
    TH1D* h_reco_total_full;    TH1D* h_truth_total_full;
    TH1D* h_reco_matched_full;  TH1D* h_truth_matched_full;
    TH1D* h_purity_full;        TH1D* h_efficiency_full;
    TH2D* h_response_full;
    TH1D* h_reco_sumw2_full;    TH1D* h_truth_sumw2_full;
    TH1D* h_reco_total_hresp;   TH1D* h_truth_total_hresp;
    TH1D* h_reco_matched_hresp; TH1D* h_truth_matched_hresp;
    TH1D* h_purity_hresp;       TH1D* h_efficiency_hresp;
    TH2D* h_response_hresp;
    TH1D* h_reco_sumw2_hresp;   TH1D* h_truth_sumw2_hresp;
    TH1D* h_reco_total_htest;   TH1D* h_truth_total_htest;
    TH1D* h_reco_matched_htest; TH1D* h_truth_matched_htest;
    TH1D* h_purity_htest;       TH1D* h_efficiency_htest;
    TH2D* h_response_htest;
    TH1D* h_reco_sumw2_htest;   TH1D* h_truth_sumw2_htest;
  };

  auto book_hist_set = [&]() -> NomHistSet {
    TH1D* record = new TH1D("h_reco_pt_record_all", ";p_{T}^{reco,calib} [GeV];counts", 1000, 0, 100);
    record->Sumw2();
    return {
      record,
      make_reco_hist("h_reco_total_nominal", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_total_nominal", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_reco_matched_nominal", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_matched_nominal", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_purity_nominal", ";p_{T}^{reco,calib} [GeV];Purity"),
      make_truth_hist("h_efficiency_nominal", ";p_{T}^{truth} [GeV];Efficiency"),
      make_resp_hist("h_response_nominal"),
      make_reco_hist("h_reco_total_sumw2_nominal", ""),
      make_truth_hist("h_truth_total_sumw2_nominal", ""),
      make_reco_hist("h_reco_total_half_response_nominal", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_total_half_response_nominal", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_reco_matched_half_response_nominal", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_matched_half_response_nominal", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_purity_half_response_nominal", ";p_{T}^{reco,calib} [GeV];Purity"),
      make_truth_hist("h_efficiency_half_response_nominal", ";p_{T}^{truth} [GeV];Efficiency"),
      make_resp_hist("h_response_half_response_nominal"),
      make_reco_hist("h_reco_total_sumw2_half_response_nominal", ""),
      make_truth_hist("h_truth_total_sumw2_half_response_nominal", ""),
      make_reco_hist("h_reco_total_half_test_nominal", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_total_half_test_nominal", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_reco_matched_half_test_nominal", ";p_{T}^{reco,calib} [GeV];counts"),
      make_truth_hist("h_truth_matched_half_test_nominal", ";p_{T}^{truth} [GeV];counts"),
      make_reco_hist("h_purity_half_test_nominal", ";p_{T}^{reco,calib} [GeV];Purity"),
      make_truth_hist("h_efficiency_half_test_nominal", ";p_{T}^{truth} [GeV];Efficiency"),
      make_resp_hist("h_response_half_test_nominal"),
      make_reco_hist("h_reco_total_sumw2_half_test_nominal", ""),
      make_truth_hist("h_truth_total_sumw2_half_test_nominal", "")
    };
  };

  auto write_hist_set = [&](TFile* fout, NomHistSet& hs) {
    fout->cd();
    hs.h_reco_pt_record_all->Write();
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

  auto add_hist_set = [&](NomHistSet& hs, TFile* fin) -> bool {
    auto add_h1 = [&](TH1D* h, const char* name) -> bool {
      TH1D* src = static_cast<TH1D*>(fin->Get(name));
      if (!src) return false;
      h->Add(src); return true;
    };
    auto add_h2 = [&](TH2D* h, const char* name) -> bool {
      TH2D* src = static_cast<TH2D*>(fin->Get(name));
      if (!src) return false;
      h->Add(src); return true;
    };
    return
      add_h1(hs.h_reco_pt_record_all,  "h_reco_pt_record_all") &&
      add_h1(hs.h_reco_total_full,     "h_reco_total_nominal") &&
      add_h1(hs.h_truth_total_full,    "h_truth_total_nominal") &&
      add_h1(hs.h_reco_matched_full,   "h_reco_matched_nominal") &&
      add_h1(hs.h_truth_matched_full,  "h_truth_matched_nominal") &&
      add_h1(hs.h_reco_sumw2_full,     "h_reco_total_sumw2_nominal") &&
      add_h1(hs.h_truth_sumw2_full,    "h_truth_total_sumw2_nominal") &&
      add_h2(hs.h_response_full,       "h_response_nominal") &&
      add_h1(hs.h_reco_total_hresp,    "h_reco_total_half_response_nominal") &&
      add_h1(hs.h_truth_total_hresp,   "h_truth_total_half_response_nominal") &&
      add_h1(hs.h_reco_matched_hresp,  "h_reco_matched_half_response_nominal") &&
      add_h1(hs.h_truth_matched_hresp, "h_truth_matched_half_response_nominal") &&
      add_h1(hs.h_reco_sumw2_hresp,    "h_reco_total_sumw2_half_response_nominal") &&
      add_h1(hs.h_truth_sumw2_hresp,   "h_truth_total_sumw2_half_response_nominal") &&
      add_h2(hs.h_response_hresp,      "h_response_half_response_nominal") &&
      add_h1(hs.h_reco_total_htest,    "h_reco_total_half_test_nominal") &&
      add_h1(hs.h_truth_total_htest,   "h_truth_total_half_test_nominal") &&
      add_h1(hs.h_reco_matched_htest,  "h_reco_matched_half_test_nominal") &&
      add_h1(hs.h_truth_matched_htest, "h_truth_matched_half_test_nominal") &&
      add_h1(hs.h_reco_sumw2_htest,    "h_reco_total_sumw2_half_test_nominal") &&
      add_h1(hs.h_truth_sumw2_htest,   "h_truth_total_sumw2_half_test_nominal") &&
      add_h2(hs.h_response_htest,      "h_response_half_test_nominal");
  };

  auto advance_rng = [](TRandom3& rng, const Long64_t n_calls) {
    for (Long64_t i = 0; i < n_calls; ++i) rng.Gaus(0.0, kAdditionalJERSmear);
  };

  auto run_range = [&](const Long64_t start, const Long64_t end, const Long64_t skip_gaus,
                       NomHistSet& hs) -> bool {
    TFile* fmc = TFile::Open(UnfoldingWorkflowPP::mc_tree_file(), "READ");
    if (!fmc || fmc->IsZombie()) return false;
    TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
    if (!tree) { fmc->Close(); return false; }

    Float_t  mc_vz = 0.f, mc_truthvz = 0.f;
    Double_t mc_weight = 1.0;
    Int_t    nJetsReco = 0, nJetsTruth = 0;
    Float_t  jet_reco_e[kMCMaxJets_tsnom]        = {0.f};
    Float_t  jet_reco_pt[kMCMaxJets_tsnom]        = {0.f};
    Float_t  jet_reco_pt_calib[kMCMaxJets_tsnom]  = {0.f};
    Float_t  jet_reco_eta[kMCMaxJets_tsnom]        = {0.f};
    Float_t  jet_reco_phi[kMCMaxJets_tsnom]        = {0.f};
    Float_t  jet_reco_emfrac[kMCMaxJets_tsnom]     = {0.f};
    Float_t  jet_truth_pt[kMCMaxJets_tsnom]        = {0.f};
    Float_t  jet_truth_eta[kMCMaxJets_tsnom]       = {0.f};
    Float_t  jet_truth_phi[kMCMaxJets_tsnom]       = {0.f};
    Float_t  jet_reco_pt_smeared[kMCMaxJets_tsnom] = {0.f};

    tree->SetBranchStatus("*", 0);
    if (!tree->GetBranch("truthvz")) { fmc->Close(); return false; }
    tree->SetBranchStatus("vz",                1); tree->SetBranchAddress("vz",                &mc_vz);
    tree->SetBranchStatus("truthvz",           1); tree->SetBranchAddress("truthvz",           &mc_truthvz);
    tree->SetBranchStatus("weight",            1); tree->SetBranchAddress("weight",            &mc_weight);
    tree->SetBranchStatus("nJetsReco",         1); tree->SetBranchAddress("nJetsReco",         &nJetsReco);
    tree->SetBranchStatus("jet_reco_e",        1); tree->SetBranchAddress("jet_reco_e",        jet_reco_e);
    tree->SetBranchStatus("jet_reco_pt",       1); tree->SetBranchAddress("jet_reco_pt",       jet_reco_pt);
    tree->SetBranchStatus("jet_reco_pt_calib", 1); tree->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
    tree->SetBranchStatus("jet_reco_eta",      1); tree->SetBranchAddress("jet_reco_eta",      jet_reco_eta);
    tree->SetBranchStatus("jet_reco_phi",      1); tree->SetBranchAddress("jet_reco_phi",      jet_reco_phi);
    tree->SetBranchStatus("jet_reco_emfrac",   1); tree->SetBranchAddress("jet_reco_emfrac",   jet_reco_emfrac);
    tree->SetBranchStatus("nJetsTruth",        1); tree->SetBranchAddress("nJetsTruth",        &nJetsTruth);
    tree->SetBranchStatus("jet_truth_pt",      1); tree->SetBranchAddress("jet_truth_pt",      jet_truth_pt);
    tree->SetBranchStatus("jet_truth_eta",     1); tree->SetBranchAddress("jet_truth_eta",     jet_truth_eta);
    tree->SetBranchStatus("jet_truth_phi",     1); tree->SetBranchAddress("jet_truth_phi",     jet_truth_phi);

    TRandom3 rng(1234);
    advance_rng(rng, skip_gaus);

    for (Long64_t i = start; i < end; ++i) {
      tree->GetEntry(i);

      // Draw one Gaus per reco jet (preserves RNG offset consistency)
      float gaus_draw[kMCMaxJets_tsnom] = {0.f};
      for (int j = 0; j < nJetsReco && j < kMCMaxJets_tsnom; ++j)
        gaus_draw[j] = static_cast<float>(rng.Gaus(0.0, kAdditionalJERSmear));

      // Truth-matched JER: find nearest truth per reco via dR<0.3 OR |dphi|<0.3
      for (int j = 0; j < nJetsReco && j < kMCMaxJets_tsnom; ++j) {
        float best_dr = 999.f;
        int   best_it = -1;
        for (int jt = 0; jt < nJetsTruth && jt < kMCMaxJets_tsnom; ++jt) {
          const float dr   = get_match_metric_tsnom(jet_reco_eta[j], jet_reco_phi[j],
                                                    jet_truth_eta[jt], jet_truth_phi[jt], mc_vz);
          const float adph = std::abs(get_dphi_tsnom(jet_reco_phi[j], jet_truth_phi[jt]));
          if ((dr < kMatchDR_tsnom || adph < kMatchDR_tsnom) && dr < best_dr) {
            best_dr = dr; best_it = jt;
          }
        }
        if (best_it >= 0) {
          const double pt_add = jet_truth_pt[best_it] * static_cast<double>(gaus_draw[j]);
          const double s      = jet_reco_pt_calib[j] + pt_add;
          jet_reco_pt_smeared[j] = (s > 0.0) ? static_cast<float>(s) : 0.0f;
        } else {
          jet_reco_pt_smeared[j] = jet_reco_pt_calib[j];
        }
      }

      const double w_vz    = get_hist_weight_tsnom(h_vz_ratio, static_cast<double>(mc_truthvz));
      const double w_event = mc_weight * w_vz;
      if (w_event <= 0.0) continue;

      std::vector<int> truth_ok;
      truth_ok.reserve(nJetsTruth);
      for (int j = 0; j < nJetsTruth && j < kMCMaxJets_tsnom; ++j) {
        if (jet_truth_pt[j] < truth_pt_lo || jet_truth_pt[j] >= truth_pt_hi) continue;
        if (std::abs(static_cast<double>(jet_truth_eta[j])) >= static_cast<double>(kEtaCut_tsnom)) continue;
        truth_ok.push_back(j);

        const double truth_pt = static_cast<double>(jet_truth_pt[j]);
        const double w_prior  = get_prior(truth_pt);
        const double w        = w_event * w_prior;
        hs.h_truth_total_full->Fill(truth_pt, w);
        hs.h_truth_sumw2_full->Fill(truth_pt, w * w);
        if (i % 2 == 0) {
          hs.h_truth_total_hresp->Fill(truth_pt, w);
          hs.h_truth_sumw2_hresp->Fill(truth_pt, w * w);
        } else {
          hs.h_truth_total_htest->Fill(truth_pt, w);
          hs.h_truth_sumw2_htest->Fill(truth_pt, w * w);
        }
      }

      if (nJetsReco == 0) continue;

      for (int j = 0; j < nJetsReco && j < kMCMaxJets_tsnom; ++j) {
        if (jet_reco_e[j] < 0.f) continue;
        if (std::abs(static_cast<double>(jet_reco_eta[j])) >= static_cast<double>(kEtaCut_tsnom)) continue;
        if (apply_reco_emfrac_cut && jet_reco_emfrac[j] >= kEMFracCut_tsnom) continue;
        const double raw_pt = static_cast<double>(jet_reco_pt[j]);
        if (raw_pt < 19.0) continue;
        hs.h_reco_pt_record_all->Fill(raw_pt, w_event);
      }

      const float vz_for_etacut = (mc_vz < -990.f) ? 0.f : mc_vz;
      std::vector<int> reco_ok;
      reco_ok.reserve(nJetsReco);
      for (int j = 0; j < nJetsReco && j < kMCMaxJets_tsnom; ++j) {
        if (jet_reco_e[j] < 0.f) continue;
        if (std::abs(static_cast<double>(jet_reco_eta[j])) >= static_cast<double>(kEtaCut_tsnom)) continue;
        if (apply_reco_emfrac_cut && jet_reco_emfrac[j] >= kEMFracCut_tsnom) continue;
        if (check_bad_jet_eta(jet_reco_eta[j], vz_for_etacut, 0.4f)) continue;
        const double pt_s = static_cast<double>(jet_reco_pt_smeared[j]);
        if (pt_s < reco_pt_lo || pt_s >= reco_pt_hi) continue;
        reco_ok.push_back(j);
      }

      // Nominal matching (truth eta cut, 1-to-1 greedy)
      std::vector<MatchPairPP_tsnom> pairs;
      pairs.reserve(reco_ok.size() * truth_ok.size());
      for (int ir : reco_ok) {
        for (int it : truth_ok) {
          const float dr = get_match_metric_tsnom(jet_reco_eta[ir], jet_reco_phi[ir],
                                                   jet_truth_eta[it], jet_truth_phi[it], mc_vz);
          if (dr >= kMatchDR_tsnom) continue;
          pairs.push_back({ir, it, dr});
        }
      }
      std::sort(pairs.begin(), pairs.end(), [](const MatchPairPP_tsnom& a, const MatchPairPP_tsnom& b) {
        return a.dr < b.dr;
      });

      std::vector<bool> reco_used(nJetsReco, false);
      std::vector<bool> truth_used(nJetsTruth, false);
      const bool use_half_response = (i % 2 == 0);
      std::vector<MatchPairPP_tsnom> selected_pairs;
      selected_pairs.reserve(std::min(reco_ok.size(), truth_ok.size()));

      for (const MatchPairPP_tsnom& pair : pairs) {
        if (reco_used[pair.ireco] || truth_used[pair.itruth]) continue;
        reco_used[pair.ireco] = true;
        truth_used[pair.itruth] = true;
        selected_pairs.push_back(pair);
      }

      for (const MatchPairPP_tsnom& pair : selected_pairs) {
        const double reco_pt  = static_cast<double>(jet_reco_pt_smeared[pair.ireco]);
        const double truth_pt = static_cast<double>(jet_truth_pt[pair.itruth]);
        const double w_prior  = get_prior(truth_pt);
        const double w        = w_event * w_prior;
        const double w_reco   = apply_reco_pt_reweight ? get_fit_weight_tsnom(f_pt_ratio, reco_pt) : 1.0;
        const double w_r      = w_event * w_reco;
        const double w_resp   = w * w_reco;

        hs.h_reco_total_full->Fill(reco_pt, w_r);
        hs.h_reco_sumw2_full->Fill(reco_pt, w_r * w_r);
        hs.h_reco_matched_full->Fill(reco_pt, w_r);
        hs.h_response_full->Fill(reco_pt, truth_pt, w_resp);
        hs.h_truth_matched_full->Fill(truth_pt, w);

        if (use_half_response) {
          hs.h_reco_total_hresp->Fill(reco_pt, w_r);
          hs.h_reco_sumw2_hresp->Fill(reco_pt, w_r * w_r);
          hs.h_reco_matched_hresp->Fill(reco_pt, w_r);
          hs.h_response_hresp->Fill(reco_pt, truth_pt, w_resp);
          hs.h_truth_matched_hresp->Fill(truth_pt, w);
        } else {
          hs.h_reco_total_htest->Fill(reco_pt, w_r);
          hs.h_reco_sumw2_htest->Fill(reco_pt, w_r * w_r);
          hs.h_reco_matched_htest->Fill(reco_pt, w_r);
          hs.h_response_htest->Fill(reco_pt, truth_pt, w_resp);
          hs.h_truth_matched_htest->Fill(truth_pt, w);
        }
      }

      for (int ir : reco_ok) {
        if (reco_used[ir]) continue;
        const double reco_pt = static_cast<double>(jet_reco_pt_smeared[ir]);
        const double w_reco  = apply_reco_pt_reweight ? get_fit_weight_tsnom(f_pt_ratio, reco_pt) : 1.0;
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
    std::cerr << "Cannot open MC tree" << std::endl; return;
  }
  TTree* tree_scan = static_cast<TTree*>(fmc_scan->Get("tree"));
  if (!tree_scan) {
    std::cerr << "Cannot find tree" << std::endl;
    fmc_scan->Close(); return;
  }
  const Long64_t nentries = tree_scan->GetEntries();
  std::cout << "makeunfolding_truthsmear_pp: " << nentries << " entries, "
            << nworkers << " worker(s)" << std::endl;

  NomHistSet merged = {
    h_reco_pt_record_all,
    h_reco_total_full,   h_truth_total_full,   h_reco_matched_full,  h_truth_matched_full,
    h_purity_full,       h_efficiency_full,     h_response_full,
    h_reco_sumw2_full,   h_truth_sumw2_full,
    h_reco_total_hresp,  h_truth_total_hresp,  h_reco_matched_hresp, h_truth_matched_hresp,
    h_purity_hresp,      h_efficiency_hresp,    h_response_hresp,
    h_reco_sumw2_hresp,  h_truth_sumw2_hresp,
    h_reco_total_htest,  h_truth_total_htest,  h_reco_matched_htest, h_truth_matched_htest,
    h_purity_htest,      h_efficiency_htest,    h_response_htest,
    h_reco_sumw2_htest,  h_truth_sumw2_htest
  };

  if (nworkers < 1) nworkers = 1;
  if (nworkers > nentries && nentries > 0) nworkers = static_cast<int>(nentries);

  if (nworkers == 1 || nentries == 0) {
    fmc_scan->Close();
    if (!run_range(0, nentries, 0, merged)) {
      std::cerr << "Serial processing failed" << std::endl; return;
    }
  } else {
    Int_t nJetsReco_scan = 0;
    tree_scan->SetBranchStatus("*", 0);
    tree_scan->SetBranchStatus("nJetsReco", 1);
    tree_scan->SetBranchAddress("nJetsReco", &nJetsReco_scan);

    std::vector<Long64_t> starts(nworkers, 0), ends(nworkers, 0), skip_gaus(nworkers, 0);
    for (int iw = 0; iw < nworkers; ++iw) {
      starts[iw] = (nentries * iw) / nworkers;
      ends[iw]   = (nentries * (iw + 1)) / nworkers;
    }

    Long64_t cumulative = 0;
    int next_worker = 1;
    for (Long64_t i = 0; i < nentries; ++i) {
      while (next_worker < nworkers && i == starts[next_worker]) {
        skip_gaus[next_worker] = cumulative; ++next_worker;
      }
      tree_scan->GetEntry(i);
      cumulative += std::min<Int_t>(nJetsReco_scan, kMCMaxJets_tsnom);
    }
    fmc_scan->Close();

    std::vector<pid_t> pids;
    std::vector<std::string> partial_files;
    for (int iw = 0; iw < nworkers; ++iw) {
      const std::string partial = Form("parallel_tmp_unfolding_output_truthsmear_%s_worker%d.root",
        UnfoldingWorkflowPP::variant_tag_truthsmear(apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str(), iw);
      partial_files.push_back(partial);
      const pid_t pid = fork();
      if (pid < 0) { std::cerr << "fork() failed" << std::endl; return; }
      if (pid == 0) {
        NomHistSet worker = book_hist_set();
        if (!run_range(starts[iw], ends[iw], skip_gaus[iw], worker)) _exit(2);
        TFile* fpart = TFile::Open(partial.c_str(), "RECREATE");
        if (!fpart || fpart->IsZombie()) _exit(3);
        write_hist_set(fpart, worker);
        fpart->Close();
        _exit(0);
      }
      pids.push_back(pid);
    }

    bool ok = true;
    for (pid_t pid : pids) {
      int status = 0;
      if (waitpid(pid, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) ok = false;
    }
    if (!ok) { std::cerr << "At least one worker failed" << std::endl; return; }

    for (const std::string& partial : partial_files) {
      TFile* fpart = TFile::Open(partial.c_str(), "READ");
      if (!fpart || fpart->IsZombie() || !add_hist_set(merged, fpart)) {
        std::cerr << "Failed to merge " << partial << std::endl; return;
      }
      fpart->Close();
      std::remove(partial.c_str());
    }
  }

  auto compute_purity = [](TH1D* h_tot, TH1D* h_mat, TH1D* h_sw2, TH1D* h_pur) {
    for (int ib = 1; ib <= h_tot->GetNbinsX(); ++ib) {
      const double tot = h_tot->GetBinContent(ib);
      const double mat = h_mat->GetBinContent(ib);
      if (tot > 0.0) {
        const double p = mat / tot;
        const double sw2 = h_sw2->GetBinContent(ib);
        double perr = 0.0;
        if (sw2 > 0.0) {
          const double neff = tot * tot / sw2;
          perr = std::sqrt(std::max(0.0, p * (1.0 - p) / neff));
        }
        h_pur->SetBinContent(ib, p); h_pur->SetBinError(ib, perr);
      }
    }
  };
  auto compute_efficiency = [](TH1D* h_tot, TH1D* h_mat, TH1D* h_sw2, TH1D* h_eff) {
    for (int ib = 1; ib <= h_tot->GetNbinsX(); ++ib) {
      const double tot = h_tot->GetBinContent(ib);
      const double mat = h_mat->GetBinContent(ib);
      if (tot > 0.0) {
        const double e = mat / tot;
        const double sw2 = h_sw2->GetBinContent(ib);
        double eerr = 0.0;
        if (sw2 > 0.0) {
          const double neff = tot * tot / sw2;
          eerr = std::sqrt(std::max(0.0, e * (1.0 - e) / neff));
        }
        h_eff->SetBinContent(ib, e); h_eff->SetBinError(ib, eerr);
      }
    }
  };

  compute_purity(h_reco_total_full,  h_reco_matched_full,  h_reco_sumw2_full,  h_purity_full);
  compute_purity(h_reco_total_hresp, h_reco_matched_hresp, h_reco_sumw2_hresp, h_purity_hresp);
  compute_purity(h_reco_total_htest, h_reco_matched_htest, h_reco_sumw2_htest, h_purity_htest);
  compute_efficiency(h_truth_total_full,  h_truth_matched_full,  h_truth_sumw2_full,  h_efficiency_full);
  compute_efficiency(h_truth_total_hresp, h_truth_matched_hresp, h_truth_sumw2_hresp, h_efficiency_hresp);
  compute_efficiency(h_truth_total_htest, h_truth_matched_htest, h_truth_sumw2_htest, h_efficiency_htest);

  const std::string outname = UnfoldingWorkflowPP::option_root_truthsmear("unfolding_output",
                                apply_reco_pt_reweight, apply_reco_emfrac_cut);
  TFile* fout = TFile::Open(outname.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Cannot create " << outname << std::endl; return;
  }

  h_data_reco->Write("h_data_reco_all");
  h_reco_pt_record_all->Write();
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
  response_full.Write("response_nominal");
  RooUnfoldResponse response_half(h_reco_matched_hresp, h_truth_matched_hresp, h_response_hresp);
  response_half.Write("response_half_response_nominal");

  fout->Close();
  std::cout << "makeunfolding_truthsmear_pp: done -> " << outname << std::endl;
}
