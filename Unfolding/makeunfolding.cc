#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>

#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TTree.h"

#include "RooUnfoldResponse.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/jersmear.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/truth_sumet_weight.h"
#include "unfolding_workflow.h"

const float kMatchDR = 0.3;
const int kNSelections = nCentBins + 1;

struct MatchPair
{
  int ireco = -1;
  int itruth = -1;
  float dr = 999.;
};

namespace
{
  const char* centrality_label(const int icent)
  {
    return (icent == 0) ? "all" : Form("cent%d", icent - 1);
  }

  std::string cent_suffix(const int icent)
  {
    return (icent == 0) ? "" : Form("_cent%d", icent - 1);
  }

  double get_hist_weight(TH1D* h, const double x)
  {
    if (!h) return 1.0;
    const int bin = h->FindBin(x);
    const double y = h->GetBinContent(bin);
    return (y > 0.0) ? y : 1.0;
  }

  double get_fit_weight(TF1* f, const double x)
  {
    if (!f) return 1.0;
    const double y = f->Eval(x);
    return (y > 0.0) ? y : 1.0;
  }

  TF1* load_pt_reweight_fit(TFile* fweight, const int icent, const char* rSuffix, const char* clone_suffix)
  {
    const bool is_all = (icent == 0);
    const std::string best_name = is_all ? Form("f_pt_ratio_all_best_%s", rSuffix)
                                         : Form("f_pt_ratio_cent_%d_best_%s", icent - 1, rSuffix);
    const std::string fallback_name = is_all ? Form("f_pt_ratio_all_pol1_%s", rSuffix)
                                             : Form("f_pt_ratio_cent_%d_pol1_%s", icent - 1, rSuffix);

    TF1* f = static_cast<TF1*>(fweight->Get(best_name.c_str()));
    if (!f) {
      std::cerr << "Missing " << best_name << "; falling back to " << fallback_name << std::endl;
      f = static_cast<TF1*>(fweight->Get(fallback_name.c_str()));
    }
    if (!f) {
      std::cerr << "Missing reco-pT weight fit for selection " << centrality_label(icent)
                << " " << rSuffix << std::endl;
      return nullptr;
    }
    return static_cast<TF1*>(f->Clone(Form("%s_%s", best_name.c_str(), clone_suffix)));
  }

  TF1* load_prior_weight_fit(TFile* fprior, const int icent, const char* rSuffix, const char* clone_suffix)
  {
    const char* label = centrality_label(icent);
    const std::string candidates[] = {
      Form("f_prior_weight_%s_sigmoid_%s", label, rSuffix),
      Form("f_prior_weight_%s_lin_gauss_%s", label, rSuffix),
      Form("f_prior_weight_%s_poly2_gaus_%s", label, rSuffix),
      Form("f_prior_weight_%s_pol3_%s", label, rSuffix),
      Form("f_prior_weight_%s_pol4_%s", label, rSuffix)
    };

    TF1* f = nullptr;
    for (const std::string& name : candidates) {
      f = static_cast<TF1*>(fprior->Get(name.c_str()));
      if (f) return static_cast<TF1*>(f->Clone(Form("%s_%s", name.c_str(), clone_suffix)));
    }

    std::cerr << "Missing prior-weight fit for selection " << label << " " << rSuffix << std::endl;
    return nullptr;
  }
}

void makeunfolding(const bool apply_reco_pt_reweight = true, const bool applyDijetCut = true,
                   const bool applyEmcalFracCut = false,
                   const bool applyEmcalFracCutNoUpper = false,
                   const bool applyTimeShiftCorrection = true,
                   int nworkers = 32)
{
  TFile* fweightvz = TFile::Open(UnfoldingWorkflow::corrections_weight_file(applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "READ");
  if (!fweightvz || fweightvz->IsZombie()) {
    std::cerr << "Failed to open out_weights_datamc_vzweight_dijet" << applyDijetCut << ".root" << std::endl;
    return;
  }

  TH1D* h_vz_ratio_in = static_cast<TH1D*>(fweightvz->Get("h_vz_ratio"));
  if (!h_vz_ratio_in) {
    std::cerr << "Failed to get h_vz_ratio" << std::endl;
    fweightvz->Close();
    return;
  }
  TH1D* h_vz_ratio = static_cast<TH1D*>(h_vz_ratio_in->Clone("h_vz_ratio_for_nominal"));
  h_vz_ratio->SetDirectory(nullptr);

  TF1* f_pt_ratio[kNR][kNSelections] = {{nullptr}};
  for (int r = 0; r < kNR; ++r) {
    for (int icent = 0; icent < kNSelections; ++icent) {
      f_pt_ratio[r][icent] = load_pt_reweight_fit(fweightvz, icent, kJetRSuffix[r], "nominal_input");
    }
  }
  fweightvz->Close();

  TH1D* h_mbd_ratio = nullptr;
  {
    TFile* fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    if (fmbd && !fmbd->IsZombie()) {
      TH1D* htmp = static_cast<TH1D*>(fmbd->Get("h_ratio_cent"));
      if (htmp) { h_mbd_ratio = static_cast<TH1D*>(htmp->Clone("h_mbd_ratio_nominal")); h_mbd_ratio->SetDirectory(nullptr); }
      fmbd->Close();
    }
    if (!h_mbd_ratio) std::cerr << "WARNING: cannot load h_ratio_cent; centbin weight = 1\n";
  }

  TFile* fdata = TFile::Open(UnfoldingWorkflow::histmaker_inputdata_file(applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "READ");
  if (!fdata || fdata->IsZombie()) {
    std::cerr << "Failed to open tagged HistMaker reco input" << std::endl;
    return;
  }

  TFile* fprior = TFile::Open(UnfoldingWorkflow::option_root("baseline_prior_weights", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "READ");
  if (!fprior || fprior->IsZombie()) {
    std::cerr << "Failed to open tagged baseline prior weights file" << std::endl;
    fdata->Close();
    return;
  }

  TF1* f_prior_weight[kNR][kNSelections] = {{nullptr}};
  for (int r = 0; r < kNR; ++r) {
    for (int icent = 0; icent < kNSelections; ++icent) {
      TF1* f = load_prior_weight_fit(fprior, icent, kJetRSuffix[r], "nominal_input");
      if (!f) {
        fprior->Close();
        fdata->Close();
        return;
      }
      f_prior_weight[r][icent] = f;
    }
  }
  fprior->Close();

  TH1D* h_data[kNR][kNSelections] = {{nullptr}};
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    {
      TH1D* h = static_cast<TH1D*>(fdata->Get(Form("h_sub_jet_pt_calib_cent_all_%s", rs)));
      if (!h) {
        std::cerr << "Missing h_sub_jet_pt_calib_cent_all_" << rs << std::endl;
        fdata->Close();
        return;
      }
      h_data[r][0] = static_cast<TH1D*>(h->Clone(Form("h_data_reco_all_%s", rs)));
      h_data[r][0]->SetDirectory(nullptr);
    }
    for (int icent = 0; icent < nCentBins; ++icent) {
      TH1D* h = static_cast<TH1D*>(fdata->Get(Form("h_sub_jet_pt_calib_cent_%d_%s", icent, rs)));
      if (!h) {
        std::cerr << "Missing data histogram for cent " << icent << " " << rs << std::endl;
        fdata->Close();
        return;
      }
      h_data[r][icent + 1] = static_cast<TH1D*>(h->Clone(Form("h_data_reco_cent%d_%s", icent, rs)));
      h_data[r][icent + 1]->SetDirectory(nullptr);
    }
  }
  fdata->Close();

  TH1D* h_reco_total_full[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_total_full[kNR][kNSelections] = {{nullptr}};
  TH1D* h_reco_matched_full[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_matched_full[kNR][kNSelections] = {{nullptr}};
  TH1D* h_purity_full[kNR][kNSelections] = {{nullptr}};
  TH1D* h_efficiency_full[kNR][kNSelections] = {{nullptr}};
  TH2D* h_response_full[kNR][kNSelections] = {{nullptr}};
  TH1D* h_reco_total_sumw2_full[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_total_sumw2_full[kNR][kNSelections] = {{nullptr}};

  TH1D* h_reco_total_half_response[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_total_half_response[kNR][kNSelections] = {{nullptr}};
  TH1D* h_reco_matched_half_response[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_matched_half_response[kNR][kNSelections] = {{nullptr}};
  TH1D* h_purity_half_response[kNR][kNSelections] = {{nullptr}};
  TH1D* h_efficiency_half_response[kNR][kNSelections] = {{nullptr}};
  TH2D* h_response_half_response[kNR][kNSelections] = {{nullptr}};
  TH1D* h_reco_total_sumw2_half_response[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_total_sumw2_half_response[kNR][kNSelections] = {{nullptr}};

  TH1D* h_reco_total_half_test[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_total_half_test[kNR][kNSelections] = {{nullptr}};
  TH1D* h_reco_matched_half_test[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_matched_half_test[kNR][kNSelections] = {{nullptr}};
  TH1D* h_purity_half_test[kNR][kNSelections] = {{nullptr}};
  TH1D* h_efficiency_half_test[kNR][kNSelections] = {{nullptr}};
  TH2D* h_response_half_test[kNR][kNSelections] = {{nullptr}};
  TH1D* h_reco_total_sumw2_half_test[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_total_sumw2_half_test[kNR][kNSelections] = {{nullptr}};

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int icent = 0; icent < kNSelections; ++icent) {
      const std::string cent = cent_suffix(icent);

      h_reco_total_full[r][icent] = new TH1D(Form("h_reco_total%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];counts", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_truth_total_full[r][icent] = new TH1D(Form("h_truth_total%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
      h_reco_matched_full[r][icent] = new TH1D(Form("h_reco_matched%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];counts", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_truth_matched_full[r][icent] = new TH1D(Form("h_truth_matched%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
      h_purity_full[r][icent] = new TH1D(Form("h_purity%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];Purity", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_efficiency_full[r][icent] = new TH1D(Form("h_efficiency%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{truth} [GeV];Efficiency", n_ptbinjet_truth, ptbinjet_truth);
      h_response_full[r][icent] = new TH2D(Form("h_response%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];p_{T}^{truth} [GeV]",
                                           n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig, n_ptbinjet_truth, ptbinjet_truth);
      h_reco_total_sumw2_full[r][icent] = new TH1D(Form("h_reco_total_sumw2%s_nominal_%s", cent.c_str(), rs), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_truth_total_sumw2_full[r][icent] = new TH1D(Form("h_truth_total_sumw2%s_nominal_%s", cent.c_str(), rs), "", n_ptbinjet_truth, ptbinjet_truth);

      h_reco_total_half_response[r][icent] = new TH1D(Form("h_reco_total_half_response%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];counts", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_truth_total_half_response[r][icent] = new TH1D(Form("h_truth_total_half_response%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
      h_reco_matched_half_response[r][icent] = new TH1D(Form("h_reco_matched_half_response%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];counts", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_truth_matched_half_response[r][icent] = new TH1D(Form("h_truth_matched_half_response%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
      h_purity_half_response[r][icent] = new TH1D(Form("h_purity_half_response%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];Purity", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_efficiency_half_response[r][icent] = new TH1D(Form("h_efficiency_half_response%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{truth} [GeV];Efficiency", n_ptbinjet_truth, ptbinjet_truth);
      h_response_half_response[r][icent] = new TH2D(Form("h_response_half_response%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];p_{T}^{truth} [GeV]",
                                                    n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig, n_ptbinjet_truth, ptbinjet_truth);
      h_reco_total_sumw2_half_response[r][icent] = new TH1D(Form("h_reco_total_sumw2_half_response%s_nominal_%s", cent.c_str(), rs), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_truth_total_sumw2_half_response[r][icent] = new TH1D(Form("h_truth_total_sumw2_half_response%s_nominal_%s", cent.c_str(), rs), "", n_ptbinjet_truth, ptbinjet_truth);

      h_reco_total_half_test[r][icent] = new TH1D(Form("h_reco_total_half_test%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];counts", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_truth_total_half_test[r][icent] = new TH1D(Form("h_truth_total_half_test%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
      h_reco_matched_half_test[r][icent] = new TH1D(Form("h_reco_matched_half_test%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];counts", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_truth_matched_half_test[r][icent] = new TH1D(Form("h_truth_matched_half_test%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
      h_purity_half_test[r][icent] = new TH1D(Form("h_purity_half_test%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];Purity", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_efficiency_half_test[r][icent] = new TH1D(Form("h_efficiency_half_test%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{truth} [GeV];Efficiency", n_ptbinjet_truth, ptbinjet_truth);
      h_response_half_test[r][icent] = new TH2D(Form("h_response_half_test%s_nominal_%s", cent.c_str(), rs), ";p_{T}^{reco, calib} [GeV];p_{T}^{truth} [GeV]",
                                                n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig, n_ptbinjet_truth, ptbinjet_truth);
      h_reco_total_sumw2_half_test[r][icent] = new TH1D(Form("h_reco_total_sumw2_half_test%s_nominal_%s", cent.c_str(), rs), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_truth_total_sumw2_half_test[r][icent] = new TH1D(Form("h_truth_total_sumw2_half_test%s_nominal_%s", cent.c_str(), rs), "", n_ptbinjet_truth, ptbinjet_truth);

      h_reco_total_full[r][icent]->Sumw2();
      h_truth_total_full[r][icent]->Sumw2();
      h_reco_matched_full[r][icent]->Sumw2();
      h_truth_matched_full[r][icent]->Sumw2();
      h_purity_full[r][icent]->Sumw2();
      h_efficiency_full[r][icent]->Sumw2();
      h_response_full[r][icent]->Sumw2();
      h_reco_total_sumw2_full[r][icent]->Sumw2();
      h_truth_total_sumw2_full[r][icent]->Sumw2();

      h_reco_total_half_response[r][icent]->Sumw2();
      h_truth_total_half_response[r][icent]->Sumw2();
      h_reco_matched_half_response[r][icent]->Sumw2();
      h_truth_matched_half_response[r][icent]->Sumw2();
      h_purity_half_response[r][icent]->Sumw2();
      h_efficiency_half_response[r][icent]->Sumw2();
      h_response_half_response[r][icent]->Sumw2();
      h_reco_total_sumw2_half_response[r][icent]->Sumw2();
      h_truth_total_sumw2_half_response[r][icent]->Sumw2();

      h_reco_total_half_test[r][icent]->Sumw2();
      h_truth_total_half_test[r][icent]->Sumw2();
      h_reco_matched_half_test[r][icent]->Sumw2();
      h_truth_matched_half_test[r][icent]->Sumw2();
      h_purity_half_test[r][icent]->Sumw2();
      h_efficiency_half_test[r][icent]->Sumw2();
      h_response_half_test[r][icent]->Sumw2();
      h_reco_total_sumw2_half_test[r][icent]->Sumw2();
      h_truth_total_sumw2_half_test[r][icent]->Sumw2();
    }
  }

  struct NominalHistSet {
    TH1D* h_reco_total_full[kNR][kNSelections];
    TH1D* h_truth_total_full[kNR][kNSelections];
    TH1D* h_reco_matched_full[kNR][kNSelections];
    TH1D* h_truth_matched_full[kNR][kNSelections];
    TH1D* h_purity_full[kNR][kNSelections];
    TH1D* h_efficiency_full[kNR][kNSelections];
    TH2D* h_response_full[kNR][kNSelections];
    TH1D* h_reco_total_sumw2_full[kNR][kNSelections];
    TH1D* h_truth_total_sumw2_full[kNR][kNSelections];
    TH1D* h_reco_total_half_response[kNR][kNSelections];
    TH1D* h_truth_total_half_response[kNR][kNSelections];
    TH1D* h_reco_matched_half_response[kNR][kNSelections];
    TH1D* h_truth_matched_half_response[kNR][kNSelections];
    TH1D* h_purity_half_response[kNR][kNSelections];
    TH1D* h_efficiency_half_response[kNR][kNSelections];
    TH2D* h_response_half_response[kNR][kNSelections];
    TH1D* h_reco_total_sumw2_half_response[kNR][kNSelections];
    TH1D* h_truth_total_sumw2_half_response[kNR][kNSelections];
    TH1D* h_reco_total_half_test[kNR][kNSelections];
    TH1D* h_truth_total_half_test[kNR][kNSelections];
    TH1D* h_reco_matched_half_test[kNR][kNSelections];
    TH1D* h_truth_matched_half_test[kNR][kNSelections];
    TH1D* h_purity_half_test[kNR][kNSelections];
    TH1D* h_efficiency_half_test[kNR][kNSelections];
    TH2D* h_response_half_test[kNR][kNSelections];
    TH1D* h_reco_total_sumw2_half_test[kNR][kNSelections];
    TH1D* h_truth_total_sumw2_half_test[kNR][kNSelections];
  };

  auto make_hist_set = [&](const char* suffix) -> NominalHistSet {
    NominalHistSet hs{};
    for (int r = 0; r < kNR; ++r) {
      for (int icent = 0; icent < kNSelections; ++icent) {
        hs.h_reco_total_full[r][icent] = static_cast<TH1D*>(h_reco_total_full[r][icent]->Clone(Form("%s%s", h_reco_total_full[r][icent]->GetName(), suffix)));
        hs.h_truth_total_full[r][icent] = static_cast<TH1D*>(h_truth_total_full[r][icent]->Clone(Form("%s%s", h_truth_total_full[r][icent]->GetName(), suffix)));
        hs.h_reco_matched_full[r][icent] = static_cast<TH1D*>(h_reco_matched_full[r][icent]->Clone(Form("%s%s", h_reco_matched_full[r][icent]->GetName(), suffix)));
        hs.h_truth_matched_full[r][icent] = static_cast<TH1D*>(h_truth_matched_full[r][icent]->Clone(Form("%s%s", h_truth_matched_full[r][icent]->GetName(), suffix)));
        hs.h_purity_full[r][icent] = static_cast<TH1D*>(h_purity_full[r][icent]->Clone(Form("%s%s", h_purity_full[r][icent]->GetName(), suffix)));
        hs.h_efficiency_full[r][icent] = static_cast<TH1D*>(h_efficiency_full[r][icent]->Clone(Form("%s%s", h_efficiency_full[r][icent]->GetName(), suffix)));
        hs.h_response_full[r][icent] = static_cast<TH2D*>(h_response_full[r][icent]->Clone(Form("%s%s", h_response_full[r][icent]->GetName(), suffix)));
        hs.h_reco_total_sumw2_full[r][icent] = static_cast<TH1D*>(h_reco_total_sumw2_full[r][icent]->Clone(Form("%s%s", h_reco_total_sumw2_full[r][icent]->GetName(), suffix)));
        hs.h_truth_total_sumw2_full[r][icent] = static_cast<TH1D*>(h_truth_total_sumw2_full[r][icent]->Clone(Form("%s%s", h_truth_total_sumw2_full[r][icent]->GetName(), suffix)));
        hs.h_reco_total_half_response[r][icent] = static_cast<TH1D*>(h_reco_total_half_response[r][icent]->Clone(Form("%s%s", h_reco_total_half_response[r][icent]->GetName(), suffix)));
        hs.h_truth_total_half_response[r][icent] = static_cast<TH1D*>(h_truth_total_half_response[r][icent]->Clone(Form("%s%s", h_truth_total_half_response[r][icent]->GetName(), suffix)));
        hs.h_reco_matched_half_response[r][icent] = static_cast<TH1D*>(h_reco_matched_half_response[r][icent]->Clone(Form("%s%s", h_reco_matched_half_response[r][icent]->GetName(), suffix)));
        hs.h_truth_matched_half_response[r][icent] = static_cast<TH1D*>(h_truth_matched_half_response[r][icent]->Clone(Form("%s%s", h_truth_matched_half_response[r][icent]->GetName(), suffix)));
        hs.h_purity_half_response[r][icent] = static_cast<TH1D*>(h_purity_half_response[r][icent]->Clone(Form("%s%s", h_purity_half_response[r][icent]->GetName(), suffix)));
        hs.h_efficiency_half_response[r][icent] = static_cast<TH1D*>(h_efficiency_half_response[r][icent]->Clone(Form("%s%s", h_efficiency_half_response[r][icent]->GetName(), suffix)));
        hs.h_response_half_response[r][icent] = static_cast<TH2D*>(h_response_half_response[r][icent]->Clone(Form("%s%s", h_response_half_response[r][icent]->GetName(), suffix)));
        hs.h_reco_total_sumw2_half_response[r][icent] = static_cast<TH1D*>(h_reco_total_sumw2_half_response[r][icent]->Clone(Form("%s%s", h_reco_total_sumw2_half_response[r][icent]->GetName(), suffix)));
        hs.h_truth_total_sumw2_half_response[r][icent] = static_cast<TH1D*>(h_truth_total_sumw2_half_response[r][icent]->Clone(Form("%s%s", h_truth_total_sumw2_half_response[r][icent]->GetName(), suffix)));
        hs.h_reco_total_half_test[r][icent] = static_cast<TH1D*>(h_reco_total_half_test[r][icent]->Clone(Form("%s%s", h_reco_total_half_test[r][icent]->GetName(), suffix)));
        hs.h_truth_total_half_test[r][icent] = static_cast<TH1D*>(h_truth_total_half_test[r][icent]->Clone(Form("%s%s", h_truth_total_half_test[r][icent]->GetName(), suffix)));
        hs.h_reco_matched_half_test[r][icent] = static_cast<TH1D*>(h_reco_matched_half_test[r][icent]->Clone(Form("%s%s", h_reco_matched_half_test[r][icent]->GetName(), suffix)));
        hs.h_truth_matched_half_test[r][icent] = static_cast<TH1D*>(h_truth_matched_half_test[r][icent]->Clone(Form("%s%s", h_truth_matched_half_test[r][icent]->GetName(), suffix)));
        hs.h_purity_half_test[r][icent] = static_cast<TH1D*>(h_purity_half_test[r][icent]->Clone(Form("%s%s", h_purity_half_test[r][icent]->GetName(), suffix)));
        hs.h_efficiency_half_test[r][icent] = static_cast<TH1D*>(h_efficiency_half_test[r][icent]->Clone(Form("%s%s", h_efficiency_half_test[r][icent]->GetName(), suffix)));
        hs.h_response_half_test[r][icent] = static_cast<TH2D*>(h_response_half_test[r][icent]->Clone(Form("%s%s", h_response_half_test[r][icent]->GetName(), suffix)));
        hs.h_reco_total_sumw2_half_test[r][icent] = static_cast<TH1D*>(h_reco_total_sumw2_half_test[r][icent]->Clone(Form("%s%s", h_reco_total_sumw2_half_test[r][icent]->GetName(), suffix)));
        hs.h_truth_total_sumw2_half_test[r][icent] = static_cast<TH1D*>(h_truth_total_sumw2_half_test[r][icent]->Clone(Form("%s%s", h_truth_total_sumw2_half_test[r][icent]->GetName(), suffix)));
      }
    }
    return hs;
  };

  auto reset_hist_set = [&](NominalHistSet& hs) {
    for (int r = 0; r < kNR; ++r) {
      for (int icent = 0; icent < kNSelections; ++icent) {
        hs.h_reco_total_full[r][icent]->Reset();
        hs.h_truth_total_full[r][icent]->Reset();
        hs.h_reco_matched_full[r][icent]->Reset();
        hs.h_truth_matched_full[r][icent]->Reset();
        hs.h_purity_full[r][icent]->Reset();
        hs.h_efficiency_full[r][icent]->Reset();
        hs.h_response_full[r][icent]->Reset();
        hs.h_reco_total_sumw2_full[r][icent]->Reset();
        hs.h_truth_total_sumw2_full[r][icent]->Reset();
        hs.h_reco_total_half_response[r][icent]->Reset();
        hs.h_truth_total_half_response[r][icent]->Reset();
        hs.h_reco_matched_half_response[r][icent]->Reset();
        hs.h_truth_matched_half_response[r][icent]->Reset();
        hs.h_purity_half_response[r][icent]->Reset();
        hs.h_efficiency_half_response[r][icent]->Reset();
        hs.h_response_half_response[r][icent]->Reset();
        hs.h_reco_total_sumw2_half_response[r][icent]->Reset();
        hs.h_truth_total_sumw2_half_response[r][icent]->Reset();
        hs.h_reco_total_half_test[r][icent]->Reset();
        hs.h_truth_total_half_test[r][icent]->Reset();
        hs.h_reco_matched_half_test[r][icent]->Reset();
        hs.h_truth_matched_half_test[r][icent]->Reset();
        hs.h_purity_half_test[r][icent]->Reset();
        hs.h_efficiency_half_test[r][icent]->Reset();
        hs.h_response_half_test[r][icent]->Reset();
        hs.h_reco_total_sumw2_half_test[r][icent]->Reset();
        hs.h_truth_total_sumw2_half_test[r][icent]->Reset();
      }
    }
  };

  auto add_hist_set = [&](NominalHistSet& dest, const NominalHistSet& src) {
    for (int r = 0; r < kNR; ++r) {
      for (int icent = 0; icent < kNSelections; ++icent) {
        dest.h_reco_total_full[r][icent]->Add(src.h_reco_total_full[r][icent]);
        dest.h_truth_total_full[r][icent]->Add(src.h_truth_total_full[r][icent]);
        dest.h_reco_matched_full[r][icent]->Add(src.h_reco_matched_full[r][icent]);
        dest.h_truth_matched_full[r][icent]->Add(src.h_truth_matched_full[r][icent]);
        dest.h_response_full[r][icent]->Add(src.h_response_full[r][icent]);
        dest.h_reco_total_sumw2_full[r][icent]->Add(src.h_reco_total_sumw2_full[r][icent]);
        dest.h_truth_total_sumw2_full[r][icent]->Add(src.h_truth_total_sumw2_full[r][icent]);
        dest.h_reco_total_half_response[r][icent]->Add(src.h_reco_total_half_response[r][icent]);
        dest.h_truth_total_half_response[r][icent]->Add(src.h_truth_total_half_response[r][icent]);
        dest.h_reco_matched_half_response[r][icent]->Add(src.h_reco_matched_half_response[r][icent]);
        dest.h_truth_matched_half_response[r][icent]->Add(src.h_truth_matched_half_response[r][icent]);
        dest.h_response_half_response[r][icent]->Add(src.h_response_half_response[r][icent]);
        dest.h_reco_total_sumw2_half_response[r][icent]->Add(src.h_reco_total_sumw2_half_response[r][icent]);
        dest.h_truth_total_sumw2_half_response[r][icent]->Add(src.h_truth_total_sumw2_half_response[r][icent]);
        dest.h_reco_total_half_test[r][icent]->Add(src.h_reco_total_half_test[r][icent]);
        dest.h_truth_total_half_test[r][icent]->Add(src.h_truth_total_half_test[r][icent]);
        dest.h_reco_matched_half_test[r][icent]->Add(src.h_reco_matched_half_test[r][icent]);
        dest.h_truth_matched_half_test[r][icent]->Add(src.h_truth_matched_half_test[r][icent]);
        dest.h_response_half_test[r][icent]->Add(src.h_response_half_test[r][icent]);
        dest.h_reco_total_sumw2_half_test[r][icent]->Add(src.h_reco_total_sumw2_half_test[r][icent]);
        dest.h_truth_total_sumw2_half_test[r][icent]->Add(src.h_truth_total_sumw2_half_test[r][icent]);
      }
    }
  };

  auto write_hist_set = [&](TFile* fout_partial, const NominalHistSet& hs) {
    fout_partial->cd();
    for (int r = 0; r < kNR; ++r) {
      for (int icent = 0; icent < kNSelections; ++icent) {
        hs.h_reco_total_full[r][icent]->Write(h_reco_total_full[r][icent]->GetName());
        hs.h_truth_total_full[r][icent]->Write(h_truth_total_full[r][icent]->GetName());
        hs.h_reco_matched_full[r][icent]->Write(h_reco_matched_full[r][icent]->GetName());
        hs.h_truth_matched_full[r][icent]->Write(h_truth_matched_full[r][icent]->GetName());
        hs.h_purity_full[r][icent]->Write(h_purity_full[r][icent]->GetName());
        hs.h_efficiency_full[r][icent]->Write(h_efficiency_full[r][icent]->GetName());
        hs.h_response_full[r][icent]->Write(h_response_full[r][icent]->GetName());
        hs.h_reco_total_sumw2_full[r][icent]->Write(h_reco_total_sumw2_full[r][icent]->GetName());
        hs.h_truth_total_sumw2_full[r][icent]->Write(h_truth_total_sumw2_full[r][icent]->GetName());
        hs.h_reco_total_half_response[r][icent]->Write(h_reco_total_half_response[r][icent]->GetName());
        hs.h_truth_total_half_response[r][icent]->Write(h_truth_total_half_response[r][icent]->GetName());
        hs.h_reco_matched_half_response[r][icent]->Write(h_reco_matched_half_response[r][icent]->GetName());
        hs.h_truth_matched_half_response[r][icent]->Write(h_truth_matched_half_response[r][icent]->GetName());
        hs.h_purity_half_response[r][icent]->Write(h_purity_half_response[r][icent]->GetName());
        hs.h_efficiency_half_response[r][icent]->Write(h_efficiency_half_response[r][icent]->GetName());
        hs.h_response_half_response[r][icent]->Write(h_response_half_response[r][icent]->GetName());
        hs.h_reco_total_sumw2_half_response[r][icent]->Write(h_reco_total_sumw2_half_response[r][icent]->GetName());
        hs.h_truth_total_sumw2_half_response[r][icent]->Write(h_truth_total_sumw2_half_response[r][icent]->GetName());
        hs.h_reco_total_half_test[r][icent]->Write(h_reco_total_half_test[r][icent]->GetName());
        hs.h_truth_total_half_test[r][icent]->Write(h_truth_total_half_test[r][icent]->GetName());
        hs.h_reco_matched_half_test[r][icent]->Write(h_reco_matched_half_test[r][icent]->GetName());
        hs.h_truth_matched_half_test[r][icent]->Write(h_truth_matched_half_test[r][icent]->GetName());
        hs.h_purity_half_test[r][icent]->Write(h_purity_half_test[r][icent]->GetName());
        hs.h_efficiency_half_test[r][icent]->Write(h_efficiency_half_test[r][icent]->GetName());
        hs.h_response_half_test[r][icent]->Write(h_response_half_test[r][icent]->GetName());
        hs.h_reco_total_sumw2_half_test[r][icent]->Write(h_reco_total_sumw2_half_test[r][icent]->GetName());
        hs.h_truth_total_sumw2_half_test[r][icent]->Write(h_truth_total_sumw2_half_test[r][icent]->GetName());
      }
    }
  };

  auto read_hist_set = [&](TFile* fin_partial, NominalHistSet& hs) -> bool {
    for (int r = 0; r < kNR; ++r) {
      for (int icent = 0; icent < kNSelections; ++icent) {
        auto fetch_h1 = [&](TH1D*& target, const char* name) -> bool {
          TH1D* h = static_cast<TH1D*>(fin_partial->Get(name));
          if (!h) return false;
          target = static_cast<TH1D*>(h->Clone(Form("%s_read", name)));
          target->SetDirectory(nullptr);
          return true;
        };
        auto fetch_h2 = [&](TH2D*& target, const char* name) -> bool {
          TH2D* h = static_cast<TH2D*>(fin_partial->Get(name));
          if (!h) return false;
          target = static_cast<TH2D*>(h->Clone(Form("%s_read", name)));
          target->SetDirectory(nullptr);
          return true;
        };
        if (!(fetch_h1(hs.h_reco_total_full[r][icent], h_reco_total_full[r][icent]->GetName()) &&
              fetch_h1(hs.h_truth_total_full[r][icent], h_truth_total_full[r][icent]->GetName()) &&
              fetch_h1(hs.h_reco_matched_full[r][icent], h_reco_matched_full[r][icent]->GetName()) &&
              fetch_h1(hs.h_truth_matched_full[r][icent], h_truth_matched_full[r][icent]->GetName()) &&
              fetch_h1(hs.h_purity_full[r][icent], h_purity_full[r][icent]->GetName()) &&
              fetch_h1(hs.h_efficiency_full[r][icent], h_efficiency_full[r][icent]->GetName()) &&
              fetch_h2(hs.h_response_full[r][icent], h_response_full[r][icent]->GetName()) &&
              fetch_h1(hs.h_reco_total_sumw2_full[r][icent], h_reco_total_sumw2_full[r][icent]->GetName()) &&
              fetch_h1(hs.h_truth_total_sumw2_full[r][icent], h_truth_total_sumw2_full[r][icent]->GetName()) &&
              fetch_h1(hs.h_reco_total_half_response[r][icent], h_reco_total_half_response[r][icent]->GetName()) &&
              fetch_h1(hs.h_truth_total_half_response[r][icent], h_truth_total_half_response[r][icent]->GetName()) &&
              fetch_h1(hs.h_reco_matched_half_response[r][icent], h_reco_matched_half_response[r][icent]->GetName()) &&
              fetch_h1(hs.h_truth_matched_half_response[r][icent], h_truth_matched_half_response[r][icent]->GetName()) &&
              fetch_h1(hs.h_purity_half_response[r][icent], h_purity_half_response[r][icent]->GetName()) &&
              fetch_h1(hs.h_efficiency_half_response[r][icent], h_efficiency_half_response[r][icent]->GetName()) &&
              fetch_h2(hs.h_response_half_response[r][icent], h_response_half_response[r][icent]->GetName()) &&
              fetch_h1(hs.h_reco_total_sumw2_half_response[r][icent], h_reco_total_sumw2_half_response[r][icent]->GetName()) &&
              fetch_h1(hs.h_truth_total_sumw2_half_response[r][icent], h_truth_total_sumw2_half_response[r][icent]->GetName()) &&
              fetch_h1(hs.h_reco_total_half_test[r][icent], h_reco_total_half_test[r][icent]->GetName()) &&
              fetch_h1(hs.h_truth_total_half_test[r][icent], h_truth_total_half_test[r][icent]->GetName()) &&
              fetch_h1(hs.h_reco_matched_half_test[r][icent], h_reco_matched_half_test[r][icent]->GetName()) &&
              fetch_h1(hs.h_truth_matched_half_test[r][icent], h_truth_matched_half_test[r][icent]->GetName()) &&
              fetch_h1(hs.h_purity_half_test[r][icent], h_purity_half_test[r][icent]->GetName()) &&
              fetch_h1(hs.h_efficiency_half_test[r][icent], h_efficiency_half_test[r][icent]->GetName()) &&
              fetch_h2(hs.h_response_half_test[r][icent], h_response_half_test[r][icent]->GetName()) &&
              fetch_h1(hs.h_reco_total_sumw2_half_test[r][icent], h_reco_total_sumw2_half_test[r][icent]->GetName()) &&
              fetch_h1(hs.h_truth_total_sumw2_half_test[r][icent], h_truth_total_sumw2_half_test[r][icent]->GetName()))) {
          return false;
        }
      }
    }
    return true;
  };

  TH1D* h_jer[kNR] = {nullptr};
  for (int r = 0; r < kNR; ++r) {
    h_jer[r] = load_jer_lookup_r(kJetRSuffix[r], "../JER/jer_lookup.root");
    if (!h_jer[r]) {
      std::cerr << "makeunfolding: failed to load JER lookup for " << kJetRSuffix[r] << std::endl;
      return;
    }
  }

  auto run_range = [&](const Long64_t start, const Long64_t end,
                       NominalHistSet& hs) -> bool {
    TFile* fmc = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
    if (!fmc || fmc->IsZombie()) return false;
    TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
    if (!tree) {
      fmc->Close();
      return false;
    }
    Float_t jet_reco_e_local[kNR][kMaxJetTreeBranch] = {{0.}};
    Float_t jet_reco_pt_calib_smeared[kNR][kMaxJetTreeBranch] = {{0.}};
    tree->SetBranchStatus("*", 0);
    tree->SetBranchStatus("vz", 1);
    tree->SetBranchStatus("mbd_charge_sum", 1);
    tree->SetBranchStatus("centbin", 1);
    tree->SetBranchStatus("mbd_nhits_south", 1);
    tree->SetBranchStatus("mbd_nhits_north", 1);
    tree->SetBranchStatus("totalcalo_et", 1);
    tree->SetBranchStatus("weight", 1);
    tree->SetBranchStatus("isdijet", 1);
    for (int r = 0; r < kNR; ++r) {
      const char* rs = kJetRSuffix[r];
      tree->SetBranchStatus(Form("nJetsReco_%s", rs), 1);
      tree->SetBranchStatus(Form("jet_reco_%s_e", rs), 1);
      tree->SetBranchStatus(Form("jet_reco_%s_pt_calib", rs), 1);
      tree->SetBranchStatus(Form("jet_reco_%s_eta", rs), 1);
      tree->SetBranchStatus(Form("jet_reco_%s_phi", rs), 1);
      tree->SetBranchStatus(Form("nJetsTruth_%s", rs), 1);
      tree->SetBranchStatus(Form("jet_truth_%s_pt", rs), 1);
      tree->SetBranchStatus(Form("jet_truth_%s_eta", rs), 1);
      tree->SetBranchStatus(Form("jet_truth_%s_phi", rs), 1);
      if (applyEmcalFracCut || applyEmcalFracCutNoUpper) {
        tree->SetBranchStatus(Form("jetfrac_%s_emcal", rs), 1);
        tree->SetBranchAddress(Form("jetfrac_%s_emcal", rs), jetfrac_emcal[r]);
      }
    }

    tree->SetBranchAddress("vz", &vz);
    tree->SetBranchAddress("mbd_charge_sum", &mbd_charge_sum);
    tree->SetBranchAddress("centbin", &centbin);   // Int_t centbin from jettreesetup.h
    tree->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
    tree->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
    tree->SetBranchAddress("totalcalo_et", &totalcalo_et);
    tree->SetBranchAddress("weight", &weight);
    tree->SetBranchAddress("isdijet", isdijet);
    for (int r = 0; r < kNR; ++r) {
      const char* rs = kJetRSuffix[r];
      tree->SetBranchAddress(Form("nJetsReco_%s", rs),        &nJetsReco[r]);
      tree->SetBranchAddress(Form("jet_reco_%s_e", rs),        jet_reco_e_local[r]);
      tree->SetBranchAddress(Form("jet_reco_%s_pt_calib", rs), jet_reco_pt_calib[r]);
      tree->SetBranchAddress(Form("jet_reco_%s_eta", rs),      jet_reco_eta[r]);
      tree->SetBranchAddress(Form("jet_reco_%s_phi", rs),      jet_reco_phi[r]);
      tree->SetBranchAddress(Form("nJetsTruth_%s", rs),       &nJetsTruth[r]);
      tree->SetBranchAddress(Form("jet_truth_%s_pt", rs),      jet_truth_pt[r]);
      tree->SetBranchAddress(Form("jet_truth_%s_eta", rs),     jet_truth_eta[r]);
      tree->SetBranchAddress(Form("jet_truth_%s_phi", rs),     jet_truth_phi[r]);
    }

    for (Long64_t i = start; i < end; ++i) {
      tree->GetEntry(i);
      for (int r = 0; r < kNR; ++r) {
        jer_smear_event(nJetsReco[r], jet_reco_pt_calib[r], jet_reco_eta[r], jet_reco_phi[r],
                        nJetsTruth[r], jet_truth_pt[r], jet_truth_eta[r], jet_truth_phi[r],
                        h_jer[r], jet_reco_pt_calib_smeared[r]);
      }

      if (!PassAnalysisEventCut(vz,mbd_nhits_south,mbd_nhits_north,mbd_charge_sum)) continue;

      const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
      const double w_event = weight * w_calo
                             * get_hist_weight(h_vz_ratio, vz)
                             * get_hist_weight(h_mbd_ratio, centbin + 0.5);
      if (w_event <= 0.0) continue;

      const int centbin_mc = FindCentBinMC(centbin);
      std::vector<int> cats = {0};
      if (centbin_mc >= 0) cats.push_back(centbin_mc + 1);

      const bool use_half_response = (i % 2 == 0);

      for (int r = 0; r < kNR; ++r) {
        const bool IsDijet = isdijet[r];

        std::vector<int> reco_ok;
        reco_ok.reserve(nJetsReco[r]);
        for (int ireco = 0; ireco < nJetsReco[r]; ++ireco) {
          if(applyDijetCut && !IsDijet) continue;
          if(jet_reco_e_local[r][ireco] < 0) continue;
          if (std::abs(jet_reco_eta[r][ireco]) >= jet_eta_cut_r[r]) continue;
          if (jet_reco_pt_calib_smeared[r][ireco] < ptbinjet_calib_jettrig[0]) continue;
          if (jet_reco_pt_calib_smeared[r][ireco] >= ptbinjet_calib_jettrig[n_ptbinjet_jettrig_calib]) continue;
          if (applyEmcalFracCut && !PassJetEmcalMinFractionCut(jetfrac_emcal[r][ireco])) continue;
          if (applyEmcalFracCutNoUpper && !PassJetEmcalMinOnlyCut(jetfrac_emcal[r][ireco])) continue;
          reco_ok.push_back(ireco);
        }

        std::vector<int> truth_matchable;
        truth_matchable.reserve(nJetsTruth[r]);
        std::vector<int> truth_fiducial;
        truth_fiducial.reserve(nJetsTruth[r]);
        for (int itruth = 0; itruth < nJetsTruth[r]; ++itruth) {
          if (jet_truth_pt[r][itruth] < ptbinjet_truth[0]) continue;
          if (jet_truth_pt[r][itruth] >= ptbinjet_truth[n_ptbinjet_truth]) continue;
          truth_matchable.push_back(itruth);
          if (std::abs(jet_truth_eta[r][itruth]) >= jet_eta_cut_r[r]) continue;
          truth_fiducial.push_back(itruth);
        }

        std::vector<MatchPair> pairs;
        pairs.reserve(reco_ok.size() * truth_matchable.size());
        for (int ireco : reco_ok) {
          for (int itruth : truth_matchable) {
            double dphi = jet_reco_phi[r][ireco] - jet_truth_phi[r][itruth];
            while (dphi > M_PI) dphi -= 2.0 * M_PI;
            while (dphi < -M_PI) dphi += 2.0 * M_PI;
            const double deta = jet_reco_eta[r][ireco] - jet_truth_eta[r][itruth];
            const double dr = std::sqrt(dphi * dphi + deta * deta);
            if (dr >= kMatchDR) continue;
            pairs.push_back({ireco, itruth, static_cast<float>(dr)});
          }
        }
        std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b) { return a.dr < b.dr; });

        std::vector<bool> reco_used(nJetsReco[r], false);
        std::vector<bool> truth_used(nJetsTruth[r], false);
        std::vector<MatchPair> selected_pairs;
        selected_pairs.reserve(std::min(reco_ok.size(), truth_matchable.size()));
        std::vector<double> reco_truth_prior_weight[kNSelections];
        for (int icent = 0; icent < kNSelections; ++icent) {
          reco_truth_prior_weight[icent].assign(nJetsReco[r], 1.0);
        }

        for (const MatchPair& pair : pairs) {
          if (reco_used[pair.ireco] || truth_used[pair.itruth]) continue;
          reco_used[pair.ireco] = true;
          truth_used[pair.itruth] = true;
          selected_pairs.push_back(pair);
          for (int icent : cats) {
            reco_truth_prior_weight[icent][pair.ireco] = get_fit_weight(f_prior_weight[r][icent], jet_truth_pt[r][pair.itruth]);
          }
        }

        std::vector<MatchPair> aux_pairs;
        aux_pairs.reserve(reco_ok.size() * truth_matchable.size());
        for (int ireco : reco_ok) {
          if (reco_used[ireco]) continue;
          for (int itruth : truth_matchable) {
            if (truth_used[itruth]) continue;
            double dphi = jet_reco_phi[r][ireco] - jet_truth_phi[r][itruth];
            while (dphi > M_PI) dphi -= 2.0 * M_PI;
            while (dphi < -M_PI) dphi += 2.0 * M_PI;
            const double deta = jet_reco_eta[r][ireco] - jet_truth_eta[r][itruth];
            const double dr = std::sqrt(dphi * dphi + deta * deta);
            if (dr >= kMatchDR) continue;
            aux_pairs.push_back({ireco, itruth, static_cast<float>(dr)});
          }
        }
        std::sort(aux_pairs.begin(), aux_pairs.end(), [](const MatchPair& a, const MatchPair& b) { return a.dr < b.dr; });

        std::vector<bool> reco_aux_used(nJetsReco[r], false);
        std::vector<bool> truth_aux_used = truth_used;
        for (const MatchPair& pair : aux_pairs) {
          if (reco_used[pair.ireco] || reco_aux_used[pair.ireco] || truth_aux_used[pair.itruth]) continue;
          reco_aux_used[pair.ireco] = true;
          truth_aux_used[pair.itruth] = true;
          for (int icent : cats) {
            reco_truth_prior_weight[icent][pair.ireco] = get_fit_weight(f_prior_weight[r][icent], jet_truth_pt[r][pair.itruth]);
          }
        }

        std::vector<bool> reco_fiducial_matched(nJetsReco[r], false);
        std::vector<bool> truth_fiducial_matched(nJetsTruth[r], false);
        for (const MatchPair& pair : selected_pairs) {
          if (std::abs(jet_truth_eta[r][pair.itruth]) >= jet_eta_cut_r[r]) continue;
          reco_fiducial_matched[pair.ireco] = true;
          truth_fiducial_matched[pair.itruth] = true;

          const double reco_pt = jet_reco_pt_calib_smeared[r][pair.ireco];
          const double truth_pt = jet_truth_pt[r][pair.itruth];

          for (int icent : cats) {
            const double w_prior = get_fit_weight(f_prior_weight[r][icent], truth_pt);
            const double w = w_event * w_prior;

            const double w_reco = apply_reco_pt_reweight ? get_fit_weight(f_pt_ratio[r][icent], reco_pt) : 1.0;
            const double w_r    = w_event * w_reco * reco_truth_prior_weight[icent][pair.ireco];
            const double w_resp = w * w_reco;

            hs.h_reco_total_full[r][icent]->Fill(reco_pt, w_r);
            hs.h_reco_total_sumw2_full[r][icent]->Fill(reco_pt, w_r * w_r);
            hs.h_reco_matched_full[r][icent]->Fill(reco_pt, w_r);
            hs.h_response_full[r][icent]->Fill(reco_pt, truth_pt, w_resp);
            hs.h_truth_total_full[r][icent]->Fill(truth_pt, w);
            hs.h_truth_total_sumw2_full[r][icent]->Fill(truth_pt, w * w);
            hs.h_truth_matched_full[r][icent]->Fill(truth_pt, w);

            if (use_half_response) {
              hs.h_reco_total_half_response[r][icent]->Fill(reco_pt, w_r);
              hs.h_reco_total_sumw2_half_response[r][icent]->Fill(reco_pt, w_r * w_r);
              hs.h_reco_matched_half_response[r][icent]->Fill(reco_pt, w_r);
              hs.h_response_half_response[r][icent]->Fill(reco_pt, truth_pt, w_resp);
              hs.h_truth_total_half_response[r][icent]->Fill(truth_pt, w);
              hs.h_truth_total_sumw2_half_response[r][icent]->Fill(truth_pt, w * w);
              hs.h_truth_matched_half_response[r][icent]->Fill(truth_pt, w);
            } else {
              hs.h_reco_total_half_test[r][icent]->Fill(reco_pt, w_r);
              hs.h_reco_total_sumw2_half_test[r][icent]->Fill(reco_pt, w_r * w_r);
              hs.h_reco_matched_half_test[r][icent]->Fill(reco_pt, w_r);
              hs.h_response_half_test[r][icent]->Fill(reco_pt, truth_pt, w_resp);
              hs.h_truth_total_half_test[r][icent]->Fill(truth_pt, w);
              hs.h_truth_total_sumw2_half_test[r][icent]->Fill(truth_pt, w * w);
              hs.h_truth_matched_half_test[r][icent]->Fill(truth_pt, w);
            }
          }
        }

        for (int ireco : reco_ok) {
          if (reco_fiducial_matched[ireco]) continue;
          const double reco_pt = jet_reco_pt_calib_smeared[r][ireco];
          for (int icent : cats) {
            const double w_reco = apply_reco_pt_reweight ? get_fit_weight(f_pt_ratio[r][icent], reco_pt) : 1.0;
            const double w_r    = w_event * w_reco * reco_truth_prior_weight[icent][ireco];
            hs.h_reco_total_full[r][icent]->Fill(reco_pt, w_r);
            hs.h_reco_total_sumw2_full[r][icent]->Fill(reco_pt, w_r * w_r);
            if (use_half_response) {
              hs.h_reco_total_half_response[r][icent]->Fill(reco_pt, w_r);
              hs.h_reco_total_sumw2_half_response[r][icent]->Fill(reco_pt, w_r * w_r);
            } else {
              hs.h_reco_total_half_test[r][icent]->Fill(reco_pt, w_r);
              hs.h_reco_total_sumw2_half_test[r][icent]->Fill(reco_pt, w_r * w_r);
            }
          }
        }

        for (int itruth : truth_fiducial) {
          if (truth_fiducial_matched[itruth]) continue;
          const double truth_pt = jet_truth_pt[r][itruth];
          for (int icent : cats) {
            const double w_prior = get_fit_weight(f_prior_weight[r][icent], truth_pt);
            const double w = w_event * w_prior;
            hs.h_truth_total_full[r][icent]->Fill(truth_pt, w);
            hs.h_truth_total_sumw2_full[r][icent]->Fill(truth_pt, w * w);
            if (use_half_response) {
              hs.h_truth_total_half_response[r][icent]->Fill(truth_pt, w);
              hs.h_truth_total_sumw2_half_response[r][icent]->Fill(truth_pt, w * w);
            } else {
              hs.h_truth_total_half_test[r][icent]->Fill(truth_pt, w);
              hs.h_truth_total_sumw2_half_test[r][icent]->Fill(truth_pt, w * w);
            }
          }
        }
      }
    }
    fmc->Close();
    return true;
  };

  NominalHistSet merged{};
  for (int r = 0; r < kNR; ++r) {
    for (int icent = 0; icent < kNSelections; ++icent) {
      merged.h_reco_total_full[r][icent] = h_reco_total_full[r][icent];
      merged.h_truth_total_full[r][icent] = h_truth_total_full[r][icent];
      merged.h_reco_matched_full[r][icent] = h_reco_matched_full[r][icent];
      merged.h_truth_matched_full[r][icent] = h_truth_matched_full[r][icent];
      merged.h_purity_full[r][icent] = h_purity_full[r][icent];
      merged.h_efficiency_full[r][icent] = h_efficiency_full[r][icent];
      merged.h_response_full[r][icent] = h_response_full[r][icent];
      merged.h_reco_total_sumw2_full[r][icent] = h_reco_total_sumw2_full[r][icent];
      merged.h_truth_total_sumw2_full[r][icent] = h_truth_total_sumw2_full[r][icent];
      merged.h_reco_total_half_response[r][icent] = h_reco_total_half_response[r][icent];
      merged.h_truth_total_half_response[r][icent] = h_truth_total_half_response[r][icent];
      merged.h_reco_matched_half_response[r][icent] = h_reco_matched_half_response[r][icent];
      merged.h_truth_matched_half_response[r][icent] = h_truth_matched_half_response[r][icent];
      merged.h_purity_half_response[r][icent] = h_purity_half_response[r][icent];
      merged.h_efficiency_half_response[r][icent] = h_efficiency_half_response[r][icent];
      merged.h_response_half_response[r][icent] = h_response_half_response[r][icent];
      merged.h_reco_total_sumw2_half_response[r][icent] = h_reco_total_sumw2_half_response[r][icent];
      merged.h_truth_total_sumw2_half_response[r][icent] = h_truth_total_sumw2_half_response[r][icent];
      merged.h_reco_total_half_test[r][icent] = h_reco_total_half_test[r][icent];
      merged.h_truth_total_half_test[r][icent] = h_truth_total_half_test[r][icent];
      merged.h_reco_matched_half_test[r][icent] = h_reco_matched_half_test[r][icent];
      merged.h_truth_matched_half_test[r][icent] = h_truth_matched_half_test[r][icent];
      merged.h_purity_half_test[r][icent] = h_purity_half_test[r][icent];
      merged.h_efficiency_half_test[r][icent] = h_efficiency_half_test[r][icent];
      merged.h_response_half_test[r][icent] = h_response_half_test[r][icent];
      merged.h_reco_total_sumw2_half_test[r][icent] = h_reco_total_sumw2_half_test[r][icent];
      merged.h_truth_total_sumw2_half_test[r][icent] = h_truth_total_sumw2_half_test[r][icent];
    }
  }

  TFile* fmc_scan = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
  if (!fmc_scan || fmc_scan->IsZombie()) {
    std::cerr << "Failed to open ../TTrees/MC/outree_skimjet_inclusive_merged.root" << std::endl;
    return;
  }
  TTree* tree_scan = static_cast<TTree*>(fmc_scan->Get("tree"));
  if (!tree_scan) {
    std::cerr << "Failed to get tree" << std::endl;
    fmc_scan->Close();
    return;
  }
  const Long64_t nentries = tree_scan->GetEntries();

  if (nworkers < 1) nworkers = 1;
  if (nworkers > nentries && nentries > 0) nworkers = static_cast<int>(nentries);

  if (nworkers == 1 || nentries == 0) {
    fmc_scan->Close();
    if (!run_range(0, nentries, merged)) {
      std::cerr << "Serial nominal unfolding failed" << std::endl;
      return;
    }
  } else {
    std::vector<Long64_t> starts(nworkers, 0);
    std::vector<Long64_t> ends(nworkers, 0);
    for (int iw = 0; iw < nworkers; ++iw) {
      starts[iw] = (nentries * iw) / nworkers;
      ends[iw] = (nentries * (iw + 1)) / nworkers;
    }
    fmc_scan->Close();

    std::vector<pid_t> pids;
    std::vector<std::string> partial_files;
    for (int iw = 0; iw < nworkers; ++iw) {
      const std::string partial = Form("parallel_tmp_unfolding_output%s_worker%d.root",
        UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), iw);
      partial_files.push_back(partial);
      const pid_t pid = fork();
      if (pid < 0) {
        std::cerr << "fork() failed for worker " << iw << std::endl;
        return;
      }
      if (pid == 0) {
        NominalHistSet worker = make_hist_set(Form("_worker%d", iw));
        reset_hist_set(worker);
        const bool ok = run_range(starts[iw], ends[iw], worker);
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
      std::cerr << "Parallel nominal unfolding worker failure" << std::endl;
      return;
    }

    for (const std::string& partial : partial_files) {
      TFile* fpart = TFile::Open(partial.c_str(), "READ");
      if (!fpart || fpart->IsZombie()) {
        std::cerr << "Failed to open partial file " << partial << std::endl;
        return;
      }
      NominalHistSet worker_read{};
      if (!read_hist_set(fpart, worker_read)) {
        std::cerr << "Failed to read partial histograms from " << partial << std::endl;
        fpart->Close();
        return;
      }
      fpart->Close();
      add_hist_set(merged, worker_read);
      std::remove(partial.c_str());
    }
  }

  for (int r = 0; r < kNR; ++r) {
    for (int icent = 0; icent < kNSelections; ++icent) {
      for (int ib = 1; ib <= h_reco_total_full[r][icent]->GetNbinsX(); ++ib) {
        const double total = h_reco_total_full[r][icent]->GetBinContent(ib);
        const double matched = h_reco_matched_full[r][icent]->GetBinContent(ib);
        double purity = 0.0;
        double purity_err = 0.0;
        if (total > 0.0) {
          purity = matched / total;
          const double sumw2 = h_reco_total_sumw2_full[r][icent]->GetBinContent(ib);
          if (sumw2 > 0.0) {
            const double neff = total * total / sumw2;
            purity_err = std::sqrt(std::max(0.0, purity * (1.0 - purity) / neff));
          }
        }
        h_purity_full[r][icent]->SetBinContent(ib, purity);
        h_purity_full[r][icent]->SetBinError(ib, purity_err);

        const double total_half_response = h_reco_total_half_response[r][icent]->GetBinContent(ib);
        const double matched_half_response = h_reco_matched_half_response[r][icent]->GetBinContent(ib);
        double purity_half_response = 0.0;
        double purity_err_half_response = 0.0;
        if (total_half_response > 0.0) {
          purity_half_response = matched_half_response / total_half_response;
          const double sumw2 = h_reco_total_sumw2_half_response[r][icent]->GetBinContent(ib);
          if (sumw2 > 0.0) {
            const double neff = total_half_response * total_half_response / sumw2;
            purity_err_half_response = std::sqrt(std::max(0.0, purity_half_response * (1.0 - purity_half_response) / neff));
          }
        }
        h_purity_half_response[r][icent]->SetBinContent(ib, purity_half_response);
        h_purity_half_response[r][icent]->SetBinError(ib, purity_err_half_response);

        const double total_half_test = h_reco_total_half_test[r][icent]->GetBinContent(ib);
        const double matched_half_test = h_reco_matched_half_test[r][icent]->GetBinContent(ib);
        double purity_half_test = 0.0;
        double purity_err_half_test = 0.0;
        if (total_half_test > 0.0) {
          purity_half_test = matched_half_test / total_half_test;
          const double sumw2 = h_reco_total_sumw2_half_test[r][icent]->GetBinContent(ib);
          if (sumw2 > 0.0) {
            const double neff = total_half_test * total_half_test / sumw2;
            purity_err_half_test = std::sqrt(std::max(0.0, purity_half_test * (1.0 - purity_half_test) / neff));
          }
        }
        h_purity_half_test[r][icent]->SetBinContent(ib, purity_half_test);
        h_purity_half_test[r][icent]->SetBinError(ib, purity_err_half_test);
      }

      for (int ib = 1; ib <= h_truth_total_full[r][icent]->GetNbinsX(); ++ib) {
        const double total = h_truth_total_full[r][icent]->GetBinContent(ib);
        const double matched = h_truth_matched_full[r][icent]->GetBinContent(ib);
        double efficiency = 0.0;
        double efficiency_err = 0.0;
        if (total > 0.0) {
          efficiency = matched / total;
          const double sumw2 = h_truth_total_sumw2_full[r][icent]->GetBinContent(ib);
          if (sumw2 > 0.0) {
            const double neff = total * total / sumw2;
            efficiency_err = std::sqrt(std::max(0.0, efficiency * (1.0 - efficiency) / neff));
          }
        }
        h_efficiency_full[r][icent]->SetBinContent(ib, efficiency);
        h_efficiency_full[r][icent]->SetBinError(ib, efficiency_err);

        const double total_half_response = h_truth_total_half_response[r][icent]->GetBinContent(ib);
        const double matched_half_response = h_truth_matched_half_response[r][icent]->GetBinContent(ib);
        double efficiency_half_response = 0.0;
        double efficiency_err_half_response = 0.0;
        if (total_half_response > 0.0) {
          efficiency_half_response = matched_half_response / total_half_response;
          const double sumw2 = h_truth_total_sumw2_half_response[r][icent]->GetBinContent(ib);
          if (sumw2 > 0.0) {
            const double neff = total_half_response * total_half_response / sumw2;
            efficiency_err_half_response = std::sqrt(std::max(0.0, efficiency_half_response * (1.0 - efficiency_half_response) / neff));
          }
        }
        h_efficiency_half_response[r][icent]->SetBinContent(ib, efficiency_half_response);
        h_efficiency_half_response[r][icent]->SetBinError(ib, efficiency_err_half_response);

        const double total_half_test = h_truth_total_half_test[r][icent]->GetBinContent(ib);
        const double matched_half_test = h_truth_matched_half_test[r][icent]->GetBinContent(ib);
        double efficiency_half_test = 0.0;
        double efficiency_err_half_test = 0.0;
        if (total_half_test > 0.0) {
          efficiency_half_test = matched_half_test / total_half_test;
          const double sumw2 = h_truth_total_sumw2_half_test[r][icent]->GetBinContent(ib);
          if (sumw2 > 0.0) {
            const double neff = total_half_test * total_half_test / sumw2;
            efficiency_err_half_test = std::sqrt(std::max(0.0, efficiency_half_test * (1.0 - efficiency_half_test) / neff));
          }
        }
        h_efficiency_half_test[r][icent]->SetBinContent(ib, efficiency_half_test);
        h_efficiency_half_test[r][icent]->SetBinError(ib, efficiency_err_half_test);
      }
    }
  }

  TFile* fout = TFile::Open(UnfoldingWorkflow::option_root("unfolding_output", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create tagged nominal unfolding output" << std::endl;
    return;
  }

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int icent = 0; icent < kNSelections; ++icent) {
      h_data[r][icent]->Write(Form("h_data_reco_%s_%s", centrality_label(icent), rs));

      h_reco_total_full[r][icent]->Write();
      h_truth_total_full[r][icent]->Write();
      h_reco_matched_full[r][icent]->Write();
      h_truth_matched_full[r][icent]->Write();
      h_purity_full[r][icent]->Write();
      h_efficiency_full[r][icent]->Write();
      h_response_full[r][icent]->Write();
      h_reco_total_sumw2_full[r][icent]->Write();
      h_truth_total_sumw2_full[r][icent]->Write();

      h_reco_total_half_response[r][icent]->Write();
      h_truth_total_half_response[r][icent]->Write();
      h_reco_matched_half_response[r][icent]->Write();
      h_truth_matched_half_response[r][icent]->Write();
      h_purity_half_response[r][icent]->Write();
      h_efficiency_half_response[r][icent]->Write();
      h_response_half_response[r][icent]->Write();
      h_reco_total_sumw2_half_response[r][icent]->Write();
      h_truth_total_sumw2_half_response[r][icent]->Write();

      h_reco_total_half_test[r][icent]->Write();
      h_truth_total_half_test[r][icent]->Write();
      h_reco_matched_half_test[r][icent]->Write();
      h_truth_matched_half_test[r][icent]->Write();
      h_purity_half_test[r][icent]->Write();
      h_efficiency_half_test[r][icent]->Write();
      h_response_half_test[r][icent]->Write();
      h_reco_total_sumw2_half_test[r][icent]->Write();
      h_truth_total_sumw2_half_test[r][icent]->Write();

      RooUnfoldResponse response_full(h_reco_matched_full[r][icent], h_truth_matched_full[r][icent], h_response_full[r][icent]);
      response_full.Write(Form("response%s_nominal_%s", cent_suffix(icent).c_str(), rs));

      RooUnfoldResponse response_half(h_reco_matched_half_response[r][icent], h_truth_matched_half_response[r][icent], h_response_half_response[r][icent]);
      response_half.Write(Form("response_half_response%s_nominal_%s", cent_suffix(icent).c_str(), rs));
    }
  }

  fout->Close();
}
