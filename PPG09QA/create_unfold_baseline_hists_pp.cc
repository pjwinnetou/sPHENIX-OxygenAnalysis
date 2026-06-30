#include <cmath>
#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

namespace {
  void zero_errors_bl_pp(TH1D* h) {
    if (!h) return;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) h->SetBinError(ib, 0.0);
  }

  bool find_fit_range_pp(TH1D* h, double& xmin, double& xmax) {
    int first = -1, last = -1;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double v = h->GetBinContent(ib);
      if (v > 0.0 && std::isfinite(v)) {
        if (first < 0) first = ib;
        last = ib;
      }
    }
    if (first < 0 || last < 0 || first >= last) return false;
    xmin = h->GetXaxis()->GetBinLowEdge(first);
    xmax = h->GetXaxis()->GetBinUpEdge(last);
    return xmax > xmin;
  }
}

void create_unfold_baseline_hists_pp(bool apply_reco_pt_reweight = false,
                                     bool apply_reco_emfrac_cut = false,
                                     int baseline_prior_iter = 3)
{
  const std::string fin_name  = UnfoldingWorkflowPP::option_root("unfolding_baseline", apply_reco_pt_reweight, apply_reco_emfrac_cut);
  const std::string fout_name = UnfoldingWorkflowPP::option_root("unfold_iter_baseline", apply_reco_pt_reweight, apply_reco_emfrac_cut);
  const std::string fprior_name = UnfoldingWorkflowPP::option_root("baseline_prior_weights", apply_reco_pt_reweight, apply_reco_emfrac_cut);

  TFile* fin = TFile::Open(fin_name.c_str(), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open " << fin_name << std::endl;
    return;
  }

  TFile* fout = TFile::Open(fout_name.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Cannot create " << fout_name << std::endl;
    fin->Close();
    return;
  }

  TParameter<int>("baseline_prior_iter", baseline_prior_iter).Write();

  // Load inputs
  RooUnfoldResponse* response      = static_cast<RooUnfoldResponse*>(fin->Get("response_baseline"));
  TH1D* h_data                     = static_cast<TH1D*>(fin->Get("h_data_reco_all"));
  TH1D* h_reco_full                = static_cast<TH1D*>(fin->Get("h_reco_total_baseline"));
  TH1D* h_truth_total              = static_cast<TH1D*>(fin->Get("h_truth_total_baseline"));
  TH1D* h_purity                   = static_cast<TH1D*>(fin->Get("h_purity_baseline"));
  TH1D* h_efficiency               = static_cast<TH1D*>(fin->Get("h_efficiency_baseline"));

  RooUnfoldResponse* response_half = static_cast<RooUnfoldResponse*>(fin->Get("response_half_response_baseline"));
  TH1D* h_reco_half                = static_cast<TH1D*>(fin->Get("h_reco_total_half_test_baseline"));
  TH1D* h_truth_half               = static_cast<TH1D*>(fin->Get("h_truth_total_half_test_baseline"));
  TH1D* h_purity_half              = static_cast<TH1D*>(fin->Get("h_purity_half_response_baseline"));
  TH1D* h_efficiency_half          = static_cast<TH1D*>(fin->Get("h_efficiency_half_response_baseline"));

  if (!response || !h_data || !h_reco_full || !h_truth_total || !h_purity || !h_efficiency ||
      !response_half || !h_reco_half || !h_truth_half || !h_purity_half || !h_efficiency_half) {
    std::cerr << "Missing baseline unfolding inputs" << std::endl;
    fout->Close();
    fin->Close();
    return;
  }

  TH1D* h_purity_corr = static_cast<TH1D*>(h_purity->Clone("h_purity_for_corr_all_baseline"));
  TH1D* h_eff_corr    = static_cast<TH1D*>(h_efficiency->Clone("h_efficiency_for_corr_all_baseline"));
  h_purity_corr->SetDirectory(nullptr);
  h_eff_corr->SetDirectory(nullptr);
  zero_errors_bl_pp(h_purity_corr);
  zero_errors_bl_pp(h_eff_corr);

	  // --- Data ---
	  TH1D* h_data_raw = static_cast<TH1D*>(h_data->Clone("h_data_reco_raw_all_baseline"));
	  TH1D* h_data_pc  = static_cast<TH1D*>(h_data->Clone("h_data_reco_puritycorr_all_baseline"));
	  h_data_pc->Multiply(h_purity_corr);
	  h_data_raw->SetDirectory(nullptr);
	  h_data_pc->SetDirectory(nullptr);
	  fout->cd();
	  h_data_raw->Write();
	  h_data_pc->Write();

	  RooUnfoldBayes unfold(response, h_data_pc, baseline_prior_iter);
	  TH1D* h_stage = static_cast<TH1D*>(unfold.Hunfold());
	  h_stage->SetName("h_data_unfold_stage_all_baseline_iter1");
	  h_stage->SetDirectory(nullptr);
	  h_stage->Write();

	  TH1D* h_final = static_cast<TH1D*>(h_stage->Clone("h_data_unfold_final_all_baseline_iter1"));
	  h_final->Divide(h_eff_corr);
	  h_final->SetDirectory(nullptr);
	  h_final->Write();

	  TH1D* h_ratio = static_cast<TH1D*>(h_final->Clone("h_data_unfold_final_ratio_all_baseline_iter1"));
	  h_ratio->Divide(h_truth_total);
	  h_ratio->SetDirectory(nullptr);
	  h_ratio->Write();

  // --- Full MC reco (closure) ---
	  TH1D* h_full_pc = static_cast<TH1D*>(h_reco_full->Clone("h_full_reco_puritycorr_all_baseline"));
	  h_full_pc->Multiply(h_purity_corr);
	  TH1D* h_full_raw = static_cast<TH1D*>(h_reco_full->Clone("h_full_reco_raw_all_baseline"));
	  h_full_raw->SetDirectory(nullptr);
	  h_full_pc->SetDirectory(nullptr);
	  h_full_raw->Write();
	  h_full_pc->Write();

	  RooUnfoldBayes unfold_full(response, h_full_pc, baseline_prior_iter);
	  TH1D* h_stage_full = static_cast<TH1D*>(unfold_full.Hunfold());
	  h_stage_full->SetName("h_full_unfold_stage_all_baseline_iter1");
	  h_stage_full->SetDirectory(nullptr);
	  h_stage_full->Write();

	  TH1D* h_final_full = static_cast<TH1D*>(h_stage_full->Clone("h_full_unfold_final_all_baseline_iter1"));
	  h_final_full->Divide(h_eff_corr);
	  h_final_full->SetDirectory(nullptr);
	  h_final_full->Write();

	  TH1D* h_ratio_full = static_cast<TH1D*>(h_final_full->Clone("h_full_unfold_final_ratio_all_baseline_iter1"));
	  h_ratio_full->Divide(h_truth_total);
	  h_ratio_full->SetDirectory(nullptr);
	  h_ratio_full->Write();

  // --- Half MC (closure with half-test set) ---
  TH1D* h_purity_half_corr = static_cast<TH1D*>(h_purity_half->Clone("h_purity_half_for_corr_all_baseline"));
  TH1D* h_eff_half_corr    = static_cast<TH1D*>(h_efficiency_half->Clone("h_efficiency_half_for_corr_all_baseline"));
  h_purity_half_corr->SetDirectory(nullptr);
  h_eff_half_corr->SetDirectory(nullptr);
  zero_errors_bl_pp(h_purity_half_corr);
  zero_errors_bl_pp(h_eff_half_corr);

	  TH1D* h_half_pc  = static_cast<TH1D*>(h_reco_half->Clone("h_half_reco_puritycorr_all_baseline"));
	  h_half_pc->Multiply(h_purity_half_corr);
	  TH1D* h_half_raw = static_cast<TH1D*>(h_reco_half->Clone("h_half_reco_raw_all_baseline"));
	  h_half_raw->SetDirectory(nullptr);
	  h_half_pc->SetDirectory(nullptr);
	  h_half_raw->Write();
	  h_half_pc->Write();

	  RooUnfoldBayes unfold_half(response_half, h_half_pc, baseline_prior_iter);
	  TH1D* h_stage_half = static_cast<TH1D*>(unfold_half.Hunfold());
	  h_stage_half->SetName("h_half_unfold_stage_all_baseline_iter1");
	  h_stage_half->SetDirectory(nullptr);
	  h_stage_half->Write();

	  TH1D* h_final_half = static_cast<TH1D*>(h_stage_half->Clone("h_half_unfold_final_all_baseline_iter1"));
	  h_final_half->Divide(h_eff_half_corr);
	  h_final_half->SetDirectory(nullptr);
	  h_final_half->Write();

	  TH1D* h_ratio_half = static_cast<TH1D*>(h_final_half->Clone("h_half_unfold_final_ratio_all_baseline_iter1"));
	  h_ratio_half->Divide(h_truth_half);
	  h_ratio_half->SetDirectory(nullptr);
	  h_ratio_half->Write();

  fout->Close();

  // --- Prior weight file ---
  // Normalize both data-unfolded and MC truth, take ratio
  TH1D* h_truth_norm  = static_cast<TH1D*>(h_truth_total->Clone("h_truth_norm_all_bl"));
  TH1D* h_unfold_norm = static_cast<TH1D*>(h_final->Clone("h_unfold_norm_all_bl"));
  h_truth_norm->SetDirectory(nullptr);
  h_unfold_norm->SetDirectory(nullptr);
  {
    const double ti = h_truth_norm->Integral();
    const double ui = h_unfold_norm->Integral();
    if (ti > 0.0) h_truth_norm->Scale(1.0 / ti);
    if (ui > 0.0) h_unfold_norm->Scale(1.0 / ui);
  }

  TH1D* h_prior_weight = static_cast<TH1D*>(h_unfold_norm->Clone("h_prior_weight_all"));
  h_prior_weight->SetDirectory(nullptr);
  h_prior_weight->Divide(h_truth_norm);

  TFile* fprior = TFile::Open(fprior_name.c_str(), "RECREATE");
  if (!fprior || fprior->IsZombie()) {
    std::cerr << "Cannot create " << fprior_name << std::endl;
    fin->Close();
    return;
  }

  h_prior_weight->Write("h_prior_weight_all");

  // Fit generalized logistic (Fermi-Dirac): [0] + [1] / (1 + exp([3]*(x-[2])))^[4]
  double fit_xmin = 0.0, fit_xmax = 0.0;
  if (find_fit_range_pp(h_prior_weight, fit_xmin, fit_xmax)) {
    TF1* f_prior = new TF1("f_prior_weight_all_sigmoid",
                           "[0] + [1] / TMath::Power(1.0 + TMath::Exp([3] * (x - [2])), [4])",
                           fit_xmin, fit_xmax);
    f_prior->SetParameters(0.50, 0.80, 30.0, 0.3, 0.1);
    f_prior->SetParLimits(0, 0.0, 0.8);
    f_prior->SetParLimits(1, 0.0, 3.0);
    f_prior->SetParLimits(2, 0.0, 100.0);
    f_prior->SetParLimits(3, 0.0, 4.0);
    f_prior->SetParLimits(4, 0.0, 8.0);
    f_prior->SetLineColor(kBlue + 1);
    f_prior->SetLineWidth(2);
    h_prior_weight->Fit(f_prior, "QR0");
    f_prior->Write("f_prior_weight_all_sigmoid");
    delete f_prior;
  }

  fprior->Close();
  fin->Close();

  delete h_truth_norm;
  delete h_unfold_norm;
  delete h_prior_weight;
  delete h_purity_corr;
  delete h_eff_corr;
  delete h_purity_half_corr;
  delete h_eff_half_corr;

  std::cout << "create_unfold_baseline_hists_pp: done -> " << fout_name
            << " and " << fprior_name << std::endl;
}
