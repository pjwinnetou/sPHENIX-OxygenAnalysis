#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TH1D.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

namespace {
  void zero_errors_iter_pp(TH1D* h) {
    if (!h) return;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) h->SetBinError(ib, 0.0);
  }
}

void create_unfold_iter_hists_pp(bool apply_reco_pt_reweight = false,
                                 bool apply_reco_emfrac_cut = false)
{
  const std::string fin_name  = UnfoldingWorkflowPP::option_root("unfolding_output", apply_reco_pt_reweight, apply_reco_emfrac_cut);
  const std::string fout_name = UnfoldingWorkflowPP::option_root("unfold_iter_hists", apply_reco_pt_reweight, apply_reco_emfrac_cut);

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

  const int kMaxIter = 5;

  RooUnfoldResponse* response      = static_cast<RooUnfoldResponse*>(fin->Get("response_nominal"));
  TH1D* h_data                     = static_cast<TH1D*>(fin->Get("h_data_reco_all"));
  TH1D* h_reco_full                = static_cast<TH1D*>(fin->Get("h_reco_total_nominal"));
  TH1D* h_truth_total              = static_cast<TH1D*>(fin->Get("h_truth_total_nominal"));
  TH1D* h_purity                   = static_cast<TH1D*>(fin->Get("h_purity_nominal"));
  TH1D* h_efficiency               = static_cast<TH1D*>(fin->Get("h_efficiency_nominal"));
  RooUnfoldResponse* response_half = static_cast<RooUnfoldResponse*>(fin->Get("response_half_response_nominal"));
  TH1D* h_reco_half                = static_cast<TH1D*>(fin->Get("h_reco_total_half_test_nominal"));
  TH1D* h_truth_half               = static_cast<TH1D*>(fin->Get("h_truth_total_half_test_nominal"));
  TH1D* h_purity_half              = static_cast<TH1D*>(fin->Get("h_purity_half_response_nominal"));
  TH1D* h_efficiency_half          = static_cast<TH1D*>(fin->Get("h_efficiency_half_response_nominal"));

  if (!response || !h_data || !h_reco_full || !h_truth_total || !h_purity || !h_efficiency ||
      !response_half || !h_reco_half || !h_truth_half || !h_purity_half || !h_efficiency_half) {
    std::cerr << "Missing nominal unfolding inputs" << std::endl;
    fout->Close(); fin->Close();
    return;
  }

  TH1D* h_purity_corr = static_cast<TH1D*>(h_purity->Clone("h_purity_for_corr_all_nominal"));
  TH1D* h_eff_corr    = static_cast<TH1D*>(h_efficiency->Clone("h_efficiency_for_corr_all_nominal"));
  h_purity_corr->SetDirectory(nullptr);
  h_eff_corr->SetDirectory(nullptr);
  zero_errors_iter_pp(h_purity_corr);
  zero_errors_iter_pp(h_eff_corr);

  // --- Data ---
  TH1D* h_data_raw = static_cast<TH1D*>(h_data->Clone("h_data_reco_raw_all_nominal"));
  TH1D* h_data_pc  = static_cast<TH1D*>(h_data->Clone("h_data_reco_puritycorr_all_nominal"));
  h_data_pc->Multiply(h_purity_corr);
  fout->cd();
  h_data_raw->SetDirectory(fout); h_data_raw->Write();
  h_data_pc->SetDirectory(fout);  h_data_pc->Write();

  for (int iter = 1; iter <= kMaxIter; ++iter) {
    RooUnfoldBayes unfold(response, h_data_pc, iter);
    TH1D* h_stage = static_cast<TH1D*>(unfold.Hunfold());
    h_stage->SetName(Form("h_data_unfold_stage_all_nominal_iter%d", iter));
    h_stage->SetDirectory(fout); h_stage->Write();

    TH1D* h_final = static_cast<TH1D*>(h_stage->Clone(Form("h_data_unfold_final_all_nominal_iter%d", iter)));
    h_final->Divide(h_eff_corr);
    h_final->SetDirectory(fout); h_final->Write();

    TH1D* h_ratio = static_cast<TH1D*>(h_final->Clone(Form("h_data_unfold_final_ratio_all_nominal_iter%d", iter)));
    h_ratio->Divide(h_truth_total);
    h_ratio->SetDirectory(fout); h_ratio->Write();
  }

  // --- Full MC reco (closure) ---
  TH1D* h_full_raw = static_cast<TH1D*>(h_reco_full->Clone("h_full_reco_raw_all_nominal"));
  TH1D* h_full_pc  = static_cast<TH1D*>(h_reco_full->Clone("h_full_reco_puritycorr_all_nominal"));
  h_full_pc->Multiply(h_purity_corr);
  h_full_raw->SetDirectory(fout); h_full_raw->Write();
  h_full_pc->SetDirectory(fout);  h_full_pc->Write();

  for (int iter = 1; iter <= kMaxIter; ++iter) {
    RooUnfoldBayes unfold_full(response, h_full_pc, iter);
    TH1D* h_stage_full = static_cast<TH1D*>(unfold_full.Hunfold());
    h_stage_full->SetName(Form("h_full_unfold_stage_all_nominal_iter%d", iter));
    h_stage_full->SetDirectory(fout); h_stage_full->Write();

    TH1D* h_final_full = static_cast<TH1D*>(h_stage_full->Clone(Form("h_full_unfold_final_all_nominal_iter%d", iter)));
    h_final_full->Divide(h_eff_corr);
    h_final_full->SetDirectory(fout); h_final_full->Write();

    TH1D* h_ratio_full = static_cast<TH1D*>(h_final_full->Clone(Form("h_full_unfold_final_ratio_all_nominal_iter%d", iter)));
    h_ratio_full->Divide(h_truth_total);
    h_ratio_full->SetDirectory(fout); h_ratio_full->Write();
  }

  // --- Half MC (half-test set) ---
  TH1D* h_purity_half_corr = static_cast<TH1D*>(h_purity_half->Clone("h_purity_half_for_corr_all_nominal"));
  TH1D* h_eff_half_corr    = static_cast<TH1D*>(h_efficiency_half->Clone("h_efficiency_half_for_corr_all_nominal"));
  h_purity_half_corr->SetDirectory(nullptr);
  h_eff_half_corr->SetDirectory(nullptr);
  zero_errors_iter_pp(h_purity_half_corr);
  zero_errors_iter_pp(h_eff_half_corr);

  TH1D* h_half_raw = static_cast<TH1D*>(h_reco_half->Clone("h_half_reco_raw_all_nominal"));
  TH1D* h_half_pc  = static_cast<TH1D*>(h_reco_half->Clone("h_half_reco_puritycorr_all_nominal"));
  h_half_pc->Multiply(h_purity_half_corr);
  h_half_raw->SetDirectory(fout); h_half_raw->Write();
  h_half_pc->SetDirectory(fout);  h_half_pc->Write();

  for (int iter = 1; iter <= kMaxIter; ++iter) {
    RooUnfoldBayes unfold_half(response_half, h_half_pc, iter);
    TH1D* h_stage_half = static_cast<TH1D*>(unfold_half.Hunfold());
    h_stage_half->SetName(Form("h_half_unfold_stage_all_nominal_iter%d", iter));
    h_stage_half->SetDirectory(fout); h_stage_half->Write();

    TH1D* h_final_half = static_cast<TH1D*>(h_stage_half->Clone(Form("h_half_unfold_final_all_nominal_iter%d", iter)));
    h_final_half->Divide(h_eff_half_corr);
    h_final_half->SetDirectory(fout); h_final_half->Write();

    TH1D* h_ratio_half = static_cast<TH1D*>(h_final_half->Clone(Form("h_half_unfold_final_ratio_all_nominal_iter%d", iter)));
    h_ratio_half->Divide(h_truth_half);
    h_ratio_half->SetDirectory(fout); h_ratio_half->Write();
  }

  fout->Close();
  fin->Close();

  delete h_purity_corr;
  delete h_eff_corr;
  delete h_purity_half_corr;
  delete h_eff_half_corr;

  std::cout << "create_unfold_iter_hists_pp: done -> " << fout_name << std::endl;
}
