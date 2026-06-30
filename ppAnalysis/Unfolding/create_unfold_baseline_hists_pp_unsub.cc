#include <iostream>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"

#include "pp_unfolding_utils_unsub.h"

namespace
{
using namespace PPUnfoldingUnsub;

void zero_bin_errors(TH1D* h)
{
  if (!h) return;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) h->SetBinError(ib, 0.0);
}
}

void create_unfold_baseline_hists_pp_unsub()
{
  TFile* fin = TFile::Open(baseline_output_path(), "READ");
  TFile* fdata = TFile::Open(data_hist_path(), "READ");
  if (!fin || fin->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "Failed to open baseline pp_unsub inputs" << std::endl;
    return;
  }

  TFile* fout = TFile::Open(baseline_iter_output_path(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create baseline pp_unsub iteration output" << std::endl;
    fin->Close();
    fdata->Close();
    return;
  }

  TH1D* h_data = static_cast<TH1D*>(fdata->Get(data_hist_name()));
  TH1D* h_purity = static_cast<TH1D*>(fin->Get("h_purity"));
  TH1D* h_efficiency = static_cast<TH1D*>(fin->Get("h_efficiency"));
  TH1D* h_reco_total = static_cast<TH1D*>(fin->Get("h_reco_total"));
  TH1D* h_truth_total = static_cast<TH1D*>(fin->Get("h_truth_total"));
  RooUnfoldResponse* response = static_cast<RooUnfoldResponse*>(fin->Get("response"));

  TH1D* h_reco_half = static_cast<TH1D*>(fin->Get("h_reco_total_half_test"));
  TH1D* h_truth_half = static_cast<TH1D*>(fin->Get("h_truth_total_half_test"));
  TH1D* h_purity_half = static_cast<TH1D*>(fin->Get("h_purity_half_response"));
  TH1D* h_efficiency_half = static_cast<TH1D*>(fin->Get("h_efficiency_half_response"));
  RooUnfoldResponse* response_half = static_cast<RooUnfoldResponse*>(fin->Get("response_half"));

  if (!h_data || !h_purity || !h_efficiency || !h_reco_total || !h_truth_total || !response ||
      !h_reco_half || !h_truth_half || !h_purity_half || !h_efficiency_half || !response_half) {
    std::cerr << "Missing required baseline pp_unsub histograms" << std::endl;
    fout->Close();
    fin->Close();
    fdata->Close();
    return;
  }

  TParameter<int>("baseline_prior_iter", kBaselinePriorIter).Write();

  TH1D* h_data_raw = static_cast<TH1D*>(h_data->Clone("h_data_reco_raw_pp_unsub_baseline"));
  TH1D* h_data_puritycorr = static_cast<TH1D*>(h_data->Clone("h_data_reco_puritycorr_pp_unsub_baseline"));
  TH1D* h_purity_for_corr = static_cast<TH1D*>(h_purity->Clone("h_purity_for_corr_pp_unsub_baseline"));
  TH1D* h_eff_for_corr = static_cast<TH1D*>(h_efficiency->Clone("h_efficiency_for_corr_pp_unsub_baseline"));
  zero_bin_errors(h_purity_for_corr);
  zero_bin_errors(h_eff_for_corr);
  h_data_puritycorr->Multiply(h_purity_for_corr);
  h_data_raw->SetDirectory(fout);
  h_data_puritycorr->SetDirectory(fout);
  h_data_raw->Write();
  h_data_puritycorr->Write();

  RooUnfoldBayes unfold(response, h_data_puritycorr, kBaselinePriorIter);
  TH1D* h_stage = static_cast<TH1D*>(unfold.Hunfold());
  h_stage->SetName("h_data_unfold_stage_pp_unsub_baseline_iter1");
  h_stage->SetDirectory(fout);
  h_stage->Write();

  TH1D* h_final = static_cast<TH1D*>(h_stage->Clone("h_data_unfold_final_pp_unsub_baseline_iter1"));
  h_final->Divide(h_eff_for_corr);
  h_final->SetDirectory(fout);
  h_final->Write();

  TH1D* h_ratio = static_cast<TH1D*>(h_final->Clone("h_data_unfold_final_ratio_pp_unsub_baseline_iter1"));
  h_ratio->Divide(h_truth_total);
  h_ratio->SetDirectory(fout);
  h_ratio->Write();

  TH1D* h_full_raw = static_cast<TH1D*>(h_reco_total->Clone("h_full_reco_raw_pp_unsub_baseline"));
  TH1D* h_full_puritycorr = static_cast<TH1D*>(h_reco_total->Clone("h_full_reco_puritycorr_pp_unsub_baseline"));
  h_full_puritycorr->Multiply(h_purity_for_corr);
  h_full_raw->SetDirectory(fout);
  h_full_puritycorr->SetDirectory(fout);
  h_full_raw->Write();
  h_full_puritycorr->Write();

  RooUnfoldBayes unfold_full(response, h_full_puritycorr, kBaselinePriorIter);
  TH1D* h_stage_full = static_cast<TH1D*>(unfold_full.Hunfold());
  h_stage_full->SetName("h_full_unfold_stage_pp_unsub_baseline_iter1");
  h_stage_full->SetDirectory(fout);
  h_stage_full->Write();

  TH1D* h_final_full = static_cast<TH1D*>(h_stage_full->Clone("h_full_unfold_final_pp_unsub_baseline_iter1"));
  h_final_full->Divide(h_eff_for_corr);
  h_final_full->SetDirectory(fout);
  h_final_full->Write();

  TH1D* h_ratio_full = static_cast<TH1D*>(h_final_full->Clone("h_full_unfold_final_ratio_pp_unsub_baseline_iter1"));
  h_ratio_full->Divide(h_truth_total);
  h_ratio_full->SetDirectory(fout);
  h_ratio_full->Write();

  TH1D* h_half_raw = static_cast<TH1D*>(h_reco_half->Clone("h_half_reco_raw_pp_unsub_baseline"));
  TH1D* h_half_puritycorr = static_cast<TH1D*>(h_reco_half->Clone("h_half_reco_puritycorr_pp_unsub_baseline"));
  TH1D* h_purity_half_for_corr = static_cast<TH1D*>(h_purity_half->Clone("h_half_purity_for_corr_pp_unsub_baseline"));
  TH1D* h_eff_half_for_corr = static_cast<TH1D*>(h_efficiency_half->Clone("h_half_efficiency_for_corr_pp_unsub_baseline"));
  zero_bin_errors(h_purity_half_for_corr);
  zero_bin_errors(h_eff_half_for_corr);
  h_half_puritycorr->Multiply(h_purity_half_for_corr);
  h_half_raw->SetDirectory(fout);
  h_half_puritycorr->SetDirectory(fout);
  h_half_raw->Write();
  h_half_puritycorr->Write();

  RooUnfoldBayes unfold_half(response_half, h_half_puritycorr, kBaselinePriorIter);
  TH1D* h_stage_half = static_cast<TH1D*>(unfold_half.Hunfold());
  h_stage_half->SetName("h_half_unfold_stage_pp_unsub_baseline_iter1");
  h_stage_half->SetDirectory(fout);
  h_stage_half->Write();

  TH1D* h_final_half = static_cast<TH1D*>(h_stage_half->Clone("h_half_unfold_final_pp_unsub_baseline_iter1"));
  h_final_half->Divide(h_eff_half_for_corr);
  h_final_half->SetDirectory(fout);
  h_final_half->Write();

  TH1D* h_ratio_half = static_cast<TH1D*>(h_final_half->Clone("h_half_unfold_final_ratio_pp_unsub_baseline_iter1"));
  h_ratio_half->Divide(h_truth_half);
  h_ratio_half->SetDirectory(fout);
  h_ratio_half->Write();

  fout->Close();
  fin->Close();
  fdata->Close();
}
