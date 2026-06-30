// Packages the JES baseline outputs into iter=1 unfolded histograms that
// derive_prior_weights_jes_pp.cc consumes.
//
// Mirrors Unfolding/create_unfold_baseline_hists_pp.cc but reads the
// JES-tagged baseline file and embedded direction-swapped data hist.
//
// Input : unfolding_baseline_{jes_tag}_pp.root
// Output: unfold_iter_baseline_{jes_tag}_pp.root
//   - h_data_reco_raw_pp_baseline                   (swapped data hist)
//   - h_data_reco_puritycorr_pp_baseline            (data * purity)
//   - h_data_unfold_stage_pp_baseline_iter1
//   - h_data_unfold_final_pp_baseline_iter1         (consumed by derive_prior_weights)
//   - h_data_unfold_final_ratio_pp_baseline_iter1
//   - full / half analogues (for diagnostics; same convention as nominal)

#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"

#include "../../Unfolding/pp_unfolding_utils.h"

namespace
{
using namespace PPUnfolding;

void zero_bin_errors(TH1D* h)
{
  if (!h) return;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) h->SetBinError(ib, 0.0);
}
}

void create_unfold_baseline_hists_jes_pp(const char* jes_tag)
{
  if (std::string(jes_tag) != "jes_up" && std::string(jes_tag) != "jes_down") {
    std::cerr << "create_unfold_baseline_hists_jes_pp: invalid jes_tag '" << jes_tag << "'" << std::endl;
    return;
  }

  const std::string in_path  = Form("unfolding_baseline_%s_pp.root",   jes_tag);
  const std::string out_path = Form("unfold_iter_baseline_%s_pp.root", jes_tag);

  TFile* fin = TFile::Open(in_path.c_str(), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Failed to open " << in_path << std::endl;
    return;
  }

  TFile* fout = TFile::Open(out_path.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create " << out_path << std::endl;
    fin->Close();
    return;
  }

  TH1D* h_data        = static_cast<TH1D*>(fin->Get("h_data_reco"));
  TH1D* h_purity      = static_cast<TH1D*>(fin->Get("h_purity"));
  TH1D* h_efficiency  = static_cast<TH1D*>(fin->Get("h_efficiency"));
  TH1D* h_reco_total  = static_cast<TH1D*>(fin->Get("h_reco_total"));
  TH1D* h_truth_total = static_cast<TH1D*>(fin->Get("h_truth_total"));
  RooUnfoldResponse* response = static_cast<RooUnfoldResponse*>(fin->Get("response"));

  TH1D* h_reco_half       = static_cast<TH1D*>(fin->Get("h_reco_total_half_test"));
  TH1D* h_truth_half      = static_cast<TH1D*>(fin->Get("h_truth_total_half_test"));
  TH1D* h_purity_half     = static_cast<TH1D*>(fin->Get("h_purity_half_response"));
  TH1D* h_efficiency_half = static_cast<TH1D*>(fin->Get("h_efficiency_half_response"));
  RooUnfoldResponse* response_half = static_cast<RooUnfoldResponse*>(fin->Get("response_half"));

  if (!h_data || !h_purity || !h_efficiency || !h_reco_total || !h_truth_total || !response ||
      !h_reco_half || !h_truth_half || !h_purity_half || !h_efficiency_half || !response_half) {
    std::cerr << "Missing required JES baseline pp histograms in " << in_path << std::endl;
    fout->Close();
    fin->Close();
    return;
  }

  TParameter<int>("baseline_prior_iter", kBaselinePriorIter).Write();

  TH1D* h_data_raw         = static_cast<TH1D*>(h_data->Clone("h_data_reco_raw_pp_baseline"));
  TH1D* h_data_puritycorr  = static_cast<TH1D*>(h_data->Clone("h_data_reco_puritycorr_pp_baseline"));
  TH1D* h_purity_for_corr  = static_cast<TH1D*>(h_purity->Clone("h_purity_for_corr_pp_baseline"));
  TH1D* h_eff_for_corr     = static_cast<TH1D*>(h_efficiency->Clone("h_efficiency_for_corr_pp_baseline"));
  zero_bin_errors(h_purity_for_corr);
  zero_bin_errors(h_eff_for_corr);
  h_data_puritycorr->Multiply(h_purity_for_corr);
  h_data_raw->SetDirectory(fout);
  h_data_puritycorr->SetDirectory(fout);
  h_data_raw->Write();
  h_data_puritycorr->Write();

  RooUnfoldBayes unfold(response, h_data_puritycorr, kBaselinePriorIter);
  TH1D* h_stage = static_cast<TH1D*>(unfold.Hunfold());
  h_stage->SetName("h_data_unfold_stage_pp_baseline_iter1");
  h_stage->SetDirectory(fout);
  h_stage->Write();

  TH1D* h_final = static_cast<TH1D*>(h_stage->Clone("h_data_unfold_final_pp_baseline_iter1"));
  h_final->Divide(h_eff_for_corr);
  h_final->SetDirectory(fout);
  h_final->Write();

  TH1D* h_ratio = static_cast<TH1D*>(h_final->Clone("h_data_unfold_final_ratio_pp_baseline_iter1"));
  h_ratio->Divide(h_truth_total);
  h_ratio->SetDirectory(fout);
  h_ratio->Write();

  TH1D* h_full_raw        = static_cast<TH1D*>(h_reco_total->Clone("h_full_reco_raw_pp_baseline"));
  TH1D* h_full_puritycorr = static_cast<TH1D*>(h_reco_total->Clone("h_full_reco_puritycorr_pp_baseline"));
  h_full_puritycorr->Multiply(h_purity_for_corr);
  h_full_raw->SetDirectory(fout);
  h_full_puritycorr->SetDirectory(fout);
  h_full_raw->Write();
  h_full_puritycorr->Write();

  RooUnfoldBayes unfold_full(response, h_full_puritycorr, kBaselinePriorIter);
  TH1D* h_stage_full = static_cast<TH1D*>(unfold_full.Hunfold());
  h_stage_full->SetName("h_full_unfold_stage_pp_baseline_iter1");
  h_stage_full->SetDirectory(fout);
  h_stage_full->Write();

  TH1D* h_final_full = static_cast<TH1D*>(h_stage_full->Clone("h_full_unfold_final_pp_baseline_iter1"));
  h_final_full->Divide(h_eff_for_corr);
  h_final_full->SetDirectory(fout);
  h_final_full->Write();

  TH1D* h_ratio_full = static_cast<TH1D*>(h_final_full->Clone("h_full_unfold_final_ratio_pp_baseline_iter1"));
  h_ratio_full->Divide(h_truth_total);
  h_ratio_full->SetDirectory(fout);
  h_ratio_full->Write();

  TH1D* h_half_raw         = static_cast<TH1D*>(h_reco_half->Clone("h_half_reco_raw_pp_baseline"));
  TH1D* h_half_puritycorr  = static_cast<TH1D*>(h_reco_half->Clone("h_half_reco_puritycorr_pp_baseline"));
  TH1D* h_purity_half_for_corr = static_cast<TH1D*>(h_purity_half->Clone("h_half_purity_for_corr_pp_baseline"));
  TH1D* h_eff_half_for_corr    = static_cast<TH1D*>(h_efficiency_half->Clone("h_half_efficiency_for_corr_pp_baseline"));
  zero_bin_errors(h_purity_half_for_corr);
  zero_bin_errors(h_eff_half_for_corr);
  h_half_puritycorr->Multiply(h_purity_half_for_corr);
  h_half_raw->SetDirectory(fout);
  h_half_puritycorr->SetDirectory(fout);
  h_half_raw->Write();
  h_half_puritycorr->Write();

  RooUnfoldBayes unfold_half(response_half, h_half_puritycorr, kBaselinePriorIter);
  TH1D* h_stage_half = static_cast<TH1D*>(unfold_half.Hunfold());
  h_stage_half->SetName("h_half_unfold_stage_pp_baseline_iter1");
  h_stage_half->SetDirectory(fout);
  h_stage_half->Write();

  TH1D* h_final_half = static_cast<TH1D*>(h_stage_half->Clone("h_half_unfold_final_pp_baseline_iter1"));
  h_final_half->Divide(h_eff_half_for_corr);
  h_final_half->SetDirectory(fout);
  h_final_half->Write();

  TH1D* h_ratio_half = static_cast<TH1D*>(h_final_half->Clone("h_half_unfold_final_ratio_pp_baseline_iter1"));
  h_ratio_half->Divide(h_truth_half);
  h_ratio_half->SetDirectory(fout);
  h_ratio_half->Write();

  fout->Close();
  fin->Close();
  std::cout << "Wrote " << out_path << std::endl;
}
