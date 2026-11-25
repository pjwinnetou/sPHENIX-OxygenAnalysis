#include <iostream>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"

#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"
#include "unfolding_workflow.h"

const int kBaselineCreateSelections = nCentBins + 1;
const int kBaselinePriorIter = 1;

namespace
{
  const char* selection_label(const int isel)
  {
    return (isel == 0) ? "all" : Form("cent%d", isel - 1);
  }

  std::string selection_suffix(const int isel)
  {
    return (isel == 0) ? "" : Form("_cent%d", isel - 1);
  }

  void zero_bin_errors(TH1D* h)
  {
    if (!h) return;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) h->SetBinError(ib, 0.0);
  }
}

void create_unfold_baseline_hists(const bool apply_reco_pt_reweight = true, const bool applyDijetCut = true,
                                   const bool applyEmcalFracCut = false,
                                   const bool applyEmcalFracCutNoUpper = false,
                                   const bool applyTimeShiftCorrection = true)
{
  TFile* fin = TFile::Open(UnfoldingWorkflow::option_root("unfolding_baseline", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Failed to open tagged baseline unfolding file" << std::endl;
    return;
  }

  TFile* fout = TFile::Open(UnfoldingWorkflow::option_root("unfold_iter_baseline", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create tagged baseline iteration file" << std::endl;
    fin->Close();
    return;
  }

  TParameter<int>("baseline_prior_iter", kBaselinePriorIter).Write();

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int isel = 0; isel < kBaselineCreateSelections; ++isel) {
      const std::string suffix = selection_suffix(isel);

      RooUnfoldResponse* response = static_cast<RooUnfoldResponse*>(fin->Get(Form("response%s_baseline_%s", suffix.c_str(), rs)));
      TH1D* h_data = static_cast<TH1D*>(fin->Get(Form("h_data_reco_%s_%s", selection_label(isel), rs)));
      TH1D* h_reco_full = static_cast<TH1D*>(fin->Get(Form("h_reco_total%s_baseline_%s", suffix.c_str(), rs)));
      TH1D* h_truth_total = static_cast<TH1D*>(fin->Get(Form("h_truth_total%s_baseline_%s", suffix.c_str(), rs)));
      TH1D* h_purity = static_cast<TH1D*>(fin->Get(Form("h_purity%s_baseline_%s", suffix.c_str(), rs)));
      TH1D* h_efficiency = static_cast<TH1D*>(fin->Get(Form("h_efficiency%s_baseline_%s", suffix.c_str(), rs)));

      RooUnfoldResponse* response_half = static_cast<RooUnfoldResponse*>(fin->Get(Form("response_half_response%s_baseline_%s", suffix.c_str(), rs)));
      TH1D* h_reco_half = static_cast<TH1D*>(fin->Get(Form("h_reco_total_half_test%s_baseline_%s", suffix.c_str(), rs)));
      TH1D* h_truth_half = static_cast<TH1D*>(fin->Get(Form("h_truth_total_half_test%s_baseline_%s", suffix.c_str(), rs)));
      TH1D* h_purity_half = static_cast<TH1D*>(fin->Get(Form("h_purity_half_response%s_baseline_%s", suffix.c_str(), rs)));
      TH1D* h_efficiency_half = static_cast<TH1D*>(fin->Get(Form("h_efficiency_half_response%s_baseline_%s", suffix.c_str(), rs)));

      if (!response || !h_data || !h_reco_full || !h_truth_total || !h_purity || !h_efficiency ||
          !response_half || !h_reco_half || !h_truth_half || !h_purity_half || !h_efficiency_half) {
        std::cerr << "Missing baseline unfolding inputs for " << selection_label(isel) << " " << rs << std::endl;
        continue;
      }

      TH1D* h_data_raw = static_cast<TH1D*>(h_data->Clone(Form("h_data_reco_raw_%s_baseline_%s", selection_label(isel), rs)));
      TH1D* h_data_puritycorr = static_cast<TH1D*>(h_data->Clone(Form("h_data_reco_puritycorr_%s_baseline_%s", selection_label(isel), rs)));
      TH1D* h_purity_for_corr = static_cast<TH1D*>(h_purity->Clone(Form("h_purity_for_corr_%s_baseline_%s", selection_label(isel), rs)));
      TH1D* h_eff_for_corr = static_cast<TH1D*>(h_efficiency->Clone(Form("h_efficiency_for_corr_%s_baseline_%s", selection_label(isel), rs)));
      zero_bin_errors(h_purity_for_corr);
      zero_bin_errors(h_eff_for_corr);
      h_data_puritycorr->Multiply(h_purity_for_corr);
      h_data_raw->SetDirectory(fout);
      h_data_puritycorr->SetDirectory(fout);
      h_data_raw->Write();
      h_data_puritycorr->Write();

      RooUnfoldBayes unfold(response, h_data_puritycorr, kBaselinePriorIter);
      TH1D* h_stage = static_cast<TH1D*>(unfold.Hunfold());
      h_stage->SetName(Form("h_data_unfold_stage_%s_baseline_iter%d_%s", selection_label(isel), kBaselinePriorIter, rs));
      h_stage->SetDirectory(fout);
      h_stage->Write();

      TH1D* h_final = static_cast<TH1D*>(h_stage->Clone(Form("h_data_unfold_final_%s_baseline_iter%d_%s", selection_label(isel), kBaselinePriorIter, rs)));
      h_final->Divide(h_eff_for_corr);
      h_final->SetDirectory(fout);
      h_final->Write();

      TH1D* h_ratio = static_cast<TH1D*>(h_final->Clone(Form("h_data_unfold_final_ratio_%s_baseline_iter%d_%s", selection_label(isel), kBaselinePriorIter, rs)));
      h_ratio->Divide(h_truth_total);
      h_ratio->SetDirectory(fout);
      h_ratio->Write();

      TH1D* h_full_raw = static_cast<TH1D*>(h_reco_full->Clone(Form("h_full_reco_raw_%s_baseline_%s", selection_label(isel), rs)));
      TH1D* h_full_puritycorr = static_cast<TH1D*>(h_reco_full->Clone(Form("h_full_reco_puritycorr_%s_baseline_%s", selection_label(isel), rs)));
      h_full_puritycorr->Multiply(h_purity_for_corr);
      h_full_raw->SetDirectory(fout);
      h_full_puritycorr->SetDirectory(fout);
      h_full_raw->Write();
      h_full_puritycorr->Write();

      RooUnfoldBayes unfold_full(response, h_full_puritycorr, kBaselinePriorIter);
      TH1D* h_stage_full = static_cast<TH1D*>(unfold_full.Hunfold());
      h_stage_full->SetName(Form("h_full_unfold_stage_%s_baseline_iter%d_%s", selection_label(isel), kBaselinePriorIter, rs));
      h_stage_full->SetDirectory(fout);
      h_stage_full->Write();

      TH1D* h_final_full = static_cast<TH1D*>(h_stage_full->Clone(Form("h_full_unfold_final_%s_baseline_iter%d_%s", selection_label(isel), kBaselinePriorIter, rs)));
      h_final_full->Divide(h_eff_for_corr);
      h_final_full->SetDirectory(fout);
      h_final_full->Write();

      TH1D* h_ratio_full = static_cast<TH1D*>(h_final_full->Clone(Form("h_full_unfold_final_ratio_%s_baseline_iter%d_%s", selection_label(isel), kBaselinePriorIter, rs)));
      h_ratio_full->Divide(h_truth_total);
      h_ratio_full->SetDirectory(fout);
      h_ratio_full->Write();

      TH1D* h_half_raw = static_cast<TH1D*>(h_reco_half->Clone(Form("h_half_reco_raw_%s_baseline_%s", selection_label(isel), rs)));
      TH1D* h_half_puritycorr = static_cast<TH1D*>(h_reco_half->Clone(Form("h_half_reco_puritycorr_%s_baseline_%s", selection_label(isel), rs)));
      TH1D* h_purity_half_for_corr = static_cast<TH1D*>(h_purity_half->Clone(Form("h_half_purity_for_corr_%s_baseline_%s", selection_label(isel), rs)));
      TH1D* h_eff_half_for_corr = static_cast<TH1D*>(h_efficiency_half->Clone(Form("h_half_efficiency_for_corr_%s_baseline_%s", selection_label(isel), rs)));
      zero_bin_errors(h_purity_half_for_corr);
      zero_bin_errors(h_eff_half_for_corr);
      h_half_puritycorr->Multiply(h_purity_half_for_corr);
      h_half_raw->SetDirectory(fout);
      h_half_puritycorr->SetDirectory(fout);
      h_half_raw->Write();
      h_half_puritycorr->Write();

      RooUnfoldBayes unfold_half(response_half, h_half_puritycorr, kBaselinePriorIter);
      TH1D* h_stage_half = static_cast<TH1D*>(unfold_half.Hunfold());
      h_stage_half->SetName(Form("h_half_unfold_stage_%s_baseline_iter%d_%s", selection_label(isel), kBaselinePriorIter, rs));
      h_stage_half->SetDirectory(fout);
      h_stage_half->Write();

      TH1D* h_final_half = static_cast<TH1D*>(h_stage_half->Clone(Form("h_half_unfold_final_%s_baseline_iter%d_%s", selection_label(isel), kBaselinePriorIter, rs)));
      h_final_half->Divide(h_eff_half_for_corr);
      h_final_half->SetDirectory(fout);
      h_final_half->Write();

      TH1D* h_ratio_half = static_cast<TH1D*>(h_final_half->Clone(Form("h_half_unfold_final_ratio_%s_baseline_iter%d_%s", selection_label(isel), kBaselinePriorIter, rs)));
      h_ratio_half->Divide(h_truth_half);
      h_ratio_half->SetDirectory(fout);
      h_ratio_half->Write();
    }
  }

  fout->Close();
  fin->Close();
}
