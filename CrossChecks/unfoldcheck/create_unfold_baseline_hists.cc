#include <iostream>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"

#include "../../Headers/basicplotutils.h"
#include "unfoldcheck_workflow.h"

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

  void sync_response_fakes(RooUnfoldResponse* response, TH1D* h_reco_total, TH1D* h_reco_matched, const char* fake_name)
  {
    TH1D* h_fake = static_cast<TH1D*>(h_reco_total->Clone(fake_name));
    h_fake->SetDirectory(nullptr);
    h_fake->Add(h_reco_matched, -1.0);
    response->Hfakes()->Reset();
    response->Hfakes()->Add(h_fake);
    response->ClearCache();
    delete h_fake;
  }

}

void create_unfold_baseline_hists(const bool apply_reco_pt_reweight = false, const bool applyDijetCut = false,
                                   const bool applyEmcalFracCut = false,
                                   const bool applyEmcalFracCutNoUpper = false,
                                   const bool applyTimeShiftCorrection = true)
{
  TFile* fin = TFile::Open(UnfoldCheckWorkflow::option_root("unfolding_baseline", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Failed to open tagged baseline unfolding file" << std::endl;
    return;
  }

  TFile* fout = TFile::Open(UnfoldCheckWorkflow::option_root("unfold_iter_baseline", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create tagged baseline iteration file" << std::endl;
    fin->Close();
    return;
  }

  TParameter<int>("baseline_prior_iter", kBaselinePriorIter).Write();

  for (int isel = 0; isel < kBaselineCreateSelections; ++isel) {
    const std::string suffix = selection_suffix(isel);

    TH1D* h_data = static_cast<TH1D*>(fin->Get(Form("h_data_reco_%s", selection_label(isel))));
    TH1D* h_reco_full = static_cast<TH1D*>(fin->Get(Form("h_reco_total%s_baseline", suffix.c_str())));
    TH1D* h_reco_matched_full = static_cast<TH1D*>(fin->Get(Form("h_reco_matched%s_baseline", suffix.c_str())));
    TH1D* h_truth_total = static_cast<TH1D*>(fin->Get(Form("h_truth_total%s_baseline", suffix.c_str())));
    RooUnfoldResponse* response = static_cast<RooUnfoldResponse*>(fin->Get(Form("response%s_baseline", suffix.c_str())));
    RooUnfoldResponse* response_half = static_cast<RooUnfoldResponse*>(fin->Get(Form("response_half_response%s_baseline", suffix.c_str())));
    TH1D* h_reco_half = static_cast<TH1D*>(fin->Get(Form("h_reco_total_half_test%s_baseline", suffix.c_str())));
    TH1D* h_reco_matched_half_response = static_cast<TH1D*>(fin->Get(Form("h_reco_matched_half_response%s_baseline", suffix.c_str())));
    TH1D* h_truth_half = static_cast<TH1D*>(fin->Get(Form("h_truth_total_half_test%s_baseline", suffix.c_str())));

    if (!response || !h_data || !h_reco_full || !h_reco_matched_full || !h_truth_total ||
        !response_half || !h_reco_half || !h_reco_matched_half_response || !h_truth_half) {
      std::cerr << "Missing baseline unfolding inputs for " << selection_label(isel) << std::endl;
      continue;
    }

    sync_response_fakes(response, h_reco_full, h_reco_matched_full,
                        Form("h_fake%s_baseline_sync", suffix.c_str()));
    sync_response_fakes(response_half, h_reco_half, h_reco_matched_half_response,
                        Form("h_fake_half_response%s_baseline_sync", suffix.c_str()));

    TH1D* h_data_raw = static_cast<TH1D*>(h_data->Clone(Form("h_data_reco_raw_%s_baseline", selection_label(isel))));
    h_data_raw->SetDirectory(fout);
    h_data_raw->Write();

    RooUnfoldBayes unfold(response, h_data_raw, kBaselinePriorIter, false, true);
    TH1D* h_stage = static_cast<TH1D*>(unfold.Hunfold());
    h_stage->SetName(Form("h_data_unfold_stage_%s_baseline_iter%d", selection_label(isel), kBaselinePriorIter));
    h_stage->SetDirectory(fout);
    h_stage->Write();

    TH1D* h_final = static_cast<TH1D*>(h_stage->Clone(Form("h_data_unfold_final_%s_baseline_iter%d", selection_label(isel), kBaselinePriorIter)));
    h_final->SetDirectory(fout);
    h_final->Write();

    TH1D* h_ratio = static_cast<TH1D*>(h_final->Clone(Form("h_data_unfold_final_ratio_%s_baseline_iter%d", selection_label(isel), kBaselinePriorIter)));
    h_ratio->Divide(h_truth_total);
    h_ratio->SetDirectory(fout);
    h_ratio->Write();

    TH1D* h_full_raw = static_cast<TH1D*>(h_reco_full->Clone(Form("h_full_reco_raw_%s_baseline", selection_label(isel))));
    h_full_raw->SetDirectory(fout);
    h_full_raw->Write();

    RooUnfoldBayes unfold_full(response, h_full_raw, kBaselinePriorIter, false, true);
    TH1D* h_stage_full = static_cast<TH1D*>(unfold_full.Hunfold());
    h_stage_full->SetName(Form("h_full_unfold_stage_%s_baseline_iter%d", selection_label(isel), kBaselinePriorIter));
    h_stage_full->SetDirectory(fout);
    h_stage_full->Write();

    TH1D* h_final_full = static_cast<TH1D*>(h_stage_full->Clone(Form("h_full_unfold_final_%s_baseline_iter%d", selection_label(isel), kBaselinePriorIter)));
    h_final_full->SetDirectory(fout);
    h_final_full->Write();

    TH1D* h_ratio_full = static_cast<TH1D*>(h_final_full->Clone(Form("h_full_unfold_final_ratio_%s_baseline_iter%d", selection_label(isel), kBaselinePriorIter)));
    h_ratio_full->Divide(h_truth_total);
    h_ratio_full->SetDirectory(fout);
    h_ratio_full->Write();

    TH1D* h_half_raw = static_cast<TH1D*>(h_reco_half->Clone(Form("h_half_reco_raw_%s_baseline", selection_label(isel))));
    h_half_raw->SetDirectory(fout);
    h_half_raw->Write();

    RooUnfoldBayes unfold_half(response_half, h_half_raw, kBaselinePriorIter, false, true);
    TH1D* h_stage_half = static_cast<TH1D*>(unfold_half.Hunfold());
    h_stage_half->SetName(Form("h_half_unfold_stage_%s_baseline_iter%d", selection_label(isel), kBaselinePriorIter));
    h_stage_half->SetDirectory(fout);
    h_stage_half->Write();

    TH1D* h_final_half = static_cast<TH1D*>(h_stage_half->Clone(Form("h_half_unfold_final_%s_baseline_iter%d", selection_label(isel), kBaselinePriorIter)));
    h_final_half->SetDirectory(fout);
    h_final_half->Write();

    TH1D* h_ratio_half = static_cast<TH1D*>(h_final_half->Clone(Form("h_half_unfold_final_ratio_%s_baseline_iter%d", selection_label(isel), kBaselinePriorIter)));
    h_ratio_half->Divide(h_truth_half);
    h_ratio_half->SetDirectory(fout);
    h_ratio_half->Write();
  }

  fout->Close();
  fin->Close();
}
