#include <cmath>
#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"

#include "../../Headers/analysiscuts.h"
#include "../../Headers/basicplotutils.h"
#include "../../Unfolding/unfolding_workflow.h"
#include "unfoldcheck_workflow.h"

namespace
{
  constexpr int kNSelections = nCentBins + 1;

  const char* selection_label(const int isel)
  {
    return (isel == 0) ? "all" : Form("cent%d", isel - 1);
  }

  std::string selection_suffix(const int isel)
  {
    return (isel == 0) ? "" : Form("_cent%d", isel - 1);
  }

  std::string histmaker_data_name(const int isel)
  {
    return (isel == 0) ? "h_sub_jet_pt_calib_cent_all" : Form("h_sub_jet_pt_calib_cent_%d", isel - 1);
  }

  TH1D* clone_hist(TH1D* h, const char* name)
  {
    if (!h) return nullptr;
    TH1D* out = static_cast<TH1D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    return out;
  }

  void sync_response_fakes(RooUnfoldResponse* response,
                           TH1D* h_reco_total,
                           TH1D* h_reco_matched,
                           const char* fake_name)
  {
    if (!response || !h_reco_total || !h_reco_matched) return;
    TH1D* h_fake = clone_hist(h_reco_total, fake_name);
    h_fake->Add(h_reco_matched, -1.0);
    response->Hfakes()->Reset();
    response->Hfakes()->Add(h_fake);
    response->ClearCache();
    delete h_fake;
  }

  int load_selected_iter(const char* iter_file, const int isel, const int fallback)
  {
    TFile* fiter = TFile::Open(iter_file, "READ");
    if (!fiter || fiter->IsZombie()) return fallback;

    const char* label = selection_label(isel);
    TParameter<int>* piter = static_cast<TParameter<int>*>(fiter->Get(Form("selected_iter_total_metric_%s", label)));
    int out = fallback;
    if (piter && piter->GetVal() > 0) out = piter->GetVal();
    fiter->Close();
    return out;
  }

  double max_abs_ratio_deviation(TH1D* num, TH1D* den)
  {
    double maxdev = 0.0;
    if (!num || !den) return maxdev;
    for (int ib = 1; ib <= num->GetNbinsX(); ++ib) {
      const double d = den->GetBinContent(ib);
      if (d == 0.0) continue;
      const double r = num->GetBinContent(ib) / d;
      maxdev = std::max(maxdev, std::abs(r - 1.0));
    }
    return maxdev;
  }

  TH1D* run_response_only(RooUnfoldResponse* response, TH1D* input, const int iter, const char* name)
  {
    RooUnfoldBayes unfold(response, input, iter, false, true);
    unfold.SetVerbose(0);
    TH1D* hout = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
    return clone_hist(hout, name);
  }

  TH1D* run_nominal_final_style(TH1D* input,
                                TH1D* purity,
                                TH1D* efficiency,
                                RooUnfoldResponse* response,
                                const int iter,
                                const char* name)
  {
    TH1D* hpurity_corrected = clone_hist(input, Form("%s_input_purity", name));
    hpurity_corrected->Multiply(purity);
    RooUnfoldBayes unfold(response, hpurity_corrected, iter, false, true);
    unfold.SetVerbose(0);
    TH1D* htmp = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
    TH1D* hout = clone_hist(htmp, name);
    hout->Divide(efficiency);
    delete hpurity_corrected;
    return hout;
  }
}

void compare_same_input_unfolding_vs_nominal()
{
  const char* nominal_unfold_path = "../../Unfolding/unfolding_output_dijet0_ptrecoweight0.root";
  const char* fullresp_unfold_path = "unfolding_output_dijet0_ptrecoweight0_fullresp.root";
  const std::string histmaker_path =
      UnfoldCheckWorkflow::histmaker_inputdata_file(false, false, false, true);
  const char* nominal_iter_path = "../../Unfolding/itertotal_dijet0_ptrecoweight0_bin3to9.root";
  const char* fullresp_iter_path = "itertotal_dijet0_ptrecoweight0_fullresp_bin3to9.root";

  TFile* fnom = TFile::Open(nominal_unfold_path, "READ");
  TFile* ffull = TFile::Open(fullresp_unfold_path, "READ");
  TFile* fdata = TFile::Open(histmaker_path.c_str(), "READ");
  if (!fnom || fnom->IsZombie() || !ffull || ffull->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "compare_same_input_unfolding_vs_nominal: failed to open inputs" << std::endl;
    return;
  }

  TFile* fout = TFile::Open("compare_same_input_unfolding_vs_nominal.root", "RECREATE");

  for (int isel = 0; isel < kNSelections; ++isel) {
    const std::string suffix = selection_suffix(isel);
    const char* label = selection_label(isel);
    const int nominal_iter = load_selected_iter(nominal_iter_path, isel, 1);
    const int fullresp_iter = load_selected_iter(fullresp_iter_path, isel, 1);

    TH1D* hdata_histmaker_src = static_cast<TH1D*>(fdata->Get(histmaker_data_name(isel).c_str()));
    TH1D* hdata_nom_src = static_cast<TH1D*>(fnom->Get(Form("h_data_reco_%s", label)));
    TH1D* hdata_full_src = static_cast<TH1D*>(ffull->Get(Form("h_data_reco_%s", label)));
    TH1D* hpurity_nom = static_cast<TH1D*>(fnom->Get(Form("h_purity%s_nominal", suffix.c_str())));
    TH1D* heff_nom = static_cast<TH1D*>(fnom->Get(Form("h_efficiency%s_nominal", suffix.c_str())));
    TH1D* hreco_total_nom = static_cast<TH1D*>(fnom->Get(Form("h_reco_total%s_nominal", suffix.c_str())));
    TH1D* hreco_matched_nom = static_cast<TH1D*>(fnom->Get(Form("h_reco_matched%s_nominal", suffix.c_str())));
    TH1D* hreco_total_full = static_cast<TH1D*>(ffull->Get(Form("h_reco_total%s_nominal", suffix.c_str())));
    TH1D* hreco_matched_full = static_cast<TH1D*>(ffull->Get(Form("h_reco_matched%s_nominal", suffix.c_str())));
    RooUnfoldResponse* response_nom = static_cast<RooUnfoldResponse*>(fnom->Get(Form("response%s_nominal", suffix.c_str())));
    RooUnfoldResponse* response_full = static_cast<RooUnfoldResponse*>(ffull->Get(Form("response%s_nominal", suffix.c_str())));
    if (!hdata_histmaker_src || !hdata_nom_src || !hdata_full_src || !hpurity_nom || !heff_nom ||
        !hreco_total_nom || !hreco_matched_nom || !hreco_total_full || !hreco_matched_full ||
        !response_nom || !response_full) {
      std::cerr << "compare_same_input_unfolding_vs_nominal: missing input for " << label << std::endl;
      continue;
    }

    TH1D* hdata_common = clone_hist(hdata_histmaker_src, Form("h_data_common_%s", label));
    TH1D* hdata_nom = clone_hist(hdata_nom_src, Form("h_data_nominal_cached_%s", label));
    TH1D* hdata_full = clone_hist(hdata_full_src, Form("h_data_fullresp_cached_%s", label));
    TH1D* hratio_input_nom = clone_hist(hdata_nom, Form("h_ratio_input_nominal_over_histmaker_%s", label));
    TH1D* hratio_input_full = clone_hist(hdata_full, Form("h_ratio_input_fullresp_over_histmaker_%s", label));
    hratio_input_nom->Divide(hdata_common);
    hratio_input_full->Divide(hdata_common);

    sync_response_fakes(response_nom, hreco_total_nom, hreco_matched_nom, Form("h_fake_nom_compare_%s", label));
    sync_response_fakes(response_full, hreco_total_full, hreco_matched_full, Form("h_fake_full_compare_%s", label));

    TH1D* hresp_nom = run_response_only(response_nom, hdata_common, nominal_iter,
                                        Form("h_unfold_response_only_nominal_%s", label));
    TH1D* hresp_full = run_response_only(response_full, hdata_common, fullresp_iter,
                                         Form("h_unfold_response_only_fullresp_%s", label));
    TH1D* hresp_ratio = clone_hist(hresp_full, Form("h_ratio_response_only_fullresp_over_nominal_%s", label));
    hresp_ratio->Divide(hresp_nom);

    TH1D* hfinal_nom = run_nominal_final_style(hdata_common, hpurity_nom, heff_nom, response_nom,
                                               nominal_iter, Form("h_unfold_final_style_nominal_%s", label));
    TH1D* hfinal_full = run_response_only(response_full, hdata_common, fullresp_iter,
                                          Form("h_unfold_final_style_fullresp_%s", label));
    TH1D* hfinal_ratio = clone_hist(hfinal_full, Form("h_ratio_final_style_fullresp_over_nominal_%s", label));
    hfinal_ratio->Divide(hfinal_nom);

    std::cout << label
              << " input_nominal_vs_histmaker_maxdev=" << max_abs_ratio_deviation(hdata_nom, hdata_common)
              << " input_fullresp_vs_histmaker_maxdev=" << max_abs_ratio_deviation(hdata_full, hdata_common)
              << " response_only_fullresp_over_nominal_maxdev=" << max_abs_ratio_deviation(hresp_full, hresp_nom)
              << " final_style_fullresp_over_nominal_maxdev=" << max_abs_ratio_deviation(hfinal_full, hfinal_nom)
              << std::endl;

    if (fout && !fout->IsZombie()) {
      fout->cd();
      hdata_common->Write();
      hdata_nom->Write();
      hdata_full->Write();
      hratio_input_nom->Write();
      hratio_input_full->Write();
      hresp_nom->Write();
      hresp_full->Write();
      hresp_ratio->Write();
      hfinal_nom->Write();
      hfinal_full->Write();
      hfinal_ratio->Write();
    }
  }

  if (fout) fout->Close();
  fdata->Close();
  ffull->Close();
  fnom->Close();
}
