#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TParameter.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
#include "../Unfolding/unfolding_workflow.h"

namespace
{
  std::string append_suffix_to_stem(const char* stem, const std::string& tag, const char* output_suffix)
  {
    const std::string suffix = (output_suffix && output_suffix[0] != '\0') ? output_suffix : "";
    return Form("%s_%s%s", stem, tag.c_str(), suffix.c_str());
  }

  const char* final_selection_label(const int isel)
  {
    return (isel == 0) ? "all" : Form("cent%d", isel - 1);
  }

  void load_selected_iterations(const std::string& tag, int* itersel, const int nSelections)
  {
    const std::string new_iter_file = Form("../Unfolding/itertotal_%s_bin3to9.root", tag.c_str());
    TFile* fiter = TFile::Open(new_iter_file.c_str(), "READ");
    bool use_new_metric = (fiter && !fiter->IsZombie());

    if (!use_new_metric) {
      if (fiter) fiter->Close();
      fiter = TFile::Open(Form("../Unfolding/iter_stability_%s.root", tag.c_str()), "READ");
    }

    if (!fiter || fiter->IsZombie()) {
      std::cerr << "Missing iteration-selection file for " << tag
                << "; using fallback final iterations" << std::endl;
      return;
    }

    for (int isel = 0; isel < nSelections; ++isel) {
      const char* slabel = final_selection_label(isel);
      const char* pname = use_new_metric
                              ? Form("selected_iter_total_metric_%s", slabel)
                              : Form("selected_iter_nolastbin_pvalue_%s", slabel);
      TParameter<int>* piter = static_cast<TParameter<int>*>(fiter->Get(pname));
      if (!piter) {
        std::cerr << "Missing selected iteration for " << slabel
                  << " in " << fiter->GetName()
                  << "; using fallback iteration " << itersel[isel] << std::endl;
        continue;
      }
      const int selected_iter = piter->GetVal();
      if (selected_iter > 0) itersel[isel] = selected_iter;
    }

    fiter->Close();
  }
}

void get_final_spectra_pp_unsub(bool apply_reco_pt_reweight = true, bool applyDijetCut = true,
                       bool applyEmcalFracCut = false, bool applyEmcalFracCutNoUpper = false,
                       bool applyTimeShiftCorrection = true,
                       int force_iter = -1,
                       const char* output_suffix = "")
{
  const std::string tag = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, applyDijetCut,
                                                        applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                                        applyTimeShiftCorrection);
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  TFile* funfold = TFile::Open(UnfoldingWorkflow::option_root("../Unfolding/unfolding_output",apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "READ");
  TFile* fhistmaker = TFile::Open(UnfoldingWorkflow::histmaker_inputdata_file(
      applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "READ");
  if (!funfold || funfold->IsZombie() || !fhistmaker || fhistmaker->IsZombie()) {
    std::cerr << "Failed to open final-spectra inputs for " << tag << std::endl;
    return;
  }

  const int nSelections = nCentBins + 1;
  TH1D* hdata[nSelections] = {nullptr};
  TH1D* hpurity[nSelections] = {nullptr};
  TH1D* hefficiency[nSelections] = {nullptr};
  TH1D* hpurity_corrected[nSelections] = {nullptr};
  TH1D* hunfolded[nSelections] = {nullptr};
  TH1D* h_oo_yield_density[nSelections] = {nullptr};
  TH1D* h_oo_yield_per_event[nSelections] = {nullptr};
  TH1D* hfinal_spectra[nSelections] = {nullptr};
  TH1D* h_raa_cent[nCentBins] = {nullptr};
  RooUnfoldResponse* response[nSelections] = {nullptr};

  int itersel[nSelections] ={3,1,1,1,1};
  load_selected_iterations(tag, itersel, nSelections);
  if (force_iter > 0) {
    for (int isel = 0; isel < nSelections; ++isel) itersel[isel] = force_iter;
  }
  std::cout << "Final spectra iterations for " << tag << ":";
  for (int isel = 0; isel < nSelections; ++isel) {
    std::cout << " " << final_selection_label(isel) << "=" << itersel[isel];
  }
  std::cout << std::endl;

  for (int isel = 0; isel < nSelections; ++isel) {
    const std::string suffix = (isel == 0) ? "" : Form("_cent%d", isel - 1);
    const std::string data_name = (isel == 0) ? "h_sub_jet_pt_calib_cent_all" : Form("h_sub_jet_pt_calib_cent_%d", isel - 1);
    const std::string purity_name = Form("h_purity%s_nominal", suffix.c_str());
    const std::string efficiency_name = Form("h_efficiency%s_nominal", suffix.c_str());
    const std::string response_name = Form("response%s_nominal", suffix.c_str());

    hdata[isel] = (TH1D*) fhistmaker->Get(data_name.c_str());
    hpurity[isel] = (TH1D*) funfold->Get(purity_name.c_str());
    hefficiency[isel] = (TH1D*) funfold->Get(efficiency_name.c_str());
    response[isel] = (RooUnfoldResponse*) funfold->Get(response_name.c_str());

    hpurity_corrected[isel] = (TH1D*) hdata[isel]->Clone(Form("hpurity_corrected%s", suffix.c_str()));
    hpurity_corrected[isel]->SetDirectory(nullptr);
    hpurity_corrected[isel]->Multiply(hpurity[isel]);

    RooUnfoldBayes unfold(response[isel], hpurity_corrected[isel], itersel[isel]);
    TH1D* htmp = (TH1D*) unfold.Hunfold();
    hunfolded[isel] = (TH1D*) htmp->Clone(Form("hunfolded%s", suffix.c_str()));
    hunfolded[isel]->SetDirectory(nullptr);
    hunfolded[isel]->Divide(hefficiency[isel]);
    hunfolded[isel]->Scale(1. / kJetEtaAcceptance);
    TH1ScaleByWidth(hunfolded[isel]);

    h_oo_yield_density[isel] = (TH1D*) hunfolded[isel]->Clone(Form("h_oo_yield_density%s", suffix.c_str()));
    h_oo_yield_density[isel]->SetDirectory(nullptr);
    h_oo_yield_per_event[isel] = (TH1D*) h_oo_yield_density[isel]->Clone(Form("h_oo_yield_per_event%s", suffix.c_str()));
    h_oo_yield_per_event[isel]->SetDirectory(nullptr);
    const double sampled_events = OOSampledEventsForSelection(isel);
    h_oo_yield_per_event[isel]->Scale(1.0 / sampled_events);

    const double taa_pb_inv_sel = OOTaaPbInvForSelection(isel);

    hunfolded[isel]->Scale(1. / OOCrossSectionNormForSelection(isel));

    hfinal_spectra[isel] = (TH1D*) h_oo_yield_per_event[isel]->Clone(Form("hfinal_spectra%s", suffix.c_str()));
    hfinal_spectra[isel]->SetDirectory(nullptr);
    hfinal_spectra[isel]->Scale(1.0 / taa_pb_inv_sel);
  }

  TH1D* h_rcp[nCentBins - 1] = {nullptr};
  TGraphErrors* g_rcp[nCentBins - 1] = {nullptr};
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    h_rcp[ic] = (TH1D*) hunfolded[ic + 1]->Clone(Form("h_rcp_%d", ic));
    h_rcp[ic]->SetDirectory(nullptr);
    h_rcp[ic]->Divide(hunfolded[nCentBins]);
    h_rcp[ic]->Scale(Ncoll[nCentBins - 1] / Ncoll[ic]);

    g_rcp[ic] = new TGraphErrors(h_rcp[ic]);
    g_rcp[ic]->SetMarkerColor(color[ic]);
    g_rcp[ic]->SetLineColor(color[ic]);
    g_rcp[ic]->SetLineWidth(2);
    g_rcp[ic]->SetMarkerStyle(kFullCircle);
    g_rcp[ic]->SetName(Form("g_rcp_%d", ic));
  }

  // RCP_lowcent: 0-20% and 20-40% divided by 40-60%
  TH1D* h_rcp_lowcent[nCentBins - 2] = {nullptr};
  for (int ic = 0; ic < nCentBins - 2; ++ic) {
    h_rcp_lowcent[ic] = (TH1D*) hunfolded[ic + 1]->Clone(Form("h_rcp_lowcent_%d", ic));
    h_rcp_lowcent[ic]->SetDirectory(nullptr);
    h_rcp_lowcent[ic]->Divide(hunfolded[nCentBins - 1]);
    h_rcp_lowcent[ic]->Scale(Ncoll[nCentBins - 2] / Ncoll[ic]);
  }

  // Source the pp baseline: nominal config (dijet0 + ptrecoweight0) uses the new
  // ppAnalysis/FinalSpectra result; other configs keep the hanpuj PPG09 backup_59.
  // Both are in pb/GeV; no nb<->pb conversion needed.
  const bool use_new_pp_xs = (!apply_reco_pt_reweight && !applyDijetCut);
  TFile *fpp = nullptr;
  TGraphAsymmErrors *gpp = nullptr;
  if (use_new_pp_xs) {
    fpp = TFile::Open("/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/ppAnalysis/FinalSpectra/final_spectrum_pp_unsub.root",
                      "READ");
    if (fpp && !fpp->IsZombie()) {
      TH1D *hpp_new = static_cast<TH1D*>(fpp->Get("h_cross_section_pp_unsub"));
      if (hpp_new) {
        // Build a TGraphAsymmErrors at bin centers 21.5..65 (bins 3..9 of the
        // truth binning, matching the RAA loop). Stat-only, symmetric errors.
        gpp = new TGraphAsymmErrors();
        gpp->SetName("g_pp_xs_new");
        int ip = 0;
        for (int b = 3; b <= 9; ++b) {
          const double x  = hpp_new->GetBinCenter(b);
          const double y  = hpp_new->GetBinContent(b);
          const double ye = hpp_new->GetBinError(b);
          gpp->SetPoint(ip, x, y);
          gpp->SetPointError(ip, 0.0, 0.0, ye, ye);
          ++ip;
        }
      }
    }
  } else {
    fpp = TFile::Open("/sphenix/user/hanpuj/CaloDataAna24_ppg09/offline/analysis_unfold_test/backup/backup_59/output_final_spectrum.root");
    if (fpp && !fpp->IsZombie()) {
      gpp = (TGraphAsymmErrors*) fpp->Get("g_r04_sphenix_result");
    }
  }
  if (!fpp || fpp->IsZombie() || !gpp) {
    std::cerr << "Failed to open pp reference for " << tag << std::endl;
    if (fpp) fpp->Close();
    fhistmaker->Close();
    funfold->Close();
    return;
  }

  TH1D* h_raa = (TH1D*) hunfolded[0]->Clone("h_raa");
  h_raa->Reset("ICES");
  h_raa->SetDirectory(nullptr);
  // RAA = sigma_OO / (A^2 * sigma_pp). A^2 = 256 is already absorbed inside
  // hunfolded[0] via OOCrossSectionNormForSelection = L * 256, so the loop
  // is just hunfolded[0] / sigma_pp with no extra factor.

  TGraphAsymmErrors *graa = new TGraphAsymmErrors();
  graa->SetName("graa");

  int ip=0;
  for(int i=0; i<h_raa->GetNbinsX(); i++){
    if(i<2 || i>=9) continue;
    int j=i-2;

    double xg = gpp->GetPointX(j);
    double centbin = h_raa->GetBinCenter(i+1);

    if(xg != centbin){
      std::cout << "bin center inconsistent... " << xg << " " <<centbin << " for i,j " << i << " , " << j << std::endl;
    }

    double yoo = hunfolded[0]->GetBinContent(i+1);   // sigma_OO / A^2 [pb/GeV]
    double yooerr = hunfolded[0]->GetBinError(i+1);
    double xbinwidth = hunfolded[0]->GetBinWidth(i+1);
    double ypp = gpp->GetPointY(j);                  // sigma_pp [pb/GeV]
    double ypperrh = gpp->GetErrorYhigh(j);
    double ypperrl = gpp->GetErrorYlow(j);
    if (!(ypp > 0.0)) continue;

    double ratio = yoo / ypp;
    double ratioerrh = DivideError(yoo,yooerr,ypp,ypperrl);
    double ratioerrl = DivideError(yoo,yooerr,ypp,ypperrh);

    h_raa->SetBinContent(i + 1, ratio);
    h_raa->SetBinError(i + 1, 0.5 * (ratioerrh + ratioerrl));
    graa->SetPoint(ip, xg, ratio);
    graa->SetPointError(ip, xbinwidth/2, xbinwidth/2, ratioerrl,ratioerrh);
    ip++;
  }

  TGraphAsymmErrors* graa_cent[nCentBins] = {nullptr};
  for (int ic = 0; ic < nCentBins; ++ic) {
    const int isel = ic + 1;
    const double taa_pb_inv = OOTaaPbInvForSelection(isel);
    graa_cent[ic] = new TGraphAsymmErrors();
    graa_cent[ic]->SetName(Form("graa_cent%d", ic));
    h_raa_cent[ic] = static_cast<TH1D*>(hfinal_spectra[isel]->Clone(Form("h_raa_cent%d", ic)));
    h_raa_cent[ic]->Reset("ICES");
    h_raa_cent[ic]->SetDirectory(nullptr);

    int ip_cent = 0;
    for (int ib = 0; ib < h_oo_yield_per_event[isel]->GetNbinsX(); ++ib) {
      if (ib < 2 || ib >= 9) continue;
      const int ipp = ib - 2;

      const double xg = gpp->GetPointX(ipp);
      const double xbincenter = h_oo_yield_per_event[isel]->GetBinCenter(ib + 1);
      if (xg != xbincenter) {
        std::cout << "central RAA bin center inconsistent... " << xg << " " << xbincenter
                  << " for ib,ipp " << ib << " , " << ipp << std::endl;
      }

      const double yoo = h_oo_yield_per_event[isel]->GetBinContent(ib + 1);
      const double yooerr = h_oo_yield_per_event[isel]->GetBinError(ib + 1);
      const double xbinwidth = h_oo_yield_per_event[isel]->GetBinWidth(ib + 1);
      const double ypp = gpp->GetPointY(ipp);
      const double ypperrh = gpp->GetErrorYhigh(ipp);
      const double ypperrl = gpp->GetErrorYlow(ipp);
      const double denom = taa_pb_inv * ypp;
      if (denom <= 0.0) continue;

      const double ratio = yoo / denom;
      const double ratioerrh = DivideError(yoo, yooerr, ypp, ypperrl) / taa_pb_inv;
      const double ratioerrl = DivideError(yoo, yooerr, ypp, ypperrh) / taa_pb_inv;

      h_raa_cent[ic]->SetBinContent(ib + 1, ratio);
      h_raa_cent[ic]->SetBinError(ib + 1, 0.5 * (ratioerrh + ratioerrl));
      graa_cent[ic]->SetPoint(ip_cent, xg, ratio);
      graa_cent[ic]->SetPointError(ip_cent, xbinwidth / 2.0, xbinwidth / 2.0, ratioerrl, ratioerrh);
      ++ip_cent;
    }
  }

  const std::string fout_name = append_suffix_to_stem("final_spectra_OO", tag, output_suffix);
  TFile* fout = TFile::Open(Form("%s.root", fout_name.c_str()), "RECREATE");
  if (fout && !fout->IsZombie()) {
    for (int isel = 0; isel < nSelections; ++isel) {
      const std::string suffix = (isel == 0) ? "" : Form("_cent%d", isel - 1);
      TParameter<int>(Form("selected_iter%s", suffix.c_str()), itersel[isel]).Write();
      TParameter<int>(Form("selected_iter_total_metric_bin3to9%s", suffix.c_str()), itersel[isel]).Write();
      h_oo_yield_density[isel]->Write(Form("h_oo_yield_density%s", suffix.c_str()));
      h_oo_yield_per_event[isel]->Write(Form("h_oo_yield_per_event%s", suffix.c_str()));
      hunfolded[isel]->Write(Form("h_final_unfolded%s", suffix.c_str()));
      hunfolded[isel]->Write(Form("h_cross_section%s", suffix.c_str()));
      hfinal_spectra[isel]->Write(Form("h_final_unfolded_normalized%s", suffix.c_str()));
      hfinal_spectra[isel]->Write(Form("h_taa_normalized_spectrum%s", suffix.c_str()));
    }
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      h_rcp[ic]->Write(Form("h_rcp_%d", ic));
      g_rcp[ic]->Write(Form("g_rcp_%d", ic));
    }
    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      h_rcp_lowcent[ic]->Write(Form("h_rcp_lowcent_%d", ic));
    }
    h_raa->Write("h_raa");
    graa->Write("graa");
    for (int ic = 0; ic < nCentBins; ++ic) {
      h_raa_cent[ic]->Write(Form("h_raa_cent%d", ic));
      graa_cent[ic]->Write(Form("graa_cent%d", ic));
    }
    TParameter<int>("forced_iter", force_iter).Write();
    TParameter<int>("uses_total_metric_bin3to9", 1).Write();
    fout->Close();
  }

  fhistmaker->Close();
  funfold->Close();
  fpp->Close();
}
