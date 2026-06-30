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
#include "../Headers/bootstrap_utils.h"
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
    const std::string new_iter_file = Form("../Unfolding/itertotal_%s_bin3to8.root", tag.c_str());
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

void get_final_spectra(bool apply_reco_pt_reweight = true, bool applyDijetCut = true,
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
  TH1DBootstrap* hunfolded_bs[nSelections] = {nullptr};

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

    // cent3 (60-80%) pT=33 GeV bin: low-stats single-event artifact in unfolding
    // response purity drops it from ~0.98 to ~0.94. Substitute with inclusive
    // (all) value at the same bin, matching the upstream dijet-eff substitution.
    if (isel == 4 /* cent3 */ && hpurity[isel] && hpurity[0] /* all */
        && hpurity[isel]->GetNbinsX() >= 4) {
      std::cout << "get_final_spectra: substituting cent3 pT=33 GeV unfolding purity with inclusive "
                << "(was " << hpurity[isel]->GetBinContent(4)
                << ", new " << hpurity[0]->GetBinContent(4) << ")" << std::endl;
      hpurity[isel]->SetBinContent(4, hpurity[0]->GetBinContent(4));
      hpurity[isel]->SetBinError  (4, hpurity[0]->GetBinError(4));
    }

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

    // --- Bootstrap stat-unc: unfold 1000 replicas + nominal, repack into TH1DBootstrap,
    // --- SetErrBootstrapRMS, stamp errors onto hunfolded[isel] before downstream clones.
    {
      const std::string bs_name = (isel == 0)
          ? std::string("h_sub_jet_pt_calib_cent_all_bs")
          : Form("h_sub_jet_pt_calib_cent_%d_bs", isel - 1);
      TH1DBootstrap* hdata_bs = (TH1DBootstrap*) fhistmaker->Get(bs_name.c_str());
      if (hdata_bs) {
        // Apply same purity correction as nominal to nominal + all replicas
        MultiplyBootstrapByTH1(hdata_bs, hpurity[isel]);

        auto unfold_to_truth = [&](TH1D* hin, const char* outname) -> TH1D* {
          RooUnfoldBayes u(response[isel], hin, itersel[isel]);
          TH1D* hres = (TH1D*) u.Hunfold();
          TH1D* hout = (TH1D*) hres->Clone(outname);
          hout->SetDirectory(nullptr);
          hout->Divide(hefficiency[isel]);
          hout->Scale(1. / kJetEtaAcceptance);
          TH1ScaleByWidth(hout);
          return hout;
        };

        TH1D* h_bs_nom = unfold_to_truth(
            (TH1D*) hdata_bs->GetNominal(),
            Form("hunfolded%s_bs_nom_tmp", suffix.c_str()));
        const int nrep = hdata_bs->GetNReplica();
        TH1D** h_bs_reps = new TH1D*[nrep];
        for (int r = 0; r < nrep; ++r) {
          h_bs_reps[r] = unfold_to_truth(
              (TH1D*) hdata_bs->GetReplica(r),
              Form("hunfolded%s_bs_rep_%d_tmp", suffix.c_str(), r));
        }

        hunfolded_bs[isel] = new TH1DBootstrap(
            Form("hunfolded%s_bs", suffix.c_str()), "",
            h_bs_nom, h_bs_reps, nrep);

        hunfolded_bs[isel]->SetErrBootstrapRMS();

        // Stamp bootstrap-RMS errors onto hunfolded[isel] BEFORE downstream clones
        TH1D* h_bs_nom_post = (TH1D*) hunfolded_bs[isel]->GetNominal();
        for (int b = 1; b <= hunfolded[isel]->GetNbinsX(); ++b) {
          hunfolded[isel]->SetBinError(b, h_bs_nom_post->GetBinError(b));
        }
      } else {
        std::cerr << "Bootstrap input missing for " << bs_name << "; keeping RooUnfold errors." << std::endl;
      }
    }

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

  // Scale bootstrap (currently pre-xsection, matching hunfolded at line 145 state)
  // to match hunfolded post-line-156 (xsection-scaled). Applies to nominal + all replicas.
  for (int isel = 0; isel < nSelections; ++isel) {
    if (!hunfolded_bs[isel]) continue;
    hunfolded_bs[isel]->Scale(1. / OOCrossSectionNormForSelection(isel));
  }

  // R_CP via replica-wise division: numerator replica r / denominator replica r.
  // Builds a TH1DBootstrap of ratios; SetErrBootstrapRMS gives the correct correlated stat err.
  TH1DBootstrap* h_rcp_bs[nCentBins - 1] = {nullptr};
  TH1D* h_rcp[nCentBins - 1] = {nullptr};
  TGraphErrors* g_rcp[nCentBins - 1] = {nullptr};
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    if (hunfolded_bs[ic + 1] && hunfolded_bs[nCentBins]) {
      const double scale_ncoll = Ncoll[nCentBins - 1] / Ncoll[ic];
      TH1D* h_num_nom = (TH1D*) hunfolded_bs[ic + 1]->GetNominal();
      TH1D* h_den_nom = (TH1D*) hunfolded_bs[nCentBins]->GetNominal();

      TH1D* h_rcp_nom = (TH1D*) h_num_nom->Clone(Form("h_rcp_%d_nom_tmp", ic));
      h_rcp_nom->SetDirectory(nullptr);
      h_rcp_nom->Divide(h_den_nom);
      h_rcp_nom->Scale(scale_ncoll);

      const int nrep = hunfolded_bs[ic + 1]->GetNReplica();
      TH1D** h_rcp_reps = new TH1D*[nrep];
      for (int r = 0; r < nrep; ++r) {
        TH1D* h_num_r = (TH1D*) hunfolded_bs[ic + 1]->GetReplica(r);
        TH1D* h_den_r = (TH1D*) hunfolded_bs[nCentBins]->GetReplica(r);
        h_rcp_reps[r] = (TH1D*) h_num_r->Clone(Form("h_rcp_%d_rep_%d_tmp", ic, r));
        h_rcp_reps[r]->SetDirectory(nullptr);
        h_rcp_reps[r]->Divide(h_den_r);
        h_rcp_reps[r]->Scale(scale_ncoll);
      }

      h_rcp_bs[ic] = new TH1DBootstrap(
          Form("h_rcp_%d_bs", ic), "",
          h_rcp_nom, h_rcp_reps, nrep);
      h_rcp_bs[ic]->SetErrBootstrapRMS();

      h_rcp[ic] = (TH1D*) ((TH1D*) h_rcp_bs[ic]->GetNominal())->Clone(Form("h_rcp_%d", ic));
      h_rcp[ic]->SetDirectory(nullptr);
    } else {
      h_rcp[ic] = (TH1D*) hunfolded[ic + 1]->Clone(Form("h_rcp_%d", ic));
      h_rcp[ic]->SetDirectory(nullptr);
      h_rcp[ic]->Divide(hunfolded[nCentBins]);
      h_rcp[ic]->Scale(Ncoll[nCentBins - 1] / Ncoll[ic]);
    }

    g_rcp[ic] = new TGraphErrors(h_rcp[ic]);
    g_rcp[ic]->SetMarkerColor(color[ic]);
    g_rcp[ic]->SetLineColor(color[ic]);
    g_rcp[ic]->SetLineWidth(2);
    g_rcp[ic]->SetMarkerStyle(kFullCircle);
    g_rcp[ic]->SetName(Form("g_rcp_%d", ic));
  }

  // RCP_lowcent: 0-20% and 20-40% divided by 40-60% — same replica-wise pattern
  TH1DBootstrap* h_rcp_lowcent_bs[nCentBins - 2] = {nullptr};
  TH1D* h_rcp_lowcent[nCentBins - 2] = {nullptr};
  for (int ic = 0; ic < nCentBins - 2; ++ic) {
    if (hunfolded_bs[ic + 1] && hunfolded_bs[nCentBins - 1]) {
      const double scale_ncoll = Ncoll[nCentBins - 2] / Ncoll[ic];
      TH1D* h_num_nom = (TH1D*) hunfolded_bs[ic + 1]->GetNominal();
      TH1D* h_den_nom = (TH1D*) hunfolded_bs[nCentBins - 1]->GetNominal();

      TH1D* h_low_nom = (TH1D*) h_num_nom->Clone(Form("h_rcp_lowcent_%d_nom_tmp", ic));
      h_low_nom->SetDirectory(nullptr);
      h_low_nom->Divide(h_den_nom);
      h_low_nom->Scale(scale_ncoll);

      const int nrep = hunfolded_bs[ic + 1]->GetNReplica();
      TH1D** h_low_reps = new TH1D*[nrep];
      for (int r = 0; r < nrep; ++r) {
        TH1D* h_num_r = (TH1D*) hunfolded_bs[ic + 1]->GetReplica(r);
        TH1D* h_den_r = (TH1D*) hunfolded_bs[nCentBins - 1]->GetReplica(r);
        h_low_reps[r] = (TH1D*) h_num_r->Clone(Form("h_rcp_lowcent_%d_rep_%d_tmp", ic, r));
        h_low_reps[r]->SetDirectory(nullptr);
        h_low_reps[r]->Divide(h_den_r);
        h_low_reps[r]->Scale(scale_ncoll);
      }

      h_rcp_lowcent_bs[ic] = new TH1DBootstrap(
          Form("h_rcp_lowcent_%d_bs", ic), "",
          h_low_nom, h_low_reps, nrep);
      h_rcp_lowcent_bs[ic]->SetErrBootstrapRMS();

      h_rcp_lowcent[ic] = (TH1D*) ((TH1D*) h_rcp_lowcent_bs[ic]->GetNominal())->Clone(Form("h_rcp_lowcent_%d", ic));
      h_rcp_lowcent[ic]->SetDirectory(nullptr);
    } else {
      h_rcp_lowcent[ic] = (TH1D*) hunfolded[ic + 1]->Clone(Form("h_rcp_lowcent_%d", ic));
      h_rcp_lowcent[ic]->SetDirectory(nullptr);
      h_rcp_lowcent[ic]->Divide(hunfolded[nCentBins - 1]);
      h_rcp_lowcent[ic]->Scale(Ncoll[nCentBins - 2] / Ncoll[ic]);
    }
  }

  // Source the pp baseline:
  //   output_suffix == "_pp_unsub"  → new ppAnalysis unsub result
  //   use_new_pp_xs == true         → new ppAnalysis sub result
  //   otherwise                     → hanpuj PPG09 backup_59
  // All in pb/GeV; no nb<->pb conversion needed.
  const std::string suffix = (output_suffix && output_suffix[0] != '\0') ? output_suffix : "";
  const bool wants_pp_unsub = (suffix == "_pp_unsub");
  const bool use_new_pp_xs = true;   // use new ppAnalysis/FinalSpectra sub result as pp baseline
  TFile *fpp = nullptr;
  TGraphAsymmErrors *gpp = nullptr;
  auto build_gpp_from_pp_hist = [&](const char* hname) {
    TH1D *hpp_new = static_cast<TH1D*>(fpp->Get(hname));
    if (!hpp_new) return;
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
  };
  if (wants_pp_unsub) {
    fpp = TFile::Open("/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/ppAnalysis/FinalSpectra/final_spectrum_pp_unsub.root",
                      "READ");
    if (fpp && !fpp->IsZombie()) build_gpp_from_pp_hist("h_cross_section_pp_unsub");
  } else if (use_new_pp_xs) {
    fpp = TFile::Open("/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/ppAnalysis/FinalSpectra/final_spectrum_pp.root",
                      "READ");
    if (fpp && !fpp->IsZombie()) build_gpp_from_pp_hist("h_cross_section_pp");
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
      TParameter<int>(Form("selected_iter_total_metric_bin3to8%s", suffix.c_str()), itersel[isel]).Write();
      h_oo_yield_density[isel]->Write(Form("h_oo_yield_density%s", suffix.c_str()));
      h_oo_yield_per_event[isel]->Write(Form("h_oo_yield_per_event%s", suffix.c_str()));
      hunfolded[isel]->Write(Form("h_final_unfolded%s", suffix.c_str()));
      hunfolded[isel]->Write(Form("h_cross_section%s", suffix.c_str()));
      hfinal_spectra[isel]->Write(Form("h_final_unfolded_normalized%s", suffix.c_str()));
      hfinal_spectra[isel]->Write(Form("h_taa_normalized_spectrum%s", suffix.c_str()));
      if (hunfolded_bs[isel]) hunfolded_bs[isel]->Write(Form("hunfolded%s_bs", suffix.c_str()));
    }
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      h_rcp[ic]->Write(Form("h_rcp_%d", ic));
      g_rcp[ic]->Write(Form("g_rcp_%d", ic));
      if (h_rcp_bs[ic]) h_rcp_bs[ic]->Write(Form("h_rcp_%d_bs", ic));
    }
    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      h_rcp_lowcent[ic]->Write(Form("h_rcp_lowcent_%d", ic));
      if (h_rcp_lowcent_bs[ic]) h_rcp_lowcent_bs[ic]->Write(Form("h_rcp_lowcent_%d_bs", ic));
    }
    h_raa->Write("h_raa");
    graa->Write("graa");
    for (int ic = 0; ic < nCentBins; ++ic) {
      h_raa_cent[ic]->Write(Form("h_raa_cent%d", ic));
      graa_cent[ic]->Write(Form("graa_cent%d", ic));
    }
    TParameter<int>("forced_iter", force_iter).Write();
    TParameter<int>("uses_total_metric_bin3to8", 1).Write();
    fout->Close();
  }

  fhistmaker->Close();
  funfold->Close();
  fpp->Close();
}
