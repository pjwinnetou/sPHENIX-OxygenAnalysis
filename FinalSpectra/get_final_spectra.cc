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
#include "../Headers/jettreesetup.h"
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

  void load_selected_iterations(const std::string& tag, const char* rSuffix, int* itersel, const int nSelections)
  {
    const std::string new_iter_file = Form("../Unfolding/itertotal_%s_bin4to9.root", tag.c_str());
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
      const std::string pname = use_new_metric
                                    ? Form("selected_iter_total_metric_%s_%s", slabel, rSuffix)
                                    : Form("selected_iter_nolastbin_pvalue_%s_%s", slabel, rSuffix);
      TParameter<int>* piter = static_cast<TParameter<int>*>(fiter->Get(pname.c_str()));
      if (!piter) {
        std::cerr << "Missing selected iteration for " << slabel << " " << rSuffix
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
  TH1D* hdata[kNR][nSelections] = {{nullptr}};
  TH1D* hpurity[kNR][nSelections] = {{nullptr}};
  TH1D* hefficiency[kNR][nSelections] = {{nullptr}};
  TH1D* hpurity_corrected[kNR][nSelections] = {{nullptr}};
  TH1D* hunfolded[kNR][nSelections] = {{nullptr}};
  TH1D* h_oo_yield_density[kNR][nSelections] = {{nullptr}};
  TH1D* h_oo_yield_per_event[kNR][nSelections] = {{nullptr}};
  TH1D* hfinal_spectra[kNR][nSelections] = {{nullptr}};
  TH1D* h_raa_cent[kNR][nCentBins] = {{nullptr}};
  RooUnfoldResponse* response[kNR][nSelections] = {{nullptr}};
  TH1DBootstrap* hunfolded_bs[kNR][nSelections] = {{nullptr}};

  int itersel[kNR][nSelections];
  for (int r = 0; r < kNR; ++r) {
    itersel[r][0] = 3;
    for (int isel = 1; isel < nSelections; ++isel) itersel[r][isel] = 1;
    load_selected_iterations(tag, kJetRSuffix[r], itersel[r], nSelections);
    if (force_iter > 0) {
      for (int isel = 0; isel < nSelections; ++isel) itersel[r][isel] = force_iter;
    }
    std::cout << "Final spectra iterations for " << tag << " " << kJetRSuffix[r] << ":";
    for (int isel = 0; isel < nSelections; ++isel) {
      std::cout << " " << final_selection_label(isel) << "=" << itersel[r][isel];
    }
    std::cout << std::endl;
  }

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int isel = 0; isel < nSelections; ++isel) {
      const std::string suffix = (isel == 0) ? "" : Form("_cent%d", isel - 1);
      const std::string data_name = (isel == 0) ? Form("h_sub_jet_pt_calib_cent_all_%s", rs)
                                                : Form("h_sub_jet_pt_calib_cent_%d_%s", isel - 1, rs);
      const std::string purity_name = Form("h_purity%s_nominal_%s", suffix.c_str(), rs);
      const std::string efficiency_name = Form("h_efficiency%s_nominal_%s", suffix.c_str(), rs);
      const std::string response_name = Form("response%s_nominal_%s", suffix.c_str(), rs);

      hdata[r][isel] = (TH1D*) fhistmaker->Get(data_name.c_str());
      hpurity[r][isel] = (TH1D*) funfold->Get(purity_name.c_str());
      hefficiency[r][isel] = (TH1D*) funfold->Get(efficiency_name.c_str());
      response[r][isel] = (RooUnfoldResponse*) funfold->Get(response_name.c_str());

      if (isel == 4 /* cent3 */ && hpurity[r][isel] && hpurity[r][0] /* all */
          && hpurity[r][isel]->GetNbinsX() >= 4) {
        std::cout << "get_final_spectra: substituting cent3 pT=33 GeV unfolding purity with inclusive "
                  << rs << " (was " << hpurity[r][isel]->GetBinContent(4)
                  << ", new " << hpurity[r][0]->GetBinContent(4) << ")" << std::endl;
        hpurity[r][isel]->SetBinContent(4, hpurity[r][0]->GetBinContent(4));
        hpurity[r][isel]->SetBinError  (4, hpurity[r][0]->GetBinError(4));
      }

      hpurity_corrected[r][isel] = (TH1D*) hdata[r][isel]->Clone(Form("hpurity_corrected%s_%s", suffix.c_str(), rs));
      hpurity_corrected[r][isel]->SetDirectory(nullptr);
      hpurity_corrected[r][isel]->Multiply(hpurity[r][isel]);

      RooUnfoldBayes unfold(response[r][isel], hpurity_corrected[r][isel], itersel[r][isel]);
      TH1D* htmp = (TH1D*) unfold.Hunfold();
      hunfolded[r][isel] = (TH1D*) htmp->Clone(Form("hunfolded%s_%s", suffix.c_str(), rs));
      hunfolded[r][isel]->SetDirectory(nullptr);
      hunfolded[r][isel]->Divide(hefficiency[r][isel]);
      hunfolded[r][isel]->Scale(1. / kJetEtaAcceptance);
      TH1ScaleByWidth(hunfolded[r][isel]);

      {
        const std::string bs_name = (isel == 0)
            ? Form("h_sub_jet_pt_calib_cent_all_bs_%s", rs)
            : Form("h_sub_jet_pt_calib_cent_%d_bs_%s", isel - 1, rs);
        TH1DBootstrap* hdata_bs = (TH1DBootstrap*) fhistmaker->Get(bs_name.c_str());
        if (hdata_bs) {
          MultiplyBootstrapByTH1(hdata_bs, hpurity[r][isel]);

          auto unfold_to_truth = [&](TH1D* hin, const char* outname) -> TH1D* {
            RooUnfoldBayes u(response[r][isel], hin, itersel[r][isel]);
            TH1D* hres = (TH1D*) u.Hunfold();
            TH1D* hout = (TH1D*) hres->Clone(outname);
            hout->SetDirectory(nullptr);
            hout->Divide(hefficiency[r][isel]);
            hout->Scale(1. / kJetEtaAcceptance);
            TH1ScaleByWidth(hout);
            return hout;
          };

          TH1D* h_bs_nom = unfold_to_truth(
              (TH1D*) hdata_bs->GetNominal(),
              Form("hunfolded%s_%s_bs_nom_tmp", suffix.c_str(), rs));
          const int nrep = hdata_bs->GetNReplica();
          TH1D** h_bs_reps = new TH1D*[nrep];
          for (int r2 = 0; r2 < nrep; ++r2) {
            h_bs_reps[r2] = unfold_to_truth(
                (TH1D*) hdata_bs->GetReplica(r2),
                Form("hunfolded%s_%s_bs_rep_%d_tmp", suffix.c_str(), rs, r2));
          }

          hunfolded_bs[r][isel] = new TH1DBootstrap(
              Form("hunfolded%s_bs_%s", suffix.c_str(), rs), "",
              h_bs_nom, h_bs_reps, nrep);

          hunfolded_bs[r][isel]->SetErrBootstrapRMS();

          TH1D* h_bs_nom_post = (TH1D*) hunfolded_bs[r][isel]->GetNominal();
          for (int b = 1; b <= hunfolded[r][isel]->GetNbinsX(); ++b) {
            hunfolded[r][isel]->SetBinError(b, h_bs_nom_post->GetBinError(b));
          }
        } else {
          std::cerr << "Bootstrap input missing for " << bs_name << "; keeping RooUnfold errors." << std::endl;
        }
      }

      h_oo_yield_density[r][isel] = (TH1D*) hunfolded[r][isel]->Clone(Form("h_oo_yield_density%s_%s", suffix.c_str(), rs));
      h_oo_yield_density[r][isel]->SetDirectory(nullptr);
      h_oo_yield_per_event[r][isel] = (TH1D*) h_oo_yield_density[r][isel]->Clone(Form("h_oo_yield_per_event%s_%s", suffix.c_str(), rs));
      h_oo_yield_per_event[r][isel]->SetDirectory(nullptr);
      const double sampled_events = OOSampledEventsForSelection(isel);
      h_oo_yield_per_event[r][isel]->Scale(1.0 / sampled_events);

      const double taa_pb_inv_sel = OOTaaPbInvForSelection(isel);

      hunfolded[r][isel]->Scale(1. / OOCrossSectionNormForSelection(isel));

      hfinal_spectra[r][isel] = (TH1D*) h_oo_yield_per_event[r][isel]->Clone(Form("hfinal_spectra%s_%s", suffix.c_str(), rs));
      hfinal_spectra[r][isel]->SetDirectory(nullptr);
      hfinal_spectra[r][isel]->Scale(1.0 / taa_pb_inv_sel);
    }

    for (int isel = 0; isel < nSelections; ++isel) {
      if (!hunfolded_bs[r][isel]) continue;
      hunfolded_bs[r][isel]->Scale(1. / OOCrossSectionNormForSelection(isel));
    }
  }

  TH1DBootstrap* h_rcp_bs[kNR][nCentBins - 1] = {{nullptr}};
  TH1D* h_rcp[kNR][nCentBins - 1] = {{nullptr}};
  TGraphErrors* g_rcp[kNR][nCentBins - 1] = {{nullptr}};
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      if (hunfolded_bs[r][ic + 1] && hunfolded_bs[r][nCentBins]) {
        const double scale_ncoll = Ncoll[nCentBins - 1] / Ncoll[ic];
        TH1D* h_num_nom = (TH1D*) hunfolded_bs[r][ic + 1]->GetNominal();
        TH1D* h_den_nom = (TH1D*) hunfolded_bs[r][nCentBins]->GetNominal();

        TH1D* h_rcp_nom = (TH1D*) h_num_nom->Clone(Form("h_rcp_%d_nom_tmp_%s", ic, rs));
        h_rcp_nom->SetDirectory(nullptr);
        h_rcp_nom->Divide(h_den_nom);
        h_rcp_nom->Scale(scale_ncoll);

        const int nrep = hunfolded_bs[r][ic + 1]->GetNReplica();
        TH1D** h_rcp_reps = new TH1D*[nrep];
        for (int r2 = 0; r2 < nrep; ++r2) {
          TH1D* h_num_r = (TH1D*) hunfolded_bs[r][ic + 1]->GetReplica(r2);
          TH1D* h_den_r = (TH1D*) hunfolded_bs[r][nCentBins]->GetReplica(r2);
          h_rcp_reps[r2] = (TH1D*) h_num_r->Clone(Form("h_rcp_%d_rep_%d_tmp_%s", ic, r2, rs));
          h_rcp_reps[r2]->SetDirectory(nullptr);
          h_rcp_reps[r2]->Divide(h_den_r);
          h_rcp_reps[r2]->Scale(scale_ncoll);
        }

        h_rcp_bs[r][ic] = new TH1DBootstrap(
            Form("h_rcp_%d_bs_%s", ic, rs), "",
            h_rcp_nom, h_rcp_reps, nrep);
        h_rcp_bs[r][ic]->SetErrBootstrapRMS();

        h_rcp[r][ic] = (TH1D*) ((TH1D*) h_rcp_bs[r][ic]->GetNominal())->Clone(Form("h_rcp_%d_%s", ic, rs));
        h_rcp[r][ic]->SetDirectory(nullptr);
      } else {
        h_rcp[r][ic] = (TH1D*) hunfolded[r][ic + 1]->Clone(Form("h_rcp_%d_%s", ic, rs));
        h_rcp[r][ic]->SetDirectory(nullptr);
        h_rcp[r][ic]->Divide(hunfolded[r][nCentBins]);
        h_rcp[r][ic]->Scale(Ncoll[nCentBins - 1] / Ncoll[ic]);
      }

      g_rcp[r][ic] = new TGraphErrors(h_rcp[r][ic]);
      g_rcp[r][ic]->SetMarkerColor(color[ic]);
      g_rcp[r][ic]->SetLineColor(color[ic]);
      g_rcp[r][ic]->SetLineWidth(2);
      g_rcp[r][ic]->SetMarkerStyle(kFullCircle);
      g_rcp[r][ic]->SetName(Form("g_rcp_%d_%s", ic, rs));
    }
  }

  TH1DBootstrap* h_rcp_lowcent_bs[kNR][nCentBins - 2] = {{nullptr}};
  TH1D* h_rcp_lowcent[kNR][nCentBins - 2] = {{nullptr}};
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      if (hunfolded_bs[r][ic + 1] && hunfolded_bs[r][nCentBins - 1]) {
        const double scale_ncoll = Ncoll[nCentBins - 2] / Ncoll[ic];
        TH1D* h_num_nom = (TH1D*) hunfolded_bs[r][ic + 1]->GetNominal();
        TH1D* h_den_nom = (TH1D*) hunfolded_bs[r][nCentBins - 1]->GetNominal();

        TH1D* h_low_nom = (TH1D*) h_num_nom->Clone(Form("h_rcp_lowcent_%d_nom_tmp_%s", ic, rs));
        h_low_nom->SetDirectory(nullptr);
        h_low_nom->Divide(h_den_nom);
        h_low_nom->Scale(scale_ncoll);

        const int nrep = hunfolded_bs[r][ic + 1]->GetNReplica();
        TH1D** h_low_reps = new TH1D*[nrep];
        for (int r2 = 0; r2 < nrep; ++r2) {
          TH1D* h_num_r = (TH1D*) hunfolded_bs[r][ic + 1]->GetReplica(r2);
          TH1D* h_den_r = (TH1D*) hunfolded_bs[r][nCentBins - 1]->GetReplica(r2);
          h_low_reps[r2] = (TH1D*) h_num_r->Clone(Form("h_rcp_lowcent_%d_rep_%d_tmp_%s", ic, r2, rs));
          h_low_reps[r2]->SetDirectory(nullptr);
          h_low_reps[r2]->Divide(h_den_r);
          h_low_reps[r2]->Scale(scale_ncoll);
        }

        h_rcp_lowcent_bs[r][ic] = new TH1DBootstrap(
            Form("h_rcp_lowcent_%d_bs_%s", ic, rs), "",
            h_low_nom, h_low_reps, nrep);
        h_rcp_lowcent_bs[r][ic]->SetErrBootstrapRMS();

        h_rcp_lowcent[r][ic] = (TH1D*) ((TH1D*) h_rcp_lowcent_bs[r][ic]->GetNominal())->Clone(Form("h_rcp_lowcent_%d_%s", ic, rs));
        h_rcp_lowcent[r][ic]->SetDirectory(nullptr);
      } else {
        h_rcp_lowcent[r][ic] = (TH1D*) hunfolded[r][ic + 1]->Clone(Form("h_rcp_lowcent_%d_%s", ic, rs));
        h_rcp_lowcent[r][ic]->SetDirectory(nullptr);
        h_rcp_lowcent[r][ic]->Divide(hunfolded[r][nCentBins - 1]);
        h_rcp_lowcent[r][ic]->Scale(Ncoll[nCentBins - 2] / Ncoll[ic]);
      }
    }
  }

  const std::string suffix = (output_suffix && output_suffix[0] != '\0') ? output_suffix : "";
  const bool wants_pp_unsub = (suffix == "_pp_unsub");
  const bool use_new_pp_xs = true;
  TFile *fpp = nullptr;
  TGraphAsymmErrors *gpp[kNR] = {nullptr};
  auto build_gpp_from_pp_hist = [&](int r, const char* hstem) {
    const char* rs = kJetRSuffix[r];
    TH1D *hpp_new = static_cast<TH1D*>(fpp->Get(Form("%s_%s", hstem, rs)));
    if (!hpp_new) {
      hpp_new = static_cast<TH1D*>(fpp->Get(hstem));
    }
    if (!hpp_new) return;
    gpp[r] = new TGraphAsymmErrors();
    gpp[r]->SetName(Form("g_pp_xs_new_%s", rs));
    int ip = 0;
    for (int b = 1; b <= hpp_new->GetNbinsX(); ++b) {
      if (hpp_new->GetXaxis()->GetBinLowEdge(b) < 19.0 - 1e-6 || hpp_new->GetXaxis()->GetBinUpEdge(b) > 70.0 + 1e-6) continue;
      const double x  = hpp_new->GetBinCenter(b);
      const double y  = hpp_new->GetBinContent(b);
      const double ye = hpp_new->GetBinError(b);
      gpp[r]->SetPoint(ip, x, y);
      gpp[r]->SetPointError(ip, 0.0, 0.0, ye, ye);
      ++ip;
    }
  };
  if (wants_pp_unsub) {
    fpp = TFile::Open("/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/ppAnalysis/FinalSpectra/final_spectrum_pp_unsub.root",
                      "READ");
    if (fpp && !fpp->IsZombie()) {
      for (int r = 0; r < kNR; ++r) build_gpp_from_pp_hist(r, "h_cross_section_pp_unsub");
    }
  } else if (use_new_pp_xs) {
    fpp = TFile::Open("/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/ppAnalysis/FinalSpectra/final_spectrum_pp.root",
                      "READ");
    if (fpp && !fpp->IsZombie()) {
      for (int r = 0; r < kNR; ++r) build_gpp_from_pp_hist(r, "h_cross_section_pp");
    }
  } else {
    fpp = TFile::Open("/sphenix/user/hanpuj/CaloDataAna24_ppg09/offline/analysis_unfold_test/backup/backup_59/output_final_spectrum.root");
    if (fpp && !fpp->IsZombie()) {
      for (int r = 0; r < kNR; ++r) {
        if (std::string(kJetRSuffix[r]) == "r04") {
          gpp[r] = (TGraphAsymmErrors*) fpp->Get("g_r04_sphenix_result");
        }
      }
    }
  }
  bool have_any_gpp = false;
  for (int r = 0; r < kNR; ++r) if (gpp[r]) { have_any_gpp = true; break; }
  if (!fpp || fpp->IsZombie() || !have_any_gpp) {
    std::cerr << "Failed to open pp reference for " << tag << std::endl;
    if (fpp) fpp->Close();
    fhistmaker->Close();
    funfold->Close();
    return;
  }

  TH1D* h_raa[kNR] = {nullptr};
  TGraphAsymmErrors *graa[kNR] = {nullptr};
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    if (!gpp[r]) continue;
    h_raa[r] = (TH1D*) hunfolded[r][0]->Clone(Form("h_raa_%s", rs));
    h_raa[r]->Reset("ICES");
    h_raa[r]->SetDirectory(nullptr);

    graa[r] = new TGraphAsymmErrors();
    graa[r]->SetName(Form("graa_%s", rs));

    int ip=0;
    for(int i=0; i<h_raa[r]->GetNbinsX(); i++){
      if(i<3 || i>=10) continue;
      int j=i-3;

      double xg = gpp[r]->GetPointX(j);
      double centbin = h_raa[r]->GetBinCenter(i+1);

      if(xg != centbin){
        std::cout << "bin center inconsistent... " << xg << " " <<centbin << " for i,j " << i << " , " << j << " " << rs << std::endl;
      }

      double yoo = h_oo_yield_per_event[r][0]->GetBinContent(i+1);   // 1/N_MB dN/dpt [1/GeV]
      double yooerr = h_oo_yield_per_event[r][0]->GetBinError(i+1);
      double xbinwidth = h_oo_yield_per_event[r][0]->GetBinWidth(i+1);
      double ypp = gpp[r]->GetPointY(j);                  // sigma_pp [pb/GeV]
      double ypperrh = gpp[r]->GetErrorYhigh(j);
      double ypperrl = gpp[r]->GetErrorYlow(j);
      if (!(ypp > 0.0)) continue;
      const double taa_pb_inv_incl = OOTaaPbInvForSelection(0);
      if (!(taa_pb_inv_incl > 0.0)) continue;

      double ratio = yoo / (taa_pb_inv_incl * ypp);
      double ratioerrh = DivideError(yoo,yooerr,ypp,ypperrl) / taa_pb_inv_incl;
      double ratioerrl = DivideError(yoo,yooerr,ypp,ypperrh) / taa_pb_inv_incl;

      h_raa[r]->SetBinContent(i + 1, ratio);
      h_raa[r]->SetBinError(i + 1, 0.5 * (ratioerrh + ratioerrl));
      graa[r]->SetPoint(ip, xg, ratio);
      graa[r]->SetPointError(ip, xbinwidth/2, xbinwidth/2, ratioerrl,ratioerrh);
      ip++;
    }
  }

  TGraphAsymmErrors* graa_cent[kNR][nCentBins] = {{nullptr}};
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    if (!gpp[r]) continue;
    for (int ic = 0; ic < nCentBins; ++ic) {
      const int isel = ic + 1;
      const double taa_pb_inv = OOTaaPbInvForSelection(isel);
      graa_cent[r][ic] = new TGraphAsymmErrors();
      graa_cent[r][ic]->SetName(Form("graa_cent%d_%s", ic, rs));
      h_raa_cent[r][ic] = static_cast<TH1D*>(hfinal_spectra[r][isel]->Clone(Form("h_raa_cent%d_%s", ic, rs)));
      h_raa_cent[r][ic]->Reset("ICES");
      h_raa_cent[r][ic]->SetDirectory(nullptr);

      int ip_cent = 0;
      for (int ib = 0; ib < h_oo_yield_per_event[r][isel]->GetNbinsX(); ++ib) {
        if (ib < 3 || ib >= 10) continue;
        const int ipp = ib - 3;

        const double xg = gpp[r]->GetPointX(ipp);
        const double xbincenter = h_oo_yield_per_event[r][isel]->GetBinCenter(ib + 1);
        if (xg != xbincenter) {
          std::cout << "central RAA bin center inconsistent... " << xg << " " << xbincenter
                    << " for ib,ipp " << ib << " , " << ipp << " " << rs << std::endl;
        }

        const double yoo = h_oo_yield_per_event[r][isel]->GetBinContent(ib + 1);
        const double yooerr = h_oo_yield_per_event[r][isel]->GetBinError(ib + 1);
        const double xbinwidth = h_oo_yield_per_event[r][isel]->GetBinWidth(ib + 1);
        const double ypp = gpp[r]->GetPointY(ipp);
        const double ypperrh = gpp[r]->GetErrorYhigh(ipp);
        const double ypperrl = gpp[r]->GetErrorYlow(ipp);
        const double denom = taa_pb_inv * ypp;
        if (denom <= 0.0) continue;

        const double ratio = yoo / denom;
        const double ratioerrh = DivideError(yoo, yooerr, ypp, ypperrl) / taa_pb_inv;
        const double ratioerrl = DivideError(yoo, yooerr, ypp, ypperrh) / taa_pb_inv;

        h_raa_cent[r][ic]->SetBinContent(ib + 1, ratio);
        h_raa_cent[r][ic]->SetBinError(ib + 1, 0.5 * (ratioerrh + ratioerrl));
        graa_cent[r][ic]->SetPoint(ip_cent, xg, ratio);
        graa_cent[r][ic]->SetPointError(ip_cent, xbinwidth / 2.0, xbinwidth / 2.0, ratioerrl, ratioerrh);
        ++ip_cent;
      }
    }
  }

  const std::string fout_name = append_suffix_to_stem("final_spectra_OO", tag, output_suffix);
  TFile* fout = TFile::Open(Form("%s.root", fout_name.c_str()), "RECREATE");
  if (fout && !fout->IsZombie()) {
    for (int r = 0; r < kNR; ++r) {
      const char* rs = kJetRSuffix[r];
      for (int isel = 0; isel < nSelections; ++isel) {
        const std::string suffix2 = (isel == 0) ? "" : Form("_cent%d", isel - 1);
        TParameter<int>(Form("selected_iter%s_%s", suffix2.c_str(), rs), itersel[r][isel]).Write();
        TParameter<int>(Form("selected_iter_total_metric_bin4to9%s_%s", suffix2.c_str(), rs), itersel[r][isel]).Write();
        h_oo_yield_density[r][isel]->Write(Form("h_oo_yield_density%s_%s", suffix2.c_str(), rs));
        h_oo_yield_per_event[r][isel]->Write(Form("h_oo_yield_per_event%s_%s", suffix2.c_str(), rs));
        hunfolded[r][isel]->Write(Form("h_final_unfolded%s_%s", suffix2.c_str(), rs));
        hunfolded[r][isel]->Write(Form("h_cross_section%s_%s", suffix2.c_str(), rs));
        hfinal_spectra[r][isel]->Write(Form("h_final_unfolded_normalized%s_%s", suffix2.c_str(), rs));
        hfinal_spectra[r][isel]->Write(Form("h_taa_normalized_spectrum%s_%s", suffix2.c_str(), rs));
        if (hunfolded_bs[r][isel]) hunfolded_bs[r][isel]->Write(Form("hunfolded%s_bs_%s", suffix2.c_str(), rs));
      }
      for (int ic = 0; ic < nCentBins - 1; ++ic) {
        h_rcp[r][ic]->Write(Form("h_rcp_%d_%s", ic, rs));
        g_rcp[r][ic]->Write(Form("g_rcp_%d_%s", ic, rs));
        if (h_rcp_bs[r][ic]) h_rcp_bs[r][ic]->Write(Form("h_rcp_%d_bs_%s", ic, rs));
      }
      for (int ic = 0; ic < nCentBins - 2; ++ic) {
        h_rcp_lowcent[r][ic]->Write(Form("h_rcp_lowcent_%d_%s", ic, rs));
        if (h_rcp_lowcent_bs[r][ic]) h_rcp_lowcent_bs[r][ic]->Write(Form("h_rcp_lowcent_%d_bs_%s", ic, rs));
      }
      if (h_raa[r]) h_raa[r]->Write(Form("h_raa_%s", rs));
      if (graa[r]) graa[r]->Write(Form("graa_%s", rs));
      for (int ic = 0; ic < nCentBins; ++ic) {
        if (h_raa_cent[r][ic]) h_raa_cent[r][ic]->Write(Form("h_raa_cent%d_%s", ic, rs));
        if (graa_cent[r][ic]) graa_cent[r][ic]->Write(Form("graa_cent%d_%s", ic, rs));
      }
    }
    TParameter<int>("forced_iter", force_iter).Write();
    TParameter<int>("uses_total_metric_bin4to9", 1).Write();
    TParameter<int>("kNR", kNR).Write();
    fout->Close();
  }

  fhistmaker->Close();
  funfold->Close();
  fpp->Close();
}
