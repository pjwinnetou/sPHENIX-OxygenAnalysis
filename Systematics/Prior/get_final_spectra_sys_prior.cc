// Prior-weight systematic for O+O jet analysis.
// Parameterised over dijet cut; ptrecoweight=false, emfraccut=false.
//
// This systematic shifts the nominal prior-ratio points coherently by their
// bin errors, refits those shifted points, and re-runs the unfolding chain
// with the coherent +/- prior fits. The final spectra use the nominal
// iteration choices so this source measures the prior-shape effect only.
//
// For each observable (spectrum / RCP / RCP_lowcent / RAA):
//   rel_up   = (prior_up   - nominal) / nominal
//   rel_down = (prior_down - nominal) / nominal
//   systematic = RMS(rel_up, rel_down) = sqrt((rel_up^2 + rel_down^2)/2)
// written symmetrized: h_unc_..._prior_up = +RMS, h_unc_..._prior_down = -RMS
// so combine_systematics.cc picks it up as the "prior" source.

#include <cmath>
#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TParameter.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "../../Headers/analysiscuts.h"
#include "../../Headers/basicplotutils.h"
#include "../../Unfolding/unfolding_workflow.h"

namespace
{
  const int kNSel = nCentBins + 1;

  const char* sel_label(const int isel)
  { return (isel == 0) ? "all" : Form("cent%d", isel - 1); }

  std::string sel_suffix(const int isel)
  { return (isel == 0) ? "" : Form("_cent%d", isel - 1); }

  // Compact centrality label: 0->"020", 1->"2040", 2->"4060", 3->"6080"
  const char* cent_tag(const int ic)
  { static const char* tags[4] = {"020", "2040", "4060", "6080"}; return tags[ic]; }

  // Output-name suffix: isel=0->"_all", isel=1..4->"_020" etc.
  const char* sel_out_suffix(const int isel)
  { static const char* tags[5] = {"_all", "_020", "_2040", "_4060", "_6080"}; return tags[isel]; }

  void load_nominal_iterations(const int dijet_num, int* itersel)
  {
    const std::string tag = UnfoldingWorkflow::option_tag(false, dijet_num == 1, false);
    TFile* f = TFile::Open(
        Form("../../Unfolding/itertotal_%s_bin3to8.root", tag.c_str()), "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "load_nominal_iterations: cannot open nominal itertotal for " << tag
                << "; using fallback iterations" << std::endl;
      if (f) f->Close();
      return;
    }
    for (int isel = 0; isel < kNSel; ++isel) {
      TParameter<int>* p = static_cast<TParameter<int>*>(
          f->Get(Form("selected_iter_total_metric_%s", sel_label(isel))));
      if (p && p->GetVal() > 0) itersel[isel] = p->GetVal();
    }
    f->Close();
  }

  // (var - nom) / nom bin by bin.
  TH1D* make_rel(TH1D* hvar, TH1D* hnom, const char* name)
  {
    TH1D* h = static_cast<TH1D*>(hvar->Clone(name));
    h->SetDirectory(nullptr);
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double nom = hnom->GetBinContent(ib);
      const double var = hvar->GetBinContent(ib);
      h->SetBinContent(ib, (nom != 0.0) ? (var - nom) / nom : 0.0);
      h->SetBinError(ib, 0.0);
    }
    return h;
  }

  // systematic = RMS of the two relative variations, written symmetrized.
  // sign = +1 -> +RMS (up side), sign = -1 -> -RMS (down side).
  TH1D* make_rms_sym(TH1D* h_rel_up, TH1D* h_rel_dn, const double sign, const char* name)
  {
    TH1D* h = static_cast<TH1D*>(h_rel_up->Clone(name));
    h->SetDirectory(nullptr);
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double u = h_rel_up->GetBinContent(ib);
      const double d = h_rel_dn->GetBinContent(ib);
      const double rms = std::sqrt(0.5 * (u * u + d * d));
      h->SetBinContent(ib, sign * rms);
      h->SetBinError(ib, 0.0);
    }
    return h;
  }
}

void get_final_spectra_sys_prior(bool applyDijetCut = false)
{
  const int dijet_num = applyDijetCut ? 1 : 0;
  const std::string tag = UnfoldingWorkflow::option_tag(false, applyDijetCut, false);

  TFile* fhistmaker = TFile::Open(
      Form("../../HistMaker/inputdatarecohist_jet_isMB0_dijet%d.root", dijet_num), "READ");
  TFile* fnominal = TFile::Open(
      Form("../../FinalSpectra/final_spectra_OO_%s.root", tag.c_str()), "READ");
  TFile* fpp = TFile::Open(
      "/sphenix/user/hanpuj/CaloDataAna24_ppg09/offline/analysis_unfold_test/backup/backup_59/output_final_spectrum.root",
      "READ");

  if (!fhistmaker || fhistmaker->IsZombie() ||
      !fnominal   || fnominal->IsZombie()   ||
      !fpp        || fpp->IsZombie()) {
    std::cerr << "get_final_spectra_sys_prior: failed to open input files" << std::endl;
    return;
  }

  TGraphAsymmErrors* gpp = static_cast<TGraphAsymmErrors*>(fpp->Get("g_r04_sphenix_result"));
  if (!gpp) {
    std::cerr << "get_final_spectra_sys_prior: missing pp reference graph" << std::endl;
    return;
  }

  const char* prior_vars[2] = {"up", "down"};
  int itersel[kNSel] = {3, 1, 1, 1, 1};
  load_nominal_iterations(dijet_num, itersel);
  std::cout << "Prior sys nominal iterations:";
  for (int isel = 0; isel < kNSel; ++isel) std::cout << " " << sel_label(isel) << "=" << itersel[isel];
  std::cout << std::endl;

  TH1D* h_yield_density[2][kNSel]   = {};
  TH1D* h_yield_per_event[2][kNSel] = {};
  TH1D* hunfolded_xsec[2][kNSel]    = {};

  for (int iv = 0; iv < 2; ++iv) {
    TFile* funfold = TFile::Open(
        Form("unfolding_output_prior_%s_dijet%d_ptrecoweight0.root", prior_vars[iv], dijet_num), "READ");
    if (!funfold || funfold->IsZombie()) {
      std::cerr << "get_final_spectra_sys_prior: failed to open prior_" << prior_vars[iv]
                << " unfolding output" << std::endl;
      return;
    }

    for (int isel = 0; isel < kNSel; ++isel) {
      const std::string ssuf  = sel_suffix(isel);
      const std::string dname = (isel == 0)
          ? "h_sub_jet_pt_calib_cent_all"
          : Form("h_sub_jet_pt_calib_cent_%d", isel - 1);

      TH1D* hdata = static_cast<TH1D*>(fhistmaker->Get(dname.c_str()));
      TH1D* hpur  = static_cast<TH1D*>(funfold->Get(Form("h_purity%s_nominal",     ssuf.c_str())));
      TH1D* heff  = static_cast<TH1D*>(funfold->Get(Form("h_efficiency%s_nominal", ssuf.c_str())));
      RooUnfoldResponse* resp = static_cast<RooUnfoldResponse*>(
          funfold->Get(Form("response%s_nominal", ssuf.c_str())));

      if (!hdata || !hpur || !heff || !resp) {
        std::cerr << "get_final_spectra_sys_prior: missing inputs for " << dname
                  << " (prior_" << prior_vars[iv] << ")" << std::endl;
        funfold->Close();
        return;
      }

      TH1D* hpc = static_cast<TH1D*>(hdata->Clone(
          Form("hpurity_corr_prior_%s%s", prior_vars[iv], ssuf.c_str())));
      hpc->SetDirectory(nullptr);
      hpc->Multiply(hpur);

      RooUnfoldBayes unfold(resp, hpc, itersel[isel]);
      TH1D* htmp = static_cast<TH1D*>(unfold.Hunfold());

      TH1D* hu = static_cast<TH1D*>(htmp->Clone(
          Form("hunfolded_prior_%s%s", prior_vars[iv], ssuf.c_str())));
      hu->SetDirectory(nullptr);
      hu->Divide(heff);
      hu->Scale(1.0 / kJetEtaAcceptance);
      TH1ScaleByWidth(hu);

      h_yield_density[iv][isel] = static_cast<TH1D*>(hu->Clone(
          Form("h_yield_density_prior_%s%s", prior_vars[iv], sel_out_suffix(isel))));
      h_yield_density[iv][isel]->SetDirectory(nullptr);

      h_yield_per_event[iv][isel] = static_cast<TH1D*>(hu->Clone(
          Form("h_yield_per_event_prior_%s%s", prior_vars[iv], sel_out_suffix(isel))));
      h_yield_per_event[iv][isel]->SetDirectory(nullptr);
      h_yield_per_event[iv][isel]->Scale(1.0 / OOSampledEventsForSelection(isel));

      hu->Scale(1.0 / OOCrossSectionNormForSelection(isel));
      hunfolded_xsec[iv][isel] = hu;

      delete hpc;
    }
    funfold->Close();
  }

  // --- RCP (denominator: 60-80%) ---
  TH1D* h_rcp[2][nCentBins - 1] = {};
  for (int iv = 0; iv < 2; ++iv) {
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      h_rcp[iv][ic] = static_cast<TH1D*>(hunfolded_xsec[iv][ic + 1]->Clone(
          Form("h_rcp_prior_%s_%s", prior_vars[iv], cent_tag(ic))));
      h_rcp[iv][ic]->SetDirectory(nullptr);
      h_rcp[iv][ic]->Divide(hunfolded_xsec[iv][nCentBins]);
      h_rcp[iv][ic]->Scale(Ncoll[nCentBins - 1] / Ncoll[ic]);
    }
  }

  // --- RCP_lowcent (denominator: 40-60%) ---
  TH1D* h_rcp_lowcent[2][nCentBins - 2] = {};
  for (int iv = 0; iv < 2; ++iv) {
    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      h_rcp_lowcent[iv][ic] = static_cast<TH1D*>(hunfolded_xsec[iv][ic + 1]->Clone(
          Form("h_rcp_lowcent_prior_%s_%s", prior_vars[iv], cent_tag(ic))));
      h_rcp_lowcent[iv][ic]->SetDirectory(nullptr);
      h_rcp_lowcent[iv][ic]->Divide(hunfolded_xsec[iv][nCentBins - 1]);
      h_rcp_lowcent[iv][ic]->Scale(Ncoll[nCentBins - 2] / Ncoll[ic]);
    }
  }

  // --- Per-centrality RAA ---
  TH1D* h_raa_cent[2][nCentBins] = {};
  for (int iv = 0; iv < 2; ++iv) {
    for (int ic = 0; ic < nCentBins; ++ic) {
      const int isel          = ic + 1;
      const double taa_pb_inv = OOTaaPbInvForSelection(isel);
      h_raa_cent[iv][ic] = static_cast<TH1D*>(h_yield_per_event[iv][isel]->Clone(
          Form("h_raa_%s_prior_%s", cent_tag(ic), prior_vars[iv])));
      h_raa_cent[iv][ic]->Reset("ICES");
      h_raa_cent[iv][ic]->SetDirectory(nullptr);
      for (int ib = 0; ib < h_yield_per_event[iv][isel]->GetNbinsX(); ++ib) {
        if (ib < 2 || ib >= 9) continue;
        const int ipp      = ib - 2;
        const double yoo   = h_yield_per_event[iv][isel]->GetBinContent(ib + 1);
        const double ypp   = gpp->GetPointY(ipp);
        const double denom = taa_pb_inv * ypp;
        if (denom <= 0.0) continue;
        h_raa_cent[iv][ic]->SetBinContent(ib + 1, yoo / denom);
      }
    }
  }

  // --- Inclusive RAA ---
  TH1D* h_raa_incl[2] = {};
  for (int iv = 0; iv < 2; ++iv) {
    const double taa_pb_inv = OOTaaPbInvForSelection(0);
    h_raa_incl[iv] = static_cast<TH1D*>(h_yield_per_event[iv][0]->Clone(
        Form("h_raa_incl_prior_%s", prior_vars[iv])));
    h_raa_incl[iv]->Reset("ICES");
    h_raa_incl[iv]->SetDirectory(nullptr);
    for (int ib = 0; ib < h_yield_per_event[iv][0]->GetNbinsX(); ++ib) {
      if (ib < 2 || ib >= 9) continue;
      const int ipp      = ib - 2;
      const double yoo   = h_yield_per_event[iv][0]->GetBinContent(ib + 1);
      const double ypp   = gpp->GetPointY(ipp);
      const double denom = taa_pb_inv * ypp;
      if (denom <= 0.0) continue;
      h_raa_incl[iv]->SetBinContent(ib + 1, yoo / denom);
    }
  }

  // --- Load nominal references ---
  TH1D* hnom_yield_density[kNSel]        = {};
  TH1D* hnom_rcp[nCentBins - 1]          = {};
  TH1D* hnom_rcp_lowcent[nCentBins - 2]  = {};
  TH1D* hnom_raa_cent[nCentBins]         = {};
  TH1D* hnom_raa_incl                    = nullptr;

  for (int isel = 0; isel < kNSel; ++isel) {
    hnom_yield_density[isel] = static_cast<TH1D*>(
        fnominal->Get(Form("h_oo_yield_density%s", sel_suffix(isel).c_str())));
    if (!hnom_yield_density[isel]) {
      std::cerr << "get_final_spectra_sys_prior: missing nominal h_oo_yield_density"
                << sel_suffix(isel) << std::endl;
      return;
    }
  }
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    hnom_rcp[ic] = static_cast<TH1D*>(fnominal->Get(Form("h_rcp_%d", ic)));
    if (!hnom_rcp[ic]) {
      std::cerr << "get_final_spectra_sys_prior: missing nominal h_rcp_" << ic << std::endl;
      return;
    }
  }
  for (int ic = 0; ic < nCentBins - 2; ++ic) {
    hnom_rcp_lowcent[ic] = static_cast<TH1D*>(fnominal->Get(Form("h_rcp_lowcent_%d", ic)));
    if (!hnom_rcp_lowcent[ic]) {
      std::cerr << "get_final_spectra_sys_prior: missing nominal h_rcp_lowcent_" << ic << std::endl;
      return;
    }
  }
  for (int ic = 0; ic < nCentBins; ++ic) {
    hnom_raa_cent[ic] = static_cast<TH1D*>(fnominal->Get(Form("h_raa_cent%d", ic)));
    if (!hnom_raa_cent[ic]) {
      std::cerr << "get_final_spectra_sys_prior: missing nominal h_raa_cent" << ic << std::endl;
      return;
    }
  }
  TH1D* hnom_yld_per_event_incl = static_cast<TH1D*>(fnominal->Get("h_oo_yield_per_event"));
  if (!hnom_yld_per_event_incl) {
    std::cerr << "get_final_spectra_sys_prior: missing nominal h_oo_yield_per_event" << std::endl;
    return;
  }
  {
    const double taa_pb_inv = OOTaaPbInvForSelection(0);
    hnom_raa_incl = static_cast<TH1D*>(hnom_yld_per_event_incl->Clone("hnom_raa_incl"));
    hnom_raa_incl->Reset("ICES");
    hnom_raa_incl->SetDirectory(nullptr);
    for (int ib = 0; ib < hnom_yld_per_event_incl->GetNbinsX(); ++ib) {
      if (ib < 2 || ib >= 9) continue;
      const int ipp      = ib - 2;
      const double yoo   = hnom_yld_per_event_incl->GetBinContent(ib + 1);
      const double ypp   = gpp->GetPointY(ipp);
      const double denom = taa_pb_inv * ypp;
      if (denom <= 0.0) continue;
      hnom_raa_incl->SetBinContent(ib + 1, yoo / denom);
    }
  }

  // --- RMS systematic (symmetrized) and write ---
  TFile* fout = TFile::Open(
      Form("prior_systematics_dijet%d_ptrecoweight0.root", dijet_num), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "get_final_spectra_sys_prior: failed to create output file" << std::endl;
    return;
  }

  // Spectrum (yield density) per selection
  for (int isel = 0; isel < kNSel; ++isel) {
    TH1D* rel_up = make_rel(h_yield_density[0][isel], hnom_yield_density[isel],
                            Form("rel_up_spectrum%s", sel_out_suffix(isel)));
    TH1D* rel_dn = make_rel(h_yield_density[1][isel], hnom_yield_density[isel],
                            Form("rel_dn_spectrum%s", sel_out_suffix(isel)));
    TH1D* hup = make_rms_sym(rel_up, rel_dn, +1.0, Form("h_unc_spectrum_prior_up%s",   sel_out_suffix(isel)));
    TH1D* hdn = make_rms_sym(rel_up, rel_dn, -1.0, Form("h_unc_spectrum_prior_down%s", sel_out_suffix(isel)));
    hup->Write();
    hdn->Write();
    static_cast<TH1D*>(hup->Clone(Form("h_unc_oo_yield_prior_up%s", sel_out_suffix(isel))))->Write();
    static_cast<TH1D*>(hdn->Clone(Form("h_unc_oo_yield_prior_down%s", sel_out_suffix(isel))))->Write();
    delete rel_up; delete rel_dn;
  }

  // RCP (denominator: 60-80%)
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    TH1D* rel_up = make_rel(h_rcp[0][ic], hnom_rcp[ic], Form("rel_up_rcp_%s", cent_tag(ic)));
    TH1D* rel_dn = make_rel(h_rcp[1][ic], hnom_rcp[ic], Form("rel_dn_rcp_%s", cent_tag(ic)));
    make_rms_sym(rel_up, rel_dn, +1.0, Form("h_unc_rcp_prior_up_%s",   cent_tag(ic)))->Write();
    make_rms_sym(rel_up, rel_dn, -1.0, Form("h_unc_rcp_prior_down_%s", cent_tag(ic)))->Write();
    delete rel_up; delete rel_dn;
  }

  // RCP_lowcent (denominator: 40-60%)
  for (int ic = 0; ic < nCentBins - 2; ++ic) {
    TH1D* rel_up = make_rel(h_rcp_lowcent[0][ic], hnom_rcp_lowcent[ic],
                            Form("rel_up_rcp_lowcent_%s", cent_tag(ic)));
    TH1D* rel_dn = make_rel(h_rcp_lowcent[1][ic], hnom_rcp_lowcent[ic],
                            Form("rel_dn_rcp_lowcent_%s", cent_tag(ic)));
    make_rms_sym(rel_up, rel_dn, +1.0, Form("h_unc_rcp_lowcent_prior_up_%s",   cent_tag(ic)))->Write();
    make_rms_sym(rel_up, rel_dn, -1.0, Form("h_unc_rcp_lowcent_prior_down_%s", cent_tag(ic)))->Write();
    delete rel_up; delete rel_dn;
  }

  // Per-centrality RAA
  for (int ic = 0; ic < nCentBins; ++ic) {
    TH1D* rel_up = make_rel(h_raa_cent[0][ic], hnom_raa_cent[ic], Form("rel_up_raa_%s", cent_tag(ic)));
    TH1D* rel_dn = make_rel(h_raa_cent[1][ic], hnom_raa_cent[ic], Form("rel_dn_raa_%s", cent_tag(ic)));
    make_rms_sym(rel_up, rel_dn, +1.0, Form("h_unc_raa_%s_prior_up",   cent_tag(ic)))->Write();
    make_rms_sym(rel_up, rel_dn, -1.0, Form("h_unc_raa_%s_prior_down", cent_tag(ic)))->Write();
    delete rel_up; delete rel_dn;
  }

  // Inclusive RAA
  {
    TH1D* rel_up = make_rel(h_raa_incl[0], hnom_raa_incl, "rel_up_raa_incl");
    TH1D* rel_dn = make_rel(h_raa_incl[1], hnom_raa_incl, "rel_dn_raa_incl");
    make_rms_sym(rel_up, rel_dn, +1.0, "h_unc_raa_incl_prior_up")->Write();
    make_rms_sym(rel_up, rel_dn, -1.0, "h_unc_raa_incl_prior_down")->Write();
    delete rel_up; delete rel_dn;
  }

  // Absolute varied spectra for cross-checks
  for (int iv = 0; iv < 2; ++iv) {
    for (int isel = 0; isel < kNSel; ++isel) {
      h_yield_density[iv][isel]->Write();
      h_yield_per_event[iv][isel]->Write();
    }
    for (int ic = 0; ic < nCentBins - 1; ++ic) h_rcp[iv][ic]->Write();
    for (int ic = 0; ic < nCentBins - 2; ++ic) h_rcp_lowcent[iv][ic]->Write();
    for (int ic = 0; ic < nCentBins; ++ic)      h_raa_cent[iv][ic]->Write();
    h_raa_incl[iv]->Write();
  }

  fout->Close();
  fhistmaker->Close();
  fnominal->Close();
  fpp->Close();

  std::cout << "Prior systematics written to prior_systematics_dijet" << dijet_num
            << "_ptrecoweight0.root" << std::endl;
}
