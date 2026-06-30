// Background (timing-window) systematic uncertainty for O+O jet analysis.
// Parameterised over dijet cut; ptrecoweight=false, emfraccut=false.
//
// One-sided variation: the 3 ns bkgpuritysys data is unfolded with the
// background response/purity/efficiency (nominal MC) and the background
// prior weights / iteration choice. The relative shift (var - nom)/nom is
// taken as the "up" uncertainty; "down" is its symmetric mirror (down = -up),
// the same convention used by Systematics/Unfolding/.
//
// Writes h_unc_*_background_up_* and h_unc_*_background_down_* so that
// combine_systematics.cc picks the source up like any two-sided source.

#include <cmath>
#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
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
  {
    return (isel == 0) ? "all" : Form("cent%d", isel - 1);
  }

  std::string sel_suffix(const int isel)
  {
    return (isel == 0) ? "" : Form("_cent%d", isel - 1);
  }

  // Returns compact centrality label for bin ic: 0→"020", 1→"2040", 2→"4060", 3→"6080"
  const char* cent_tag(const int ic)
  {
    static const char* tags[4] = {"020", "2040", "4060", "6080"};
    return tags[ic];
  }

  // Output-name suffix for a selection index: isel=0→"_all", isel=1..4→"_020" etc.
  const char* sel_out_suffix(const int isel)
  {
    static const char* tags[5] = {"_all", "_020", "_2040", "_4060", "_6080"};
    return tags[isel];
  }

  void load_iterations(const std::string& nominal_tag, bool applyDijetCut, int* itersel)
  {
    const int dijet_num = applyDijetCut ? 1 : 0;
    const std::string bkg_file = Form("itertotal_background_dijet%d_ptrecoweight0_bin3to8.root",
                                      dijet_num);
    TFile* f = TFile::Open(bkg_file.c_str(), "READ");
    bool use_new_metric = (f && !f->IsZombie());
    if (!use_new_metric) {
      if (f) f->Close();
      f = TFile::Open(Form("../../Unfolding/itertotal_%s_bin3to8.root", nominal_tag.c_str()), "READ");
      use_new_metric = (f && !f->IsZombie());
    }
    if (!use_new_metric) {
      if (f) f->Close();
      f = TFile::Open(Form("../../Unfolding/iter_stability_%s.root", nominal_tag.c_str()), "READ");
    }
    if (!f || f->IsZombie()) {
      std::cerr << "Cannot open iteration file for background; using fallback iterations" << std::endl;
      return;
    }
    for (int isel = 0; isel < kNSel; ++isel) {
      const char* pname = use_new_metric
          ? Form("selected_iter_total_metric_%s", sel_label(isel))
          : Form("selected_iter_nolastbin_pvalue_%s", sel_label(isel));
      TParameter<int>* p = static_cast<TParameter<int>*>(f->Get(pname));
      if (p && p->GetVal() > 0) itersel[isel] = p->GetVal();
    }
    f->Close();
  }

  // Compute (var - nom) / nom bin by bin. Errors set to zero (it's a systematic shift).
  TH1D* make_rel_unc(TH1D* hvar, TH1D* hnom, const char* name)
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

  // Symmetric mirror: down = -up. Returns a new hist named 'name'.
  TH1D* make_neg_clone(TH1D* hup, const char* name)
  {
    TH1D* h = static_cast<TH1D*>(hup->Clone(name));
    h->SetDirectory(nullptr);
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      h->SetBinContent(ib, -hup->GetBinContent(ib));
      h->SetBinError(ib, 0.0);
    }
    return h;
  }
}

void get_final_spectra_sys_background(bool applyDijetCut = false)
{
  const int dijet_num = applyDijetCut ? 1 : 0;
  const std::string tag = UnfoldingWorkflow::option_tag(false, applyDijetCut, false);

  TFile* fhistmaker = TFile::Open(
      Form("../../HistMaker/inputdatarecohist_bkgpuritysys_jet_isMB0_dijet%d.root", dijet_num), "READ");
  TFile* fnominal = TFile::Open(
      Form("../../FinalSpectra/final_spectra_OO_%s.root", tag.c_str()), "READ");
  TFile* fpp = TFile::Open(
      "/sphenix/user/hanpuj/CaloDataAna24_ppg09/offline/analysis_unfold_test/backup/backup_59/output_final_spectrum.root",
      "READ");

  if (!fhistmaker || fhistmaker->IsZombie() ||
      !fnominal   || fnominal->IsZombie()   ||
      !fpp        || fpp->IsZombie()) {
    std::cerr << "get_final_spectra_sys_background: failed to open input files" << std::endl;
    return;
  }

  TGraphAsymmErrors* gpp = static_cast<TGraphAsymmErrors*>(fpp->Get("g_r04_sphenix_result"));
  if (!gpp) {
    std::cerr << "get_final_spectra_sys_background: missing pp reference graph" << std::endl;
    return;
  }

  // --- Single (one-sided) background variation ---
  TH1D* h_yield_density[kNSel]   = {};
  TH1D* h_yield_per_event[kNSel] = {};
  TH1D* hunfolded_xsec[kNSel]    = {};

  int itersel[kNSel] = {3, 1, 1, 1, 1};
  load_iterations(tag, applyDijetCut, itersel);
  std::cout << "Background sys iterations:";
  for (int isel = 0; isel < kNSel; ++isel) std::cout << " " << sel_label(isel) << "=" << itersel[isel];
  std::cout << std::endl;

  TFile* funfold = TFile::Open(
      Form("unfolding_output_background_dijet%d_ptrecoweight0.root", dijet_num), "READ");
  if (!funfold || funfold->IsZombie()) {
    std::cerr << "get_final_spectra_sys_background: failed to open background unfolding output" << std::endl;
    return;
  }

  for (int isel = 0; isel < kNSel; ++isel) {
    const std::string ssuf  = sel_suffix(isel);
    const std::string dname = (isel == 0)
        ? std::string("h_sub_jet_pt_calib_bkgpuritysys_cent_all")
        : Form("h_sub_jet_pt_calib_bkgpuritysys_cent_%d", isel - 1);

    TH1D* hdata = static_cast<TH1D*>(fhistmaker->Get(dname.c_str()));
    TH1D* hpur  = static_cast<TH1D*>(funfold->Get(Form("h_purity%s_nominal",     ssuf.c_str())));
    TH1D* heff  = static_cast<TH1D*>(funfold->Get(Form("h_efficiency%s_nominal", ssuf.c_str())));
    RooUnfoldResponse* resp = static_cast<RooUnfoldResponse*>(
        funfold->Get(Form("response%s_nominal", ssuf.c_str())));

    if (!hdata || !hpur || !heff || !resp) {
      std::cerr << "get_final_spectra_sys_background: missing inputs for " << dname << std::endl;
      funfold->Close();
      return;
    }

    TH1D* hpc = static_cast<TH1D*>(hdata->Clone(Form("hpurity_corr_background%s", ssuf.c_str())));
    hpc->SetDirectory(nullptr);
    hpc->Multiply(hpur);

    RooUnfoldBayes unfold(resp, hpc, itersel[isel]);
    TH1D* htmp = static_cast<TH1D*>(unfold.Hunfold());

    TH1D* hu = static_cast<TH1D*>(htmp->Clone(Form("hunfolded_background%s", ssuf.c_str())));
    hu->SetDirectory(nullptr);
    hu->Divide(heff);
    hu->Scale(1.0 / kJetEtaAcceptance);
    TH1ScaleByWidth(hu);

    // yield density (= spectrum before per-event normalization)
    h_yield_density[isel] = static_cast<TH1D*>(hu->Clone(
        Form("h_yield_density_background%s", sel_out_suffix(isel))));
    h_yield_density[isel]->SetDirectory(nullptr);

    // yield per event
    h_yield_per_event[isel] = static_cast<TH1D*>(hu->Clone(
        Form("h_yield_per_event_background%s", sel_out_suffix(isel))));
    h_yield_per_event[isel]->SetDirectory(nullptr);
    h_yield_per_event[isel]->Scale(1.0 / OOSampledEventsForSelection(isel));

    // cross-section normalized (used for RCP)
    hu->Scale(1.0 / OOCrossSectionNormForSelection(isel));
    hunfolded_xsec[isel] = hu;

    delete hpc;
  }
  funfold->Close();

  // --- RCP (denominator: 60-80%) ---
  TH1D* h_rcp[nCentBins - 1] = {};
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    h_rcp[ic] = static_cast<TH1D*>(hunfolded_xsec[ic + 1]->Clone(
        Form("h_rcp_background_%s", cent_tag(ic))));
    h_rcp[ic]->SetDirectory(nullptr);
    h_rcp[ic]->Divide(hunfolded_xsec[nCentBins]);
    h_rcp[ic]->Scale(Ncoll[nCentBins - 1] / Ncoll[ic]);
  }

  // --- RCP_lowcent (denominator: 40-60%) ---
  TH1D* h_rcp_lowcent[nCentBins - 2] = {};
  for (int ic = 0; ic < nCentBins - 2; ++ic) {
    h_rcp_lowcent[ic] = static_cast<TH1D*>(hunfolded_xsec[ic + 1]->Clone(
        Form("h_rcp_lowcent_background_%s", cent_tag(ic))));
    h_rcp_lowcent[ic]->SetDirectory(nullptr);
    h_rcp_lowcent[ic]->Divide(hunfolded_xsec[nCentBins - 1]);
    h_rcp_lowcent[ic]->Scale(Ncoll[nCentBins - 2] / Ncoll[ic]);
  }

  // --- Per-centrality RAA ---
  TH1D* h_raa_cent[nCentBins] = {};
  for (int ic = 0; ic < nCentBins; ++ic) {
    const int isel          = ic + 1;
    const double taa_pb_inv = OOTaaPbInvForSelection(isel);

    h_raa_cent[ic] = static_cast<TH1D*>(h_yield_per_event[isel]->Clone(
        Form("h_raa_%s_background", cent_tag(ic))));
    h_raa_cent[ic]->Reset("ICES");
    h_raa_cent[ic]->SetDirectory(nullptr);

    for (int ib = 0; ib < h_yield_per_event[isel]->GetNbinsX(); ++ib) {
      if (ib < 2 || ib >= 9) continue;
      const int ipp      = ib - 2;
      const double yoo   = h_yield_per_event[isel]->GetBinContent(ib + 1);
      const double ypp   = gpp->GetPointY(ipp);
      const double denom = taa_pb_inv * ypp;
      if (denom <= 0.0) continue;
      h_raa_cent[ic]->SetBinContent(ib + 1, yoo / denom);
    }
  }

  // --- Inclusive RAA ---
  TH1D* h_raa_incl = nullptr;
  {
    const double taa_pb_inv = OOTaaPbInvForSelection(0);
    h_raa_incl = static_cast<TH1D*>(h_yield_per_event[0]->Clone("h_raa_incl_background"));
    h_raa_incl->Reset("ICES");
    h_raa_incl->SetDirectory(nullptr);

    for (int ib = 0; ib < h_yield_per_event[0]->GetNbinsX(); ++ib) {
      if (ib < 2 || ib >= 9) continue;
      const int ipp      = ib - 2;
      const double yoo   = h_yield_per_event[0]->GetBinContent(ib + 1);
      const double ypp   = gpp->GetPointY(ipp);
      const double denom = taa_pb_inv * ypp;
      if (denom <= 0.0) continue;
      h_raa_incl->SetBinContent(ib + 1, yoo / denom);
    }
  }

  // --- Load nominal spectra for uncertainty computation ---
  TH1D* hnom_yield_density[kNSel]        = {};
  TH1D* hnom_rcp[nCentBins - 1]          = {};
  TH1D* hnom_rcp_lowcent[nCentBins - 2]  = {};
  TH1D* hnom_raa_cent[nCentBins]         = {};
  TH1D* hnom_raa_incl                    = nullptr;

  for (int isel = 0; isel < kNSel; ++isel) {
    const std::string ssuf = sel_suffix(isel);
    hnom_yield_density[isel] = static_cast<TH1D*>(
        fnominal->Get(Form("h_oo_yield_density%s", ssuf.c_str())));
    if (!hnom_yield_density[isel]) {
      std::cerr << "get_final_spectra_sys_background: missing nominal h_oo_yield_density"
                << ssuf << std::endl;
      return;
    }
  }
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    hnom_rcp[ic] = static_cast<TH1D*>(fnominal->Get(Form("h_rcp_%d", ic)));
    if (!hnom_rcp[ic]) {
      std::cerr << "get_final_spectra_sys_background: missing nominal h_rcp_" << ic << std::endl;
      return;
    }
  }
  for (int ic = 0; ic < nCentBins - 2; ++ic) {
    hnom_rcp_lowcent[ic] = static_cast<TH1D*>(fnominal->Get(Form("h_rcp_lowcent_%d", ic)));
    if (!hnom_rcp_lowcent[ic]) {
      std::cerr << "get_final_spectra_sys_background: missing nominal h_rcp_lowcent_" << ic << std::endl;
      return;
    }
  }
  for (int ic = 0; ic < nCentBins; ++ic) {
    hnom_raa_cent[ic] = static_cast<TH1D*>(fnominal->Get(Form("h_raa_cent%d", ic)));
    if (!hnom_raa_cent[ic]) {
      std::cerr << "get_final_spectra_sys_background: missing nominal h_raa_cent" << ic << std::endl;
      return;
    }
  }
  // Compute nominal inclusive RAA from yield_per_event in nominal file
  TH1D* hnom_yld_per_event_incl = static_cast<TH1D*>(fnominal->Get("h_oo_yield_per_event"));
  if (!hnom_yld_per_event_incl) {
    std::cerr << "get_final_spectra_sys_background: missing nominal h_oo_yield_per_event" << std::endl;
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

  // --- Compute relative uncertainties and write output ---
  // The background variation is one-sided: "up" = (var - nom)/nom, "down" = -up.
  TFile* fout = TFile::Open(
      Form("background_systematics_dijet%d_ptrecoweight0.root", dijet_num), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "get_final_spectra_sys_background: failed to create output file" << std::endl;
    return;
  }

  // Spectrum (yield density) per selection
  for (int isel = 0; isel < kNSel; ++isel) {
    TH1D* hup = make_rel_unc(h_yield_density[isel], hnom_yield_density[isel],
                             Form("h_unc_spectrum_background_up%s", sel_out_suffix(isel)));
    TH1D* hdn = make_neg_clone(hup, Form("h_unc_spectrum_background_down%s", sel_out_suffix(isel)));
    hup->Write();
    hdn->Write();
    static_cast<TH1D*>(hup->Clone(Form("h_unc_oo_yield_background_up%s", sel_out_suffix(isel))))->Write();
    static_cast<TH1D*>(hdn->Clone(Form("h_unc_oo_yield_background_down%s", sel_out_suffix(isel))))->Write();
  }

  // RCP (denominator: 60-80%)
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    TH1D* hup = make_rel_unc(h_rcp[ic], hnom_rcp[ic],
                             Form("h_unc_rcp_background_up_%s", cent_tag(ic)));
    TH1D* hdn = make_neg_clone(hup, Form("h_unc_rcp_background_down_%s", cent_tag(ic)));
    hup->Write();
    hdn->Write();
  }

  // RCP_lowcent (denominator: 40-60%)
  for (int ic = 0; ic < nCentBins - 2; ++ic) {
    TH1D* hup = make_rel_unc(h_rcp_lowcent[ic], hnom_rcp_lowcent[ic],
                             Form("h_unc_rcp_lowcent_background_up_%s", cent_tag(ic)));
    TH1D* hdn = make_neg_clone(hup, Form("h_unc_rcp_lowcent_background_down_%s", cent_tag(ic)));
    hup->Write();
    hdn->Write();
  }

  // Per-centrality RAA
  for (int ic = 0; ic < nCentBins; ++ic) {
    TH1D* hup = make_rel_unc(h_raa_cent[ic], hnom_raa_cent[ic],
                             Form("h_unc_raa_%s_background_up", cent_tag(ic)));
    TH1D* hdn = make_neg_clone(hup, Form("h_unc_raa_%s_background_down", cent_tag(ic)));
    hup->Write();
    hdn->Write();
  }

  // Inclusive RAA
  {
    TH1D* hup = make_rel_unc(h_raa_incl, hnom_raa_incl, "h_unc_raa_incl_background_up");
    TH1D* hdn = make_neg_clone(hup, "h_unc_raa_incl_background_down");
    hup->Write();
    hdn->Write();
  }

  // Also write the absolute varied spectra for cross-checks
  for (int isel = 0; isel < kNSel; ++isel) {
    h_yield_density[isel]->Write();
    h_yield_per_event[isel]->Write();
  }
  for (int ic = 0; ic < nCentBins - 1; ++ic) h_rcp[ic]->Write();
  for (int ic = 0; ic < nCentBins - 2; ++ic) h_rcp_lowcent[ic]->Write();
  for (int ic = 0; ic < nCentBins; ++ic)      h_raa_cent[ic]->Write();
  h_raa_incl->Write();

  fout->Close();
  fhistmaker->Close();
  fnominal->Close();
  fpp->Close();

  std::cout << "Background systematics written to background_systematics_dijet" << dijet_num
            << "_ptrecoweight0.root" << std::endl;
}
