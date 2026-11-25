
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
#include "../../Headers/jettreesetup.h"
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

  const char* cent_tag(const int ic)
  {
    static const char* tags[4] = {"020", "2040", "4060", "6080"};
    return tags[ic];
  }

  const char* sel_out_suffix(const int isel)
  {
    static const char* tags[5] = {"_all", "_020", "_2040", "_4060", "_6080"};
    return tags[isel];
  }

  void load_iterations(const std::string& nominal_tag, bool /*applyDijetCut*/,
                       int itersel[][kNSel])
  {
    TFile* f = TFile::Open(Form("../../Unfolding/itertotal_%s_bin4to9.root", nominal_tag.c_str()), "READ");
    bool use_new_metric = (f && !f->IsZombie());
    if (!use_new_metric) {
      if (f) f->Close();
      f = TFile::Open(Form("../../Unfolding/iter_stability_%s.root", nominal_tag.c_str()), "READ");
    }
    if (!f || f->IsZombie()) {
      std::cerr << "Cannot open iteration file for mbdeff; using fallback iterations" << std::endl;
      return;
    }
    for (int r = 0; r < kNR; ++r) {
      for (int isel = 0; isel < kNSel; ++isel) {
        const char* pname = use_new_metric
            ? Form("selected_iter_total_metric_%s_%s", sel_label(isel), kJetRSuffix[r])
            : Form("selected_iter_nolastbin_pvalue_%s_%s", sel_label(isel), kJetRSuffix[r]);
        TParameter<int>* p = static_cast<TParameter<int>*>(f->Get(pname));
        if (p && p->GetVal() > 0) itersel[r][isel] = p->GetVal();
      }
    }
    f->Close();
  }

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

void get_final_spectra_sys_mbdeff(bool applyDijetCut = false)
{
  const int dijet_num = applyDijetCut ? 1 : 0;
  const std::string tag = UnfoldingWorkflow::option_tag(false, applyDijetCut, false);

  TFile* fhistmaker = TFile::Open(
      Form("../../HistMaker/inputdatarecohist_mbdeffsys_jet_isMB0_dijet%d.root", dijet_num), "READ");
  TFile* fnominal = TFile::Open(
      Form("../../FinalSpectra/final_spectra_OO_%s.root", tag.c_str()), "READ");

  if (!fhistmaker || fhistmaker->IsZombie() ||
      !fnominal   || fnominal->IsZombie()) {
    std::cerr << "get_final_spectra_sys_mbdeff: failed to open input files" << std::endl;
    return;
  }

  TH1D* h_yield_density  [kNR][kNSel] = {};
  TH1D* h_yield_per_event[kNR][kNSel] = {};
  TH1D* hunfolded_xsec   [kNR][kNSel] = {};

  int itersel[kNR][kNSel];
  for (int r = 0; r < kNR; ++r) {
    itersel[r][0] = 3;
    for (int isel = 1; isel < kNSel; ++isel) itersel[r][isel] = 1;
  }
  load_iterations(tag, applyDijetCut, itersel);
  for (int r = 0; r < kNR; ++r) {
    std::cout << "MBDEff sys iterations [" << kJetRSuffix[r] << "]:";
    for (int isel = 0; isel < kNSel; ++isel)
      std::cout << " " << sel_label(isel) << "=" << itersel[r][isel];
    std::cout << std::endl;
  }

  TFile* funfold = TFile::Open(
      Form("../../Unfolding/unfolding_output_%s.root", tag.c_str()), "READ");
  if (!funfold || funfold->IsZombie()) {
    std::cerr << "get_final_spectra_sys_mbdeff: failed to open nominal unfolding output" << std::endl;
    return;
  }

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int isel = 0; isel < kNSel; ++isel) {
      const std::string ssuf  = sel_suffix(isel);
      const std::string dname = (isel == 0)
        ? Form("h_sub_jet_pt_calib_mbdeffsys_cent_all_%s", rs)
        : Form("h_sub_jet_pt_calib_mbdeffsys_cent_%d_%s", isel - 1, rs);

      TH1D* hdata = static_cast<TH1D*>(fhistmaker->Get(dname.c_str()));
      TH1D* hpur  = static_cast<TH1D*>(funfold->Get(Form("h_purity%s_nominal_%s",     ssuf.c_str(), rs)));
      TH1D* heff  = static_cast<TH1D*>(funfold->Get(Form("h_efficiency%s_nominal_%s", ssuf.c_str(), rs)));
      RooUnfoldResponse* resp = static_cast<RooUnfoldResponse*>(
          funfold->Get(Form("response%s_nominal_%s", ssuf.c_str(), rs)));

      if (!hdata || !hpur || !heff || !resp) {
        std::cerr << "get_final_spectra_sys_mbdeff: missing inputs for " << dname << std::endl;
        funfold->Close();
        return;
      }

      TH1D* hpc = static_cast<TH1D*>(hdata->Clone(Form("hpurity_corr_mbdeff%s_%s", ssuf.c_str(), rs)));
      hpc->SetDirectory(nullptr);
      hpc->Multiply(hpur);

      RooUnfoldBayes unfold(resp, hpc, itersel[r][isel]);
      TH1D* htmp = static_cast<TH1D*>(unfold.Hunfold());

      TH1D* hu = static_cast<TH1D*>(htmp->Clone(Form("hunfolded_mbdeff%s_%s", ssuf.c_str(), rs)));
      hu->SetDirectory(nullptr);
      hu->Divide(heff);
      hu->Scale(1.0 / kJetEtaAcceptance);
      TH1ScaleByWidth(hu);

      // yield density (= spectrum before per-event normalization)
      h_yield_density[r][isel] = static_cast<TH1D*>(hu->Clone(
          Form("h_yield_density_mbdeff%s_%s", sel_out_suffix(isel), rs)));
      h_yield_density[r][isel]->SetDirectory(nullptr);

      // yield per event
      h_yield_per_event[r][isel] = static_cast<TH1D*>(hu->Clone(
          Form("h_yield_per_event_mbdeff%s_%s", sel_out_suffix(isel), rs)));
      h_yield_per_event[r][isel]->SetDirectory(nullptr);
      h_yield_per_event[r][isel]->Scale(1.0 / OOSampledEventsForSelection(isel));

      // cross-section normalized (used for RCP)
      hu->Scale(1.0 / OOCrossSectionNormForSelection(isel));
      hunfolded_xsec[r][isel] = hu;

      delete hpc;
    }
  }
  funfold->Close();

  TH1D* h_rcp[kNR][nCentBins - 1] = {};
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      h_rcp[r][ic] = static_cast<TH1D*>(hunfolded_xsec[r][ic + 1]->Clone(
          Form("h_rcp_mbdeff_%s_%s", cent_tag(ic), rs)));
      h_rcp[r][ic]->SetDirectory(nullptr);
      h_rcp[r][ic]->Divide(hunfolded_xsec[r][nCentBins]);
      h_rcp[r][ic]->Scale(Ncoll[nCentBins - 1] / Ncoll[ic]);
    }
  }

  TH1D* h_rcp_lowcent[kNR][nCentBins - 2] = {};
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      h_rcp_lowcent[r][ic] = static_cast<TH1D*>(hunfolded_xsec[r][ic + 1]->Clone(
          Form("h_rcp_lowcent_mbdeff_%s_%s", cent_tag(ic), rs)));
      h_rcp_lowcent[r][ic]->SetDirectory(nullptr);
      h_rcp_lowcent[r][ic]->Divide(hunfolded_xsec[r][nCentBins - 1]);
      h_rcp_lowcent[r][ic]->Scale(Ncoll[nCentBins - 2] / Ncoll[ic]);
    }
  }

  TH1D* h_raa_cent[kNR][nCentBins] = {};
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int ic = 0; ic < nCentBins; ++ic) {
      const int isel          = ic + 1;

      h_raa_cent[r][ic] = static_cast<TH1D*>(h_yield_per_event[r][isel]->Clone(
          Form("h_raa_%s_mbdeff_%s", cent_tag(ic), rs)));
      h_raa_cent[r][ic]->Reset("ICES");
      h_raa_cent[r][ic]->SetDirectory(nullptr);

      for (int ib = 0; ib < h_yield_per_event[r][isel]->GetNbinsX(); ++ib) {
        if (ib < 3 || ib >= 10) continue;
        h_raa_cent[r][ic]->SetBinContent(ib + 1, h_yield_per_event[r][isel]->GetBinContent(ib + 1));
      }
    }
  }

  TH1D* h_raa_incl[kNR] = {};
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    h_raa_incl[r] = static_cast<TH1D*>(h_yield_per_event[r][0]->Clone(
        Form("h_raa_incl_mbdeff_%s", rs)));
    h_raa_incl[r]->Reset("ICES");
    h_raa_incl[r]->SetDirectory(nullptr);

    for (int ib = 0; ib < h_yield_per_event[r][0]->GetNbinsX(); ++ib) {
      if (ib < 3 || ib >= 10) continue;
      h_raa_incl[r]->SetBinContent(ib + 1, h_yield_per_event[r][0]->GetBinContent(ib + 1));
    }
  }

  TH1D* hnom_yield_density[kNR][kNSel]        = {};
  TH1D* hnom_rcp[kNR][nCentBins - 1]          = {};
  TH1D* hnom_rcp_lowcent[kNR][nCentBins - 2]  = {};
  TH1D* hnom_raa_cent[kNR][nCentBins]         = {};
  TH1D* hnom_raa_incl[kNR]                    = {};

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int isel = 0; isel < kNSel; ++isel) {
      const std::string ssuf = sel_suffix(isel);
      hnom_yield_density[r][isel] = static_cast<TH1D*>(
          fnominal->Get(Form("h_oo_yield_density%s_%s", ssuf.c_str(), rs)));
      if (!hnom_yield_density[r][isel]) {
        std::cerr << "get_final_spectra_sys_mbdeff: missing nominal h_oo_yield_density"
                  << ssuf << "_" << rs << std::endl;
        return;
      }
    }
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      hnom_rcp[r][ic] = static_cast<TH1D*>(fnominal->Get(Form("h_rcp_%d_%s", ic, rs)));
      if (!hnom_rcp[r][ic]) {
        std::cerr << "get_final_spectra_sys_mbdeff: missing nominal h_rcp_" << ic << "_" << rs << std::endl;
        return;
      }
    }
    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      hnom_rcp_lowcent[r][ic] = static_cast<TH1D*>(fnominal->Get(Form("h_rcp_lowcent_%d_%s", ic, rs)));
      if (!hnom_rcp_lowcent[r][ic]) {
        std::cerr << "get_final_spectra_sys_mbdeff: missing nominal h_rcp_lowcent_" << ic << "_" << rs << std::endl;
        return;
      }
    }
    for (int ic = 0; ic < nCentBins; ++ic) {
      {
        const std::string ssuf_n = sel_suffix(ic + 1);
        TH1D* hy = static_cast<TH1D*>(fnominal->Get(Form("h_oo_yield_per_event%s_%s", ssuf_n.c_str(), rs)));
        if (!hy) { std::cerr << "missing nominal h_oo_yield_per_event" << ssuf_n << "_" << rs << std::endl; return; }
        hnom_raa_cent[r][ic] = static_cast<TH1D*>(hy->Clone(Form("hnom_raa_cent%d_%s", ic, rs)));
        hnom_raa_cent[r][ic]->Reset("ICES");
        hnom_raa_cent[r][ic]->SetDirectory(nullptr);
        for (int ib = 0; ib < hy->GetNbinsX(); ++ib) {
          if (ib < 3 || ib >= 10) continue;
          hnom_raa_cent[r][ic]->SetBinContent(ib + 1, hy->GetBinContent(ib + 1));
        }
      }
    }
    TH1D* hnom_yld_per_event_incl = static_cast<TH1D*>(fnominal->Get(Form("h_oo_yield_per_event_%s", rs)));
    if (!hnom_yld_per_event_incl) {
      std::cerr << "get_final_spectra_sys_mbdeff: missing nominal h_oo_yield_per_event_" << rs << std::endl;
      return;
    }
    hnom_raa_incl[r] = static_cast<TH1D*>(hnom_yld_per_event_incl->Clone(Form("hnom_raa_incl_%s", rs)));
    hnom_raa_incl[r]->Reset("ICES");
    hnom_raa_incl[r]->SetDirectory(nullptr);
    for (int ib = 0; ib < hnom_yld_per_event_incl->GetNbinsX(); ++ib) {
      if (ib < 3 || ib >= 10) continue;
      hnom_raa_incl[r]->SetBinContent(ib + 1, hnom_yld_per_event_incl->GetBinContent(ib + 1));
    }
  }

  TFile* fout = TFile::Open(
      Form("mbdeff_systematics_dijet%d_ptrecoweight0.root", dijet_num), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "get_final_spectra_sys_mbdeff: failed to create output file" << std::endl;
    return;
  }

  // Spectrum (yield density) per selection, per R
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int isel = 0; isel < kNSel; ++isel) {
      TH1D* hup = make_rel_unc(h_yield_density[r][isel], hnom_yield_density[r][isel],
                               Form("h_unc_spectrum_mbdeff_up%s_%s", sel_out_suffix(isel), rs));
      TH1D* hdn = make_neg_clone(hup, Form("h_unc_spectrum_mbdeff_down%s_%s", sel_out_suffix(isel), rs));
      hup->Write();
      hdn->Write();
      static_cast<TH1D*>(hup->Clone(Form("h_unc_oo_yield_mbdeff_up%s_%s", sel_out_suffix(isel), rs)))->Write();
      static_cast<TH1D*>(hdn->Clone(Form("h_unc_oo_yield_mbdeff_down%s_%s", sel_out_suffix(isel), rs)))->Write();
    }

    // RCP (denominator: 60-80%)
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      TH1D* hup = make_rel_unc(h_rcp[r][ic], hnom_rcp[r][ic],
                               Form("h_unc_rcp_mbdeff_up_%s_%s", cent_tag(ic), rs));
      TH1D* hdn = make_neg_clone(hup, Form("h_unc_rcp_mbdeff_down_%s_%s", cent_tag(ic), rs));
      hup->Write();
      hdn->Write();
    }

    // RCP_lowcent (denominator: 40-60%)
    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      TH1D* hup = make_rel_unc(h_rcp_lowcent[r][ic], hnom_rcp_lowcent[r][ic],
                               Form("h_unc_rcp_lowcent_mbdeff_up_%s_%s", cent_tag(ic), rs));
      TH1D* hdn = make_neg_clone(hup, Form("h_unc_rcp_lowcent_mbdeff_down_%s_%s", cent_tag(ic), rs));
      hup->Write();
      hdn->Write();
    }

    // Per-centrality RAA
    for (int ic = 0; ic < nCentBins; ++ic) {
      TH1D* hup = make_rel_unc(h_raa_cent[r][ic], hnom_raa_cent[r][ic],
                               Form("h_unc_raa_%s_mbdeff_up_%s", cent_tag(ic), rs));
      TH1D* hdn = make_neg_clone(hup, Form("h_unc_raa_%s_mbdeff_down_%s", cent_tag(ic), rs));
      hup->Write();
      hdn->Write();
    }

    // Inclusive RAA
    {
      TH1D* hup = make_rel_unc(h_raa_incl[r], hnom_raa_incl[r],
                               Form("h_unc_raa_incl_mbdeff_up_%s", rs));
      TH1D* hdn = make_neg_clone(hup, Form("h_unc_raa_incl_mbdeff_down_%s", rs));
      hup->Write();
      hdn->Write();
    }

    // Also write the absolute varied spectra for cross-checks
    for (int isel = 0; isel < kNSel; ++isel) {
      h_yield_density[r][isel]->Write();
      h_yield_per_event[r][isel]->Write();
    }
    for (int ic = 0; ic < nCentBins - 1; ++ic) h_rcp[r][ic]->Write();
    for (int ic = 0; ic < nCentBins - 2; ++ic) h_rcp_lowcent[r][ic]->Write();
    for (int ic = 0; ic < nCentBins; ++ic)      h_raa_cent[r][ic]->Write();
    h_raa_incl[r]->Write();
  }

  fout->Close();
  fhistmaker->Close();
  fnominal->Close();

  std::cout << "MBDEff systematics written to mbdeff_systematics_dijet" << dijet_num
            << "_ptrecoweight0.root" << std::endl;
}
