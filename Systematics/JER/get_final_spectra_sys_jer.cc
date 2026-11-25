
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

  void load_nominal_iterations(const std::string& nominal_tag, const char* rs, int* itersel)
  {
    TFile* f = TFile::Open(Form("../../Unfolding/itertotal_%s_bin4to9.root", nominal_tag.c_str()), "READ");
    bool found = (f && !f->IsZombie());
    if (!found) {
      if (f) f->Close();
      f = TFile::Open(Form("../../Unfolding/iter_stability_%s.root", nominal_tag.c_str()), "READ");
      found = (f && !f->IsZombie());
    }

    if (!found) {
      std::cerr << "Cannot open nominal iteration file for " << nominal_tag
                << "; using fallback iterations" << std::endl;
      return;
    }

    for (int isel = 0; isel < kNSel; ++isel) {
      TParameter<int>* p = static_cast<TParameter<int>*>(
          f->Get(Form("selected_iter_total_metric_%s_%s", sel_label(isel), rs)));
      if (!p) p = static_cast<TParameter<int>*>(
          f->Get(Form("selected_iter_nolastbin_pvalue_%s_%s", sel_label(isel), rs)));
      if (p && p->GetVal() > 0) itersel[isel] = p->GetVal();
    }
    f->Close();
  }

  TH1D* make_unc(TH1D* hvar, TH1D* hnom, const char* name)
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
}

void get_final_spectra_sys_jer(bool applyDijetCut = false)
{
  const int dijet_num = applyDijetCut ? 1 : 0;
  const std::string tag = UnfoldingWorkflow::option_tag(false, applyDijetCut, false);

  TFile* fhistmaker = TFile::Open(
      Form("../../HistMaker/inputdatarecohist_jet_isMB0_dijet%d.root", dijet_num), "READ");
  TFile* fnominal = TFile::Open(
      Form("../../FinalSpectra/final_spectra_OO_%s.root", tag.c_str()), "READ");

  if (!fhistmaker || fhistmaker->IsZombie() ||
      !fnominal   || fnominal->IsZombie()) {
    std::cerr << "get_final_spectra_sys_jer: failed to open common input files" << std::endl;
    return;
  }

  // Load nominal data histograms per-R
  TH1D* hdata_nom[kNR][kNSel] = {};
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    {
      TH1D* h = static_cast<TH1D*>(fhistmaker->Get(Form("h_sub_jet_pt_calib_cent_all_%s", rs)));
      if (!h) {
        std::cerr << "get_final_spectra_sys_jer: missing h_sub_jet_pt_calib_cent_all_" << rs << std::endl;
        return;
      }
      hdata_nom[r][0] = static_cast<TH1D*>(h->Clone(Form("hdata_nom_all_%s", rs)));
      hdata_nom[r][0]->SetDirectory(nullptr);
    }
    for (int icent = 0; icent < nCentBins; ++icent) {
      TH1D* h = static_cast<TH1D*>(fhistmaker->Get(Form("h_sub_jet_pt_calib_cent_%d_%s", icent, rs)));
      if (!h) {
        std::cerr << "get_final_spectra_sys_jer: missing h_sub_jet_pt_calib_cent_" << icent << "_" << rs << std::endl;
        return;
      }
      hdata_nom[r][icent + 1] = static_cast<TH1D*>(h->Clone(Form("hdata_nom_cent%d_%s", icent, rs)));
      hdata_nom[r][icent + 1]->SetDirectory(nullptr);
    }
  }
  fhistmaker->Close();

  const char* jer_names[2] = {"jer_up", "jer_down"};

  TFile* fout = TFile::Open(
      Form("jer_systematics_dijet%d_ptrecoweight0.root", dijet_num), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "get_final_spectra_sys_jer: failed to create output file" << std::endl;
    return;
  }

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];

    TH1D* h_yield_density[2][kNSel]   = {};
    TH1D* h_yield_per_event[2][kNSel] = {};
    TH1D* hunfolded_xsec[2][kNSel]    = {};

    for (int iv = 0; iv < 2; ++iv) {
      int itersel[kNSel] = {3, 1, 1, 1, 1};
      load_nominal_iterations(tag, rs, itersel);
      std::cout << "JER sys nominal iterations (" << jer_names[iv] << " " << rs << "):";
      for (int isel = 0; isel < kNSel; ++isel)
        std::cout << " " << sel_label(isel) << "=" << itersel[isel];
      std::cout << std::endl;

      // Each variation has its own response matrix file
      TFile* funfold = TFile::Open(
          Form("unfolding_output_%s_dijet%d_ptrecoweight0.root", jer_names[iv], dijet_num), "READ");
      if (!funfold || funfold->IsZombie()) {
        std::cerr << "get_final_spectra_sys_jer: failed to open " << jer_names[iv]
                  << " unfolding output" << std::endl;
        return;
      }

      for (int isel = 0; isel < kNSel; ++isel) {
        const std::string ssuf = sel_suffix(isel);

        TH1D* hpur  = static_cast<TH1D*>(funfold->Get(Form("h_purity%s_nominal_%s",     ssuf.c_str(), rs)));
        TH1D* heff  = static_cast<TH1D*>(funfold->Get(Form("h_efficiency%s_nominal_%s", ssuf.c_str(), rs)));
        RooUnfoldResponse* resp = static_cast<RooUnfoldResponse*>(
            funfold->Get(Form("response%s_nominal_%s", ssuf.c_str(), rs)));

        if (!hpur || !heff || !resp) {
          std::cerr << "get_final_spectra_sys_jer: missing response/purity/efficiency for "
                    << jer_names[iv] << " " << sel_label(isel) << " " << rs << std::endl;
          funfold->Close();
          return;
        }

        TH1D* hpc = static_cast<TH1D*>(hdata_nom[r][isel]->Clone(
            Form("hpurity_corr_%s%s_%s", jer_names[iv], ssuf.c_str(), rs)));
        hpc->SetDirectory(nullptr);
        hpc->Multiply(hpur);

        RooUnfoldBayes unfold(resp, hpc, itersel[isel]);
        TH1D* htmp = static_cast<TH1D*>(unfold.Hunfold());

        TH1D* hu = static_cast<TH1D*>(htmp->Clone(
            Form("hunfolded_%s%s_%s", jer_names[iv], ssuf.c_str(), rs)));
        hu->SetDirectory(nullptr);
        hu->Divide(heff);
        hu->Scale(1.0 / kJetEtaAcceptance);
        TH1ScaleByWidth(hu);

        h_yield_density[iv][isel] = static_cast<TH1D*>(hu->Clone(
            Form("h_yield_density_%s%s_%s", jer_names[iv], sel_out_suffix(isel), rs)));
        h_yield_density[iv][isel]->SetDirectory(nullptr);

        h_yield_per_event[iv][isel] = static_cast<TH1D*>(hu->Clone(
            Form("h_yield_per_event_%s%s_%s", jer_names[iv], sel_out_suffix(isel), rs)));
        h_yield_per_event[iv][isel]->SetDirectory(nullptr);
        h_yield_per_event[iv][isel]->Scale(1.0 / OOSampledEventsForSelection(isel));

        hu->Scale(1.0 / OOCrossSectionNormForSelection(isel));
        hunfolded_xsec[iv][isel] = hu;

        delete hpc;
      }
      funfold->Close();
    }

    TH1D* h_rcp[2][nCentBins - 1] = {};
    for (int iv = 0; iv < 2; ++iv) {
      for (int ic = 0; ic < nCentBins - 1; ++ic) {
        h_rcp[iv][ic] = static_cast<TH1D*>(hunfolded_xsec[iv][ic + 1]->Clone(
            Form("h_rcp_%s_%s_%s", jer_names[iv], cent_tag(ic), rs)));
        h_rcp[iv][ic]->SetDirectory(nullptr);
        h_rcp[iv][ic]->Divide(hunfolded_xsec[iv][nCentBins]);
        h_rcp[iv][ic]->Scale(Ncoll[nCentBins - 1] / Ncoll[ic]);
      }
    }

    TH1D* h_rcp_lowcent[2][nCentBins - 2] = {};
    for (int iv = 0; iv < 2; ++iv) {
      for (int ic = 0; ic < nCentBins - 2; ++ic) {
        h_rcp_lowcent[iv][ic] = static_cast<TH1D*>(hunfolded_xsec[iv][ic + 1]->Clone(
            Form("h_rcp_lowcent_%s_%s_%s", jer_names[iv], cent_tag(ic), rs)));
        h_rcp_lowcent[iv][ic]->SetDirectory(nullptr);
        h_rcp_lowcent[iv][ic]->Divide(hunfolded_xsec[iv][nCentBins - 1]);
        h_rcp_lowcent[iv][ic]->Scale(Ncoll[nCentBins - 2] / Ncoll[ic]);
      }
    }

    TH1D* h_raa_cent[2][nCentBins] = {};
    for (int iv = 0; iv < 2; ++iv) {
      for (int ic = 0; ic < nCentBins; ++ic) {
        const int isel          = ic + 1;

        h_raa_cent[iv][ic] = static_cast<TH1D*>(h_yield_per_event[iv][isel]->Clone(
            Form("h_raa_%s_%s_%s", cent_tag(ic), jer_names[iv], rs)));
        h_raa_cent[iv][ic]->Reset("ICES");
        h_raa_cent[iv][ic]->SetDirectory(nullptr);

        for (int ib = 0; ib < h_yield_per_event[iv][isel]->GetNbinsX(); ++ib) {
          if (ib < 3 || ib >= 10) continue;
          h_raa_cent[iv][ic]->SetBinContent(ib + 1, h_yield_per_event[iv][isel]->GetBinContent(ib + 1));
        }
      }
    }

    TH1D* h_raa_incl[2] = {};
    for (int iv = 0; iv < 2; ++iv) {
      h_raa_incl[iv] = static_cast<TH1D*>(h_yield_per_event[iv][0]->Clone(
          Form("h_raa_incl_%s_%s", jer_names[iv], rs)));
      h_raa_incl[iv]->Reset("ICES");
      h_raa_incl[iv]->SetDirectory(nullptr);

      for (int ib = 0; ib < h_yield_per_event[iv][0]->GetNbinsX(); ++ib) {
        if (ib < 3 || ib >= 10) continue;
        h_raa_incl[iv]->SetBinContent(ib + 1, h_yield_per_event[iv][0]->GetBinContent(ib + 1));
      }
    }

    TH1D* hnom_yield_density[kNSel]        = {};
    TH1D* hnom_rcp[nCentBins - 1]          = {};
    TH1D* hnom_rcp_lowcent[nCentBins - 2]  = {};
    TH1D* hnom_raa_cent[nCentBins]         = {};
    TH1D* hnom_raa_incl                    = nullptr;

    for (int isel = 0; isel < kNSel; ++isel) {
      const std::string ssuf = sel_suffix(isel);
      hnom_yield_density[isel] = static_cast<TH1D*>(
          fnominal->Get(Form("h_oo_yield_density%s_%s", ssuf.c_str(), rs)));
      if (!hnom_yield_density[isel]) {
        std::cerr << "get_final_spectra_sys_jer: missing nominal h_oo_yield_density" << ssuf << "_" << rs << std::endl;
        return;
      }
    }
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      hnom_rcp[ic] = static_cast<TH1D*>(fnominal->Get(Form("h_rcp_%d_%s", ic, rs)));
      if (!hnom_rcp[ic]) {
        std::cerr << "get_final_spectra_sys_jer: missing nominal h_rcp_" << ic << "_" << rs << std::endl;
        return;
      }
    }
    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      hnom_rcp_lowcent[ic] = static_cast<TH1D*>(fnominal->Get(Form("h_rcp_lowcent_%d_%s", ic, rs)));
      if (!hnom_rcp_lowcent[ic]) {
        std::cerr << "get_final_spectra_sys_jer: missing nominal h_rcp_lowcent_" << ic << "_" << rs << std::endl;
        return;
      }
    }
    for (int ic = 0; ic < nCentBins; ++ic) {
      const std::string ssuf_n = sel_suffix(ic + 1);
      TH1D* hy = static_cast<TH1D*>(fnominal->Get(Form("h_oo_yield_per_event%s_%s", ssuf_n.c_str(), rs)));
      if (!hy) {
        std::cerr << "get_final_spectra_sys_jer: missing nominal h_oo_yield_per_event" << ssuf_n << "_" << rs << std::endl;
        return;
      }
      hnom_raa_cent[ic] = static_cast<TH1D*>(hy->Clone(Form("hnom_raa_cent%d_%s", ic, rs)));
      hnom_raa_cent[ic]->Reset("ICES");
      hnom_raa_cent[ic]->SetDirectory(nullptr);
      for (int ib = 0; ib < hy->GetNbinsX(); ++ib) {
        if (ib < 3 || ib >= 10) continue;
        hnom_raa_cent[ic]->SetBinContent(ib + 1, hy->GetBinContent(ib + 1));
      }
    }
    TH1D* hnom_yld_per_event_incl = static_cast<TH1D*>(fnominal->Get(Form("h_oo_yield_per_event_%s", rs)));
    if (!hnom_yld_per_event_incl) {
      std::cerr << "get_final_spectra_sys_jer: missing nominal h_oo_yield_per_event_" << rs << std::endl;
      return;
    }
    {
      hnom_raa_incl = static_cast<TH1D*>(hnom_yld_per_event_incl->Clone(Form("hnom_raa_incl_%s", rs)));
      hnom_raa_incl->Reset("ICES");
      hnom_raa_incl->SetDirectory(nullptr);
      for (int ib = 0; ib < hnom_yld_per_event_incl->GetNbinsX(); ++ib) {
        if (ib < 3 || ib >= 10) continue;
        hnom_raa_incl->SetBinContent(ib + 1, hnom_yld_per_event_incl->GetBinContent(ib + 1));
      }
    }

    fout->cd();
    for (int iv = 0; iv < 2; ++iv) {
      for (int isel = 0; isel < kNSel; ++isel) {
        TH1D* h = make_unc(h_yield_density[iv][isel],
                            hnom_yield_density[isel],
                            Form("h_unc_spectrum_%s%s_%s", jer_names[iv], sel_out_suffix(isel), rs));
        h->Write();
        TH1D* h_oo = static_cast<TH1D*>(h->Clone(Form("h_unc_oo_yield_%s%s_%s", jer_names[iv], sel_out_suffix(isel), rs)));
        h_oo->Write();
      }
      for (int ic = 0; ic < nCentBins - 1; ++ic) {
        TH1D* h = make_unc(h_rcp[iv][ic],
                            hnom_rcp[ic],
                            Form("h_unc_rcp_%s_%s_%s", jer_names[iv], cent_tag(ic), rs));
        h->Write();
      }
      for (int ic = 0; ic < nCentBins - 2; ++ic) {
        TH1D* h = make_unc(h_rcp_lowcent[iv][ic],
                            hnom_rcp_lowcent[ic],
                            Form("h_unc_rcp_lowcent_%s_%s_%s", jer_names[iv], cent_tag(ic), rs));
        h->Write();
      }
      for (int ic = 0; ic < nCentBins; ++ic) {
        TH1D* h = make_unc(h_raa_cent[iv][ic],
                            hnom_raa_cent[ic],
                            Form("h_unc_raa_%s_%s_%s", cent_tag(ic), jer_names[iv], rs));
        h->Write();
      }
      {
        TH1D* h = make_unc(h_raa_incl[iv],
                            hnom_raa_incl,
                            Form("h_unc_raa_incl_%s_%s", jer_names[iv], rs));
        h->Write();
      }

      for (int isel = 0; isel < kNSel; ++isel) {
        h_yield_density[iv][isel]->Write();
        h_yield_per_event[iv][isel]->Write();
      }
      for (int ic = 0; ic < nCentBins - 1; ++ic) h_rcp[iv][ic]->Write();
      for (int ic = 0; ic < nCentBins - 2; ++ic) h_rcp_lowcent[iv][ic]->Write();
      for (int ic = 0; ic < nCentBins; ++ic)      h_raa_cent[iv][ic]->Write();
      h_raa_incl[iv]->Write();
    }
  }  // end r loop

  fout->Close();
  fnominal->Close();

  std::cout << "JER systematics written to jer_systematics_dijet" << dijet_num
            << "_ptrecoweight0.root" << std::endl;
}
