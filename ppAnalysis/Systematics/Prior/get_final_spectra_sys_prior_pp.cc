// Prior systematic for the pp cross section.
//
// Coherent version matching the OO prior systematic:
//   - nominal prior points shifted coherently up/down by their bin errors
//   - shifted points refit
//   - pp unfolding re-run with the coherent up/down prior fits
//   - final uncertainty is RMS(rel_up, rel_down), written as +/- symmetric

#include <cmath>
#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "../../Headers/basicplotutils.h"
#include "../../Unfolding/pp_unfolding_utils.h"

namespace
{
  const char* kNominalSpectraFile = "../../FinalSpectra/final_spectrum_pp.root";
  const char* kNominalSpectrumHist = "h_cross_section_pp";
  const char* kDataPath = "../../HistMaker/inputdatarecohist_pp.root";

  int load_nominal_iter(int fallback)
  {
    const char* path = "../../Unfolding/itertotal_pp_bin3to9.root";
    TFile* f = TFile::Open(path, "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "load_nominal_iter: missing " << path
                << "; using fallback iter=" << fallback << std::endl;
      if (f) f->Close();
      return fallback;
    }
    TParameter<int>* p = static_cast<TParameter<int>*>(f->Get("selected_iter_total_metric_pp"));
    const int iter = p ? p->GetVal() : fallback;
    f->Close();
    return (iter > 0) ? iter : fallback;
  }

  TH1D* compute_varied_xs(const char* prior_var, const int iter)
  {
    TFile* funfold = TFile::Open(Form("unfolding_output_prior_%s_pp.root", prior_var), "READ");
    TFile* fdata = TFile::Open(kDataPath, "READ");
    if (!funfold || funfold->IsZombie() || !fdata || fdata->IsZombie()) {
      std::cerr << "compute_varied_xs: failed to open inputs for prior_" << prior_var << std::endl;
      return nullptr;
    }

    RooUnfoldResponse* response = static_cast<RooUnfoldResponse*>(funfold->Get("response"));
    TH1D* hdata = static_cast<TH1D*>(fdata->Get(PPUnfolding::data_hist_name()));
    TH1D* hpurity = static_cast<TH1D*>(funfold->Get("h_purity"));
    TH1D* hefficiency = static_cast<TH1D*>(funfold->Get("h_efficiency"));
    if (!response || !hdata || !hpurity || !hefficiency) {
      std::cerr << "compute_varied_xs: missing inputs for prior_" << prior_var << std::endl;
      funfold->Close();
      fdata->Close();
      return nullptr;
    }

    TH1D* hpc = static_cast<TH1D*>(hdata->Clone(Form("h_purity_corrected_prior_%s_pp", prior_var)));
    hpc->SetDirectory(nullptr);
    hpc->Multiply(hpurity);

    RooUnfoldBayes unfold(response, hpc, iter);
    TH1D* htmp = static_cast<TH1D*>(unfold.Hunfold());
    TH1D* hunfolded = static_cast<TH1D*>(htmp->Clone(Form("h_final_unfolded_prior_%s_pp", prior_var)));
    hunfolded->SetDirectory(nullptr);
    hunfolded->Divide(hefficiency);

    TH1D* hxs = static_cast<TH1D*>(hunfolded->Clone(Form("h_xs_prior_%s", prior_var)));
    hxs->SetDirectory(nullptr);
    hxs->Scale(1.0 / kJetEtaAcceptance);
    TH1ScaleByWidth(hxs);
    hxs->Scale(1.0 / kPpTotalLumiPbInv);

    delete hpc;
    delete hunfolded;
    funfold->Close();
    fdata->Close();
    return hxs;
  }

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

  TH1D* make_rms_sym(TH1D* hrel_up, TH1D* hrel_down, const double sign, const char* name)
  {
    TH1D* h = static_cast<TH1D*>(hrel_up->Clone(name));
    h->SetDirectory(nullptr);
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double up = hrel_up->GetBinContent(ib);
      const double dn = hrel_down->GetBinContent(ib);
      const double rms = std::sqrt(0.5 * (up * up + dn * dn));
      h->SetBinContent(ib, sign * rms);
      h->SetBinError(ib, 0.0);
    }
    return h;
  }
}

void get_final_spectra_sys_prior_pp()
{
  TFile* fnom = TFile::Open(kNominalSpectraFile, "READ");
  if (!fnom || fnom->IsZombie()) {
    std::cerr << "get_final_spectra_sys_prior_pp: cannot open " << kNominalSpectraFile << std::endl;
    return;
  }
  TH1D* hxs_nom = static_cast<TH1D*>(fnom->Get(kNominalSpectrumHist));
  if (!hxs_nom) {
    std::cerr << "get_final_spectra_sys_prior_pp: missing " << kNominalSpectrumHist << std::endl;
    fnom->Close();
    return;
  }

  const int iter = load_nominal_iter(3);
  TH1D* hxs_up = compute_varied_xs("up", iter);
  TH1D* hxs_down = compute_varied_xs("down", iter);
  if (!hxs_up || !hxs_down) {
    fnom->Close();
    return;
  }

  TH1D* rel_up = make_rel(hxs_up, hxs_nom, "rel_xs_prior_up");
  TH1D* rel_down = make_rel(hxs_down, hxs_nom, "rel_xs_prior_down");
  TH1D* h_unc_up = make_rms_sym(rel_up, rel_down, +1.0, "h_unc_xs_prior_up");
  TH1D* h_unc_down = make_rms_sym(rel_up, rel_down, -1.0, "h_unc_xs_prior_down");

  TFile* fout = TFile::Open("prior_systematics_pp.root", "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "get_final_spectra_sys_prior_pp: failed to create prior_systematics_pp.root" << std::endl;
    fnom->Close();
    return;
  }
  hxs_up->Write();
  hxs_down->Write();
  rel_up->Write();
  rel_down->Write();
  h_unc_up->Write();
  h_unc_down->Write();
  TParameter<int>("selected_iter_prior_coherent", iter).Write();
  fout->Close();

  std::cout << "Prior coherent sys pp nominal iteration: " << iter << std::endl;
  std::cout << "Wrote prior_systematics_pp.root" << std::endl;

  delete hxs_up;
  delete hxs_down;
  delete rel_up;
  delete rel_down;
  delete h_unc_up;
  delete h_unc_down;
  fnom->Close();
}
