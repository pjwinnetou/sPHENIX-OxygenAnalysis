// JES systematic on the pp cross section.
//
// Mirrors Systematics/JES/get_final_spectra_sys_jes.cc (OO) but for the
// single-inclusive pp spectrum. For each variation (jes_up, jes_down):
//   1. Read nominal response/purity/efficiency from Unfolding/unfolding_output_pp.root.
//   2. Read direction-swapped JES data hist from inputdatarecohist_pp.root.
//   3. Re-unfold at the nominal best iteration (Unfolding/itertotal_pp_bin3to9.root).
//   4. Apply the same global corrections as nominal:
//        / kJetEtaAcceptance, scale-by-width, / kPpTotalLumiPbInv  →  pb/GeV.
// Then compute (var - nom)/nom against the nominal h_cross_section_pp.
//
// Output: jes_systematics_pp.root
//   - h_xs_jes_up, h_xs_jes_down                       (absolute varied)
//   - h_unc_xs_jes_up, h_unc_xs_jes_down               (relative shift per bin)
//   - selected_iter_jes_{up,down} (TParameter<int>)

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
const char* kNominalUnfoldFile = "../../Unfolding/unfolding_output_pp.root";
const char* kNominalIterFile = "../../Unfolding/itertotal_pp_bin3to9.root";
const char* kDataPath = "../../HistMaker/inputdatarecohist_pp.root";

const char* hist_jes_tag(const char* jes_tag)
{
  return (std::string(jes_tag) == "jes_up") ? "jes_down" : "jes_up";
}

int load_nominal_iter(int fallback)
{
  TFile* f = TFile::Open(kNominalIterFile, "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "load_nominal_iter: missing " << kNominalIterFile
              << "; using fallback iter=" << fallback << std::endl;
    if (f) f->Close();
    return fallback;
  }
  TParameter<int>* p = static_cast<TParameter<int>*>(f->Get("selected_iter_total_metric_pp"));
  if (!p) {
    std::cerr << "load_nominal_iter: missing selected_iter_total_metric_pp in " << kNominalIterFile
              << "; using fallback iter=" << fallback << std::endl;
    f->Close();
    return fallback;
  }
  const int iter = p->GetVal();
  f->Close();
  return (iter > 0) ? iter : fallback;
}

TH1D* compute_varied_xs(const char* jes_tag, const int nominal_iter)
{
  TFile* funfold = TFile::Open(kNominalUnfoldFile, "READ");
  TFile* fdata   = TFile::Open(kDataPath, "READ");
  if (!funfold || funfold->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "compute_varied_xs: failed to open inputs for " << jes_tag << std::endl;
    return nullptr;
  }

  const std::string dname = Form("h_sub_jet_pt_calib_%s", hist_jes_tag(jes_tag));
  RooUnfoldResponse* response = static_cast<RooUnfoldResponse*>(funfold->Get("response"));
  TH1D* hdata       = static_cast<TH1D*>(fdata->Get(dname.c_str()));
  TH1D* hpurity     = static_cast<TH1D*>(funfold->Get("h_purity"));
  TH1D* hefficiency = static_cast<TH1D*>(funfold->Get("h_efficiency"));
  if (!response || !hdata || !hpurity || !hefficiency) {
    std::cerr << "compute_varied_xs: missing inputs for " << jes_tag
              << " (data='" << dname << "')" << std::endl;
    funfold->Close();
    fdata->Close();
    return nullptr;
  }

  TH1D* hpc = static_cast<TH1D*>(hdata->Clone(Form("h_purity_corrected_%s_pp", jes_tag)));
  hpc->SetDirectory(nullptr);
  hpc->Multiply(hpurity);

  RooUnfoldBayes unfold(response, hpc, nominal_iter);
  TH1D* htmp = static_cast<TH1D*>(unfold.Hunfold());
  TH1D* hunfolded = static_cast<TH1D*>(htmp->Clone(Form("h_final_unfolded_%s_pp", jes_tag)));
  hunfolded->SetDirectory(nullptr);
  hunfolded->Divide(hefficiency);

  TH1D* hxs = static_cast<TH1D*>(hunfolded->Clone(Form("h_xs_%s", jes_tag)));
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
}

void get_final_spectra_sys_jes_pp()
{
  TFile* fnom = TFile::Open(kNominalSpectraFile, "READ");
  if (!fnom || fnom->IsZombie()) {
    std::cerr << "get_final_spectra_sys_jes_pp: cannot open " << kNominalSpectraFile << std::endl;
    return;
  }
  TH1D* hxs_nom = static_cast<TH1D*>(fnom->Get(kNominalSpectrumHist));
  if (!hxs_nom) {
    std::cerr << "get_final_spectra_sys_jes_pp: missing " << kNominalSpectrumHist
              << " in " << kNominalSpectraFile << std::endl;
    fnom->Close();
    return;
  }

  const int nominal_iter = load_nominal_iter(3);
  TH1D* hxs_up   = compute_varied_xs("jes_up",   nominal_iter);
  TH1D* hxs_down = compute_varied_xs("jes_down", nominal_iter);
  if (!hxs_up || !hxs_down) {
    std::cerr << "get_final_spectra_sys_jes_pp: variation computation failed" << std::endl;
    fnom->Close();
    return;
  }

  TH1D* h_unc_up   = make_rel_unc(hxs_up,   hxs_nom, "h_unc_xs_jes_up");
  TH1D* h_unc_down = make_rel_unc(hxs_down, hxs_nom, "h_unc_xs_jes_down");

  TFile* fout = TFile::Open("jes_systematics_pp.root", "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "get_final_spectra_sys_jes_pp: failed to create jes_systematics_pp.root" << std::endl;
    fnom->Close();
    return;
  }
  hxs_up->Write();
  hxs_down->Write();
  h_unc_up->Write();
  h_unc_down->Write();
  TParameter<int>("selected_iter_jes_up",   nominal_iter).Write();
  TParameter<int>("selected_iter_jes_down", nominal_iter).Write();
  TParameter<int>("selected_iter_nominal",  nominal_iter).Write();
  fout->Close();

  std::cout << "JES sys pp uses nominal response + nominal iter=" << nominal_iter << std::endl;
  std::cout << "Wrote jes_systematics_pp.root" << std::endl;

  delete hxs_up;
  delete hxs_down;
  delete h_unc_up;
  delete h_unc_down;
  fnom->Close();
}
