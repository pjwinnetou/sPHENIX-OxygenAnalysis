// JER systematic on the pp cross section.
//
// Mirrors get_final_spectra_sys_jes_pp.cc but uses the NOMINAL data hist
// (JER does not vary data). For each variation (jer_up, jer_down) the
// nominal data is unfolded with the JER-tagged response/purity/efficiency
// at the JER-tagged best-iter, then the relative shift vs the nominal
// cross section is computed.
//
// Output: jer_systematics_pp.root
//   - h_xs_jer_up, h_xs_jer_down                       (absolute varied)
//   - h_unc_xs_jer_up, h_unc_xs_jer_down               (relative shift per bin)
//   - selected_iter_jer_{up,down} (TParameter<int>)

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

int load_best_iter(const char* jer_tag, int fallback)
{
  const std::string path = Form("itertotal_%s_pp_bin3to9.root", jer_tag);
  TFile* f = TFile::Open(path.c_str(), "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "load_best_iter: missing " << path
              << "; using fallback iter=" << fallback << std::endl;
    if (f) f->Close();
    return fallback;
  }
  TParameter<int>* p = static_cast<TParameter<int>*>(f->Get("selected_iter_total_metric_pp"));
  if (!p) {
    std::cerr << "load_best_iter: missing selected_iter_total_metric_pp in " << path
              << "; using fallback iter=" << fallback << std::endl;
    f->Close();
    return fallback;
  }
  const int iter = p->GetVal();
  f->Close();
  return (iter > 0) ? iter : fallback;
}

TH1D* compute_varied_xs(const char* jer_tag, int& used_iter)
{
  const std::string unfold_path = Form("unfolding_output_%s_pp.root", jer_tag);
  TFile* funfold = TFile::Open(unfold_path.c_str(), "READ");
  TFile* fdata   = TFile::Open(kDataPath, "READ");
  if (!funfold || funfold->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "compute_varied_xs: failed to open inputs for " << jer_tag << std::endl;
    return nullptr;
  }

  RooUnfoldResponse* response = static_cast<RooUnfoldResponse*>(funfold->Get("response"));
  TH1D* hdata       = static_cast<TH1D*>(fdata->Get(PPUnfolding::data_hist_name()));
  TH1D* hpurity     = static_cast<TH1D*>(funfold->Get("h_purity"));
  TH1D* hefficiency = static_cast<TH1D*>(funfold->Get("h_efficiency"));
  if (!response || !hdata || !hpurity || !hefficiency) {
    std::cerr << "compute_varied_xs: missing inputs for " << jer_tag << std::endl;
    funfold->Close();
    fdata->Close();
    return nullptr;
  }

  used_iter = load_best_iter(jer_tag, 3);

  TH1D* hpc = static_cast<TH1D*>(hdata->Clone(Form("h_purity_corrected_%s_pp", jer_tag)));
  hpc->SetDirectory(nullptr);
  hpc->Multiply(hpurity);

  RooUnfoldBayes unfold(response, hpc, used_iter);
  TH1D* htmp = static_cast<TH1D*>(unfold.Hunfold());
  TH1D* hunfolded = static_cast<TH1D*>(htmp->Clone(Form("h_final_unfolded_%s_pp", jer_tag)));
  hunfolded->SetDirectory(nullptr);
  hunfolded->Divide(hefficiency);

  TH1D* hxs = static_cast<TH1D*>(hunfolded->Clone(Form("h_xs_%s", jer_tag)));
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

void get_final_spectra_sys_jer_pp()
{
  TFile* fnom = TFile::Open(kNominalSpectraFile, "READ");
  if (!fnom || fnom->IsZombie()) {
    std::cerr << "get_final_spectra_sys_jer_pp: cannot open " << kNominalSpectraFile << std::endl;
    return;
  }
  TH1D* hxs_nom = static_cast<TH1D*>(fnom->Get(kNominalSpectrumHist));
  if (!hxs_nom) {
    std::cerr << "get_final_spectra_sys_jer_pp: missing " << kNominalSpectrumHist << " in " << kNominalSpectraFile << std::endl;
    fnom->Close();
    return;
  }

  int iter_up = -1, iter_down = -1;
  TH1D* hxs_up   = compute_varied_xs("jer_up",   iter_up);
  TH1D* hxs_down = compute_varied_xs("jer_down", iter_down);
  if (!hxs_up || !hxs_down) {
    std::cerr << "get_final_spectra_sys_jer_pp: variation computation failed" << std::endl;
    fnom->Close();
    return;
  }

  TH1D* h_unc_up   = make_rel_unc(hxs_up,   hxs_nom, "h_unc_xs_jer_up");
  TH1D* h_unc_down = make_rel_unc(hxs_down, hxs_nom, "h_unc_xs_jer_down");

  TFile* fout = TFile::Open("jer_systematics_pp.root", "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "get_final_spectra_sys_jer_pp: failed to create jer_systematics_pp.root" << std::endl;
    fnom->Close();
    return;
  }
  hxs_up->Write();
  hxs_down->Write();
  h_unc_up->Write();
  h_unc_down->Write();
  TParameter<int>("selected_iter_jer_up",   iter_up).Write();
  TParameter<int>("selected_iter_jer_down", iter_down).Write();
  fout->Close();

  std::cout << "JER sys pp iterations: up=" << iter_up << ", down=" << iter_down << std::endl;
  std::cout << "Wrote jer_systematics_pp.root" << std::endl;

  delete hxs_up;
  delete hxs_down;
  delete h_unc_up;
  delete h_unc_down;
  fnom->Close();
}
