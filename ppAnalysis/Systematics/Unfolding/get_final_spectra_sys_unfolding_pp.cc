// Unfolding-iteration systematic for the pp analysis.
//
// Mirrors OO Systematics/Unfolding/get_final_spectra_sys_unfolding.cc:
// re-unfold the nominal data with the nominal response / purity / efficiency,
// but using (nominal selected_iter + 1) Bayes iterations. This is a single
// variation, symmetrized as down = -up.
//
// Output: unfolding_systematics_pp.root
//   - h_xs_unfold_iterplus             absolute iter+1 cross section
//   - h_unc_xs_unfold_up / _down       signed relative systematic
//   - selected_iter_nominal / _plus    TParameter<int>

#include <iostream>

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
const char* kUnfoldFile          = "../../Unfolding/unfolding_output_pp.root";
const char* kDataFile            = "../../HistMaker/inputdatarecohist_pp.root";
const char* kIterScanFile        = "../../Unfolding/itertotal_pp_bin3to9.root";
const char* kBestIterParam       = "selected_iter_total_metric_pp";
const char* kNominalSpectraFile  = "../../FinalSpectra/final_spectrum_pp.root";
const char* kNominalSpectrumHist = "h_cross_section_pp";

int load_nominal_iter(const int fallback)
{
  TFile* f = TFile::Open(kIterScanFile, "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "load_nominal_iter: missing " << kIterScanFile
              << "; using fallback iter=" << fallback << std::endl;
    if (f) f->Close();
    return fallback;
  }

  TParameter<int>* p = static_cast<TParameter<int>*>(f->Get(kBestIterParam));
  if (!p) {
    std::cerr << "load_nominal_iter: missing " << kBestIterParam
              << "; using fallback iter=" << fallback << std::endl;
    f->Close();
    return fallback;
  }

  const int iter = p->GetVal();
  f->Close();
  return (iter > 0) ? iter : fallback;
}

TH1D* compute_xs_at_iter(const int iter)
{
  TFile* funfold = TFile::Open(kUnfoldFile, "READ");
  TFile* fdata   = TFile::Open(kDataFile, "READ");
  if (!funfold || funfold->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "compute_xs_at_iter: failed to open inputs" << std::endl;
    if (funfold) funfold->Close();
    if (fdata) fdata->Close();
    return nullptr;
  }

  RooUnfoldResponse* response = static_cast<RooUnfoldResponse*>(funfold->Get("response"));
  TH1D* hdata       = static_cast<TH1D*>(fdata->Get(PPUnfolding::data_hist_name()));
  TH1D* hpurity     = static_cast<TH1D*>(funfold->Get("h_purity"));
  TH1D* hefficiency = static_cast<TH1D*>(funfold->Get("h_efficiency"));
  if (!response || !hdata || !hpurity || !hefficiency) {
    std::cerr << "compute_xs_at_iter: missing response/data/purity/efficiency" << std::endl;
    funfold->Close();
    fdata->Close();
    return nullptr;
  }

  TH1D* hpurity_corrected = static_cast<TH1D*>(hdata->Clone("h_purity_corrected_unfold_pp"));
  hpurity_corrected->SetDirectory(nullptr);
  hpurity_corrected->Multiply(hpurity);

  RooUnfoldBayes unfold(response, hpurity_corrected, iter);
  TH1D* htmp = static_cast<TH1D*>(unfold.Hunfold());
  TH1D* hunfolded = static_cast<TH1D*>(htmp->Clone("h_final_unfolded_unfold_pp"));
  hunfolded->SetDirectory(nullptr);
  hunfolded->Divide(hefficiency);

  TH1D* hxs = static_cast<TH1D*>(hunfolded->Clone("h_xs_unfold_iterplus"));
  hxs->SetDirectory(nullptr);
  hxs->Scale(1.0 / kJetEtaAcceptance);
  TH1ScaleByWidth(hxs);
  hxs->Scale(1.0 / kPpTotalLumiPbInv);

  delete hpurity_corrected;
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

TH1D* make_negated(TH1D* hup, const char* name)
{
  TH1D* h = static_cast<TH1D*>(hup->Clone(name));
  h->SetDirectory(nullptr);
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
    h->SetBinContent(ib, -hup->GetBinContent(ib));
    h->SetBinError(ib, 0.0);
  }
  return h;
}
}  // namespace

void get_final_spectra_sys_unfolding_pp()
{
  TFile* fnom = TFile::Open(kNominalSpectraFile, "READ");
  if (!fnom || fnom->IsZombie()) {
    std::cerr << "get_final_spectra_sys_unfolding_pp: cannot open "
              << kNominalSpectraFile << std::endl;
    if (fnom) fnom->Close();
    return;
  }

  TH1D* hxs_nom = static_cast<TH1D*>(fnom->Get(kNominalSpectrumHist));
  if (!hxs_nom) {
    std::cerr << "get_final_spectra_sys_unfolding_pp: missing "
              << kNominalSpectrumHist << std::endl;
    fnom->Close();
    return;
  }

  const int iter_nominal = load_nominal_iter(3);
  const int iter_plus = iter_nominal + 1;
  TH1D* hxs_plus = compute_xs_at_iter(iter_plus);
  if (!hxs_plus) {
    fnom->Close();
    return;
  }

  TH1D* h_unc_up   = make_rel_unc(hxs_plus, hxs_nom, "h_unc_xs_unfold_up");
  TH1D* h_unc_down = make_negated(h_unc_up, "h_unc_xs_unfold_down");

  TFile* fout = TFile::Open("unfolding_systematics_pp.root", "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "get_final_spectra_sys_unfolding_pp: failed to create output" << std::endl;
    if (fout) fout->Close();
    delete hxs_plus;
    delete h_unc_up;
    delete h_unc_down;
    fnom->Close();
    return;
  }

  hxs_plus->Write();
  h_unc_up->Write();
  h_unc_down->Write();
  TParameter<int>("selected_iter_nominal", iter_nominal).Write();
  TParameter<int>("selected_iter_plus", iter_plus).Write();
  fout->Close();

  std::cout << "Unfolding-iteration sys pp: nominal iter=" << iter_nominal
            << " plus iter=" << iter_plus << std::endl;
  std::cout << "Wrote unfolding_systematics_pp.root" << std::endl;

  delete hxs_plus;
  delete h_unc_up;
  delete h_unc_down;
  fnom->Close();
}
