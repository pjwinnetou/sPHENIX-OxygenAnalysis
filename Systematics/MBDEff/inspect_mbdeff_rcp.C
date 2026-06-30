#include <iostream>

#include "TFile.h"
#include "TH1D.h"

void print_bin(const char* label, TH1D* h, int ib) {
  if (!h) {
    std::cout << label << " missing" << std::endl;
    return;
  }
  std::cout << label
            << " bin=" << ib
            << " center=" << h->GetBinCenter(ib)
            << " content=" << h->GetBinContent(ib)
            << " error=" << h->GetBinError(ib)
            << std::endl;
}

void inspect_mbdeff_rcp()
{
  TFile* fsys = TFile::Open("mbdeff_systematics_dijet0_ptrecoweight0.root", "READ");
  TFile* fvar = TFile::Open("unfolding_output_mbdeff_dijet0_ptrecoweight0.root", "READ");
  TFile* fnom = TFile::Open("../../FinalSpectra/final_spectra_OO_dijet0_ptrecoweight0.root", "READ");
  if (!fsys || !fvar || !fnom) {
    std::cout << "failed to open one or more files" << std::endl;
    return;
  }

  TH1D* h_unc_spec_020  = static_cast<TH1D*>(fsys->Get("h_unc_spectrum_mbdeff_up_020"));
  TH1D* h_unc_spec_6080 = static_cast<TH1D*>(fsys->Get("h_unc_spectrum_mbdeff_up_6080"));
  TH1D* h_unc_rcp_020   = static_cast<TH1D*>(fsys->Get("h_unc_rcp_mbdeff_up_020"));

  TH1D* h_var_spec_020  = static_cast<TH1D*>(fsys->Get("h_yield_density_mbdeff_020"));
  TH1D* h_var_spec_6080 = static_cast<TH1D*>(fsys->Get("h_yield_density_mbdeff_6080"));
  TH1D* h_var_rcp_020   = static_cast<TH1D*>(fsys->Get("h_rcp_mbdeff_020"));

  TH1D* h_nom_spec_020  = static_cast<TH1D*>(fnom->Get("h_oo_yield_density_cent0"));
  TH1D* h_nom_spec_6080 = static_cast<TH1D*>(fnom->Get("h_oo_yield_density_cent3"));
  TH1D* h_nom_rcp_020   = static_cast<TH1D*>(fnom->Get("h_rcp_0"));

  std::cout << "=== uncertainty hists ===" << std::endl;
  print_bin("h_unc_spectrum_mbdeff_up_020", h_unc_spec_020, 3);
  print_bin("h_unc_spectrum_mbdeff_up_6080", h_unc_spec_6080, 3);
  print_bin("h_unc_rcp_mbdeff_up_020", h_unc_rcp_020, 3);

  std::cout << "=== varied absolute hists ===" << std::endl;
  print_bin("h_yield_density_mbdeff_020", h_var_spec_020, 3);
  print_bin("h_yield_density_mbdeff_6080", h_var_spec_6080, 3);
  print_bin("h_rcp_mbdeff_020", h_var_rcp_020, 3);

  std::cout << "=== nominal absolute hists ===" << std::endl;
  print_bin("h_oo_yield_density_cent0", h_nom_spec_020, 3);
  print_bin("h_oo_yield_density_cent3", h_nom_spec_6080, 3);
  print_bin("h_rcp_0", h_nom_rcp_020, 3);
}
