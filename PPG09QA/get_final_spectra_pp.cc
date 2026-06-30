#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TStyle.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

namespace
{
  // Luminosity constants for pp 200 GeV
  constexpr double kLumiPP         = 69.18246;  // pb^-1
  constexpr double kEtaRange       = 1.4;        // 2 * 0.7

  inline void TH1ScaleByBinWidth(TH1D* h)
  {
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double w = h->GetBinWidth(ib);
      if (w > 0.0) {
        h->SetBinContent(ib, h->GetBinContent(ib) / w);
        h->SetBinError(ib,   h->GetBinError(ib)   / w);
      }
    }
  }

  // Load selected iteration from iter_stability file; fall back to `fallback` if missing
  int load_selected_iter(const bool apply_reco_pt_reweight, const int fallback,
                         const bool apply_reco_emfrac_cut)
  {
    const std::string fname = UnfoldingWorkflowPP::option_root("iter_stability", apply_reco_pt_reweight, apply_reco_emfrac_cut);
    TFile* fstab = TFile::Open(fname.c_str(), "READ");
    if (!fstab || fstab->IsZombie()) {
      std::cerr << "iter_stability file not found (" << fname << "); using fallback iter " << fallback << std::endl;
      return fallback;
    }
    TParameter<int>* piter = static_cast<TParameter<int>*>(fstab->Get("selected_iter_nolastbin_pvalue_all"));
    int sel = fallback;
    if (piter && piter->GetVal() > 0) sel = piter->GetVal();
    else std::cerr << "selected_iter_nolastbin_pvalue_all not found; using fallback iter " << fallback << std::endl;
    fstab->Close();
    return sel;
  }
} // namespace

void get_final_spectra_pp(const bool apply_reco_pt_reweight =false, const int iter =2,
                          const bool apply_reco_emfrac_cut = false)
{
  gStyle->SetOptStat(0);

  // Optionally auto-load iteration from stability file; if iter <= 0, use auto-selected
  const int iter_use = (iter > 0) ? iter : load_selected_iter(apply_reco_pt_reweight, 1, apply_reco_emfrac_cut);
  std::cout << "get_final_spectra_pp: using iteration " << iter_use << std::endl;

  TFile* funfold   = TFile::Open(UnfoldingWorkflowPP::option_root("unfolding_output", apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str(), "READ");
  TFile* fhistmaker = TFile::Open(UnfoldingWorkflowPP::inputdata_file(apply_reco_emfrac_cut), "READ");
  if (!funfold || funfold->IsZombie() || !fhistmaker || fhistmaker->IsZombie()) {
    std::cerr << "Failed to open final-spectra inputs" << std::endl;
    return;
  }

  TH1D* h_data       = static_cast<TH1D*>(fhistmaker->Get("h_sub_jet_pt_calib_all"));
  TH1D* h_purity     = static_cast<TH1D*>(funfold->Get("h_purity_nominal"));
  TH1D* h_efficiency = static_cast<TH1D*>(funfold->Get("h_efficiency_nominal"));
  RooUnfoldResponse* response = static_cast<RooUnfoldResponse*>(funfold->Get("response_nominal"));

  if (!h_data || !h_purity || !h_efficiency || !response) {
    std::cerr << "Missing inputs for pp final spectra" << std::endl;
    fhistmaker->Close(); funfold->Close();
    return;
  }

  // Purity-correct and timing-eff scale the data
  TH1D* h_input = static_cast<TH1D*>(h_data->Clone("h_data_input_pp"));
  h_input->SetDirectory(nullptr);

  // Zero purity errors before multiplication
  TH1D* h_purity_corr = static_cast<TH1D*>(h_purity->Clone("h_purity_corr_pp"));
  h_purity_corr->SetDirectory(nullptr);
  for (int ib = 1; ib <= h_purity_corr->GetNbinsX(); ++ib) h_purity_corr->SetBinError(ib, 0.0);
  h_input->Multiply(h_purity_corr);

  // Unfold
  RooUnfoldBayes unfold(response, h_input, iter_use);
  unfold.SetVerbose(0);
  TH1D* h_stage = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
  h_stage->SetName("h_unfold_stage_pp");
  h_stage->SetDirectory(nullptr);

  // Efficiency correction
  TH1D* h_eff_corr = static_cast<TH1D*>(h_efficiency->Clone("h_efficiency_corr_pp"));
  h_eff_corr->SetDirectory(nullptr);
  for (int ib = 1; ib <= h_eff_corr->GetNbinsX(); ++ib) h_eff_corr->SetBinError(ib, 0.0);

  TH1D* h_unfolded = static_cast<TH1D*>(h_stage->Clone("h_unfolded_pp"));
  h_unfolded->SetDirectory(nullptr);
  h_unfolded->Divide(h_eff_corr);

  // Cross-section: 1/width * 1/(Lumi * eta_range)
  TH1ScaleByBinWidth(h_unfolded);
  h_unfolded->Scale(1.0 / (kLumiPP * kEtaRange));
  h_unfolded->SetTitle(";p_{T}^{truth} [GeV];d^{2}#sigma/dp_{T}d#eta [pb/GeV]");

  // Write output
  const std::string fout_name = UnfoldingWorkflowPP::option_root("final_spectra_pp", apply_reco_pt_reweight, apply_reco_emfrac_cut);
  TFile* fout = TFile::Open(fout_name.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Cannot create " << fout_name << std::endl;
    delete h_input; delete h_purity_corr; delete h_eff_corr;
    delete h_stage; delete h_unfolded;
    fhistmaker->Close(); funfold->Close();
    return;
  }

  h_unfolded->SetName("h_cross_section_pp_all");
  fout->cd();
  h_unfolded->Write();
  h_stage->Write("h_unfold_stage_pp_all");
  h_input->Write("h_data_input_puritycorr_pp_all");
  TParameter<int>("iter_used", iter_use).Write();
  TParameter<double>("lumi_pb_inv", kLumiPP).Write();
  TParameter<double>("eta_range", kEtaRange).Write();

  fout->Close();

  delete h_input;
  delete h_purity_corr;
  delete h_eff_corr;
  delete h_stage;
  delete h_unfolded;

  fhistmaker->Close();
  funfold->Close();

  std::cout << "get_final_spectra_pp: done -> " << fout_name << std::endl;
}
