#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TMatrixD.h"
#include "TParameter.h"
#include "TRandom3.h"

#include "../Headers/basicplotutils.h"
#include "unfold_iter_check_utils_pp.h"
#include "unfolding_workflow_pp.h"

void create_unfold_response_toys_pp(const int ntoys = IterCheckUtils::kNToysDefault,
                                    const int seed = 12345,
                                    const bool apply_reco_pt_reweight = true)
{
  using namespace IterCheckUtils;

  TFile* fnom  = TFile::Open(UnfoldingWorkflowPP::option_root("unfolding_output", apply_reco_pt_reweight).c_str(), "READ");
  TFile* fdata = TFile::Open(UnfoldingWorkflowPP::inputdata_file(), "READ");
  if (!fnom || fnom->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "Failed to open required nominal inputs for response toys" << std::endl;
    return;
  }

  TFile* fout = TFile::Open(UnfoldingWorkflowPP::option_root("unfold_response_toys", apply_reco_pt_reweight).c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create unfold_response_toys file" << std::endl;
    fnom->Close();
    fdata->Close();
    return;
  }

  TParameter<int>("n_response_toys", ntoys).Write();
  TParameter<int>("response_toy_seed", seed).Write();

  TRandom3 rng(seed);
  long long total_clipped_bins = 0;

  // pp: only isel == 0 ("all")
  for (int isel = 0; isel < kSelections; ++isel) {
    const std::string slabel = selection_label(isel);

    TH1D* h_data_input = load_histmaker_data(fdata, isel, Form("h_data_reco_%s_toyinput", slabel.c_str()));
    TH1D* h_purity     = static_cast<TH1D*>(fnom->Get("h_purity_nominal"));
    TH1D* h_efficiency = static_cast<TH1D*>(fnom->Get("h_efficiency_nominal"));
    TH2D* h_response   = static_cast<TH2D*>(fnom->Get("h_response_nominal"));

    if (!h_data_input || !h_purity || !h_efficiency || !h_response) {
      std::cerr << "Missing toy inputs for " << slabel << std::endl;
      continue;
    }

    TH1D* h_purity_corr = clone_hist(h_purity,     Form("h_purity_fixed_%s",     slabel.c_str()));
    TH1D* h_eff_corr    = clone_hist(h_efficiency,  Form("h_efficiency_fixed_%s", slabel.c_str()));
    zero_bin_errors(h_purity_corr);
    zero_bin_errors(h_eff_corr);

    TH1D* h_data_pc = clone_hist(h_data_input, Form("h_data_reco_puritycorr_%s_toyinput", slabel.c_str()));
    h_data_pc->Multiply(h_purity_corr);

    fout->cd();
    h_data_pc->Write(Form("h_data_reco_puritycorr_%s_toyinput",  slabel.c_str()));
    h_purity_corr->Write(Form("h_purity_fixed_%s_toyinput",      slabel.c_str()));
    h_eff_corr->Write(Form("h_efficiency_fixed_%s_toyinput",     slabel.c_str()));

    for (int iter = 1; iter <= kIterations; ++iter) {
      std::vector<double> mean;
      TMatrixD m2(n_ptbinjet_truth_pp, n_ptbinjet_truth_pp);
      m2.Zero();
      long long n_clipped_this_iter = 0;

      for (int itoy = 0; itoy < ntoys; ++itoy) {
        int n_clipped = 0;
        TH2D* htoy = make_toy_response_matrix(h_response, rng, n_clipped);
        n_clipped_this_iter += n_clipped;
        total_clipped_bins  += n_clipped;

        TH1D* htoy_reco  = static_cast<TH1D*>(htoy->ProjectionX(
            Form("h_reco_matched_%s_iter%d_toy%d", slabel.c_str(), iter, itoy)));
        TH1D* htoy_truth = static_cast<TH1D*>(htoy->ProjectionY(
            Form("h_truth_matched_%s_iter%d_toy%d", slabel.c_str(), iter, itoy)));
        htoy_reco->SetDirectory(nullptr);
        htoy_truth->SetDirectory(nullptr);

        RooUnfoldResponse toy_response(htoy_reco, htoy_truth, htoy,
                                       Form("response_%s_iter%d_toy%d", slabel.c_str(), iter, itoy), "");
        UnfoldResult result = run_full_chain(&toy_response, h_data_input,
                                             h_purity_corr, h_eff_corr, iter,
                                             Form("%s_iter%d_toy%d", slabel.c_str(), iter, itoy));

        std::vector<double> values(n_ptbinjet_truth_pp, 0.0);
        for (int ib = 1; ib <= result.final->GetNbinsX(); ++ib)
          values[ib - 1] = result.final->GetBinContent(ib);
        update_sample_covariance(values, itoy + 1, mean, m2);

        delete result.raw;
        delete result.puritycorr;
        delete result.stage;
        delete result.final;
        delete htoy_reco;
        delete htoy_truth;
        delete htoy;
      }

      TMatrixD cov_toy = finalize_sample_covariance(m2, ntoys);

      TH1D* h_mean = new TH1D(Form("h_toy_mean_%s_iter%d", slabel.c_str(), iter),
                               ";p_{T}^{truth} [GeV];Counts",
                               n_ptbinjet_truth_pp, ptbinjet_truth_pp);
      h_mean->SetDirectory(nullptr);
      for (int ib = 0; ib < n_ptbinjet_truth_pp; ++ib) {
        h_mean->SetBinContent(ib + 1, mean[ib]);
        h_mean->SetBinError(ib + 1, std::sqrt(std::max(0.0, cov_toy(ib, ib))));
      }

      TH1D* h_rms  = make_cov_diag_hist(cov_toy, Form("h_toy_rms_%s_iter%d",  slabel.c_str(), iter));
      TH2D* h_cov2 = make_cov_hist2d(cov_toy,    Form("h_toy_cov_%s_iter%d",  slabel.c_str(), iter));

      fout->cd();
      TParameter<Long64_t>(Form("n_clipped_response_bins_%s_iter%d", slabel.c_str(), iter),
                           n_clipped_this_iter).Write();
      h_mean->Write();
      h_rms->Write();
      h_cov2->Write();
      cov_toy.Write(Form("m_toy_cov_%s_iter%d", slabel.c_str(), iter));

      std::cout << "Response toy covariance " << slabel
                << " iter " << iter
                << ": clipped negative bins = " << n_clipped_this_iter << std::endl;

      delete h_mean;
      delete h_rms;
      delete h_cov2;
    }

    delete h_data_input;
    delete h_purity_corr;
    delete h_eff_corr;
    delete h_data_pc;
  }

  TParameter<Long64_t>("n_total_clipped_response_bins", total_clipped_bins).Write();
  std::cout << "Total clipped negative toy bins: " << total_clipped_bins << std::endl;

  fout->Close();
  fdata->Close();
  fnom->Close();
}
