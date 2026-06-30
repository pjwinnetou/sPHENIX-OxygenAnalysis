#ifndef UNFOLD_ITER_CHECK_UTILS_PP_H
#define UNFOLD_ITER_CHECK_UTILS_PP_H

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TDecompSVD.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TMath.h"
#include "TMatrixD.h"
#include "TMatrixDSym.h"
#include "TRandom3.h"

#include "../Headers/basicplotutils.h"

namespace IterCheckUtils
{
  // pp: only "all" selection
  constexpr int kSelections    = 1;
  constexpr int kIterations    = 15;
  constexpr int kNToysDefault  = 1000;

  struct UnfoldResult
  {
    TH1D*    raw        = nullptr;
    TH1D*    puritycorr = nullptr;
    TH1D*    stage      = nullptr;
    TH1D*    final      = nullptr;
    TMatrixD cov_stage;
    TMatrixD cov_final;
  };

  inline const char* selection_label(const int isel)
  {
    // Only isel == 0 ("all") for pp
    return "all";
  }

  inline std::string selection_suffix(const int isel)
  {
    return "";
  }

  inline void zero_bin_errors(TH1D* h)
  {
    if (!h) return;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) h->SetBinError(ib, 0.0);
  }

  inline TH1D* clone_hist(TH1D* h, const char* name)
  {
    TH1D* out = static_cast<TH1D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    return out;
  }

  inline TH2D* clone_hist2(TH2D* h, const char* name)
  {
    TH2D* out = static_cast<TH2D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    return out;
  }

  // Load pp data histogram from inputdatarecohist_jet_pp.root
  // isel is ignored (always 0 = "all") for pp
  inline TH1D* load_histmaker_data(TFile* fdata, const int /*isel*/, const char* outname)
  {
    TH1D* hsrc = static_cast<TH1D*>(fdata->Get("h_sub_jet_pt_calib_all"));
    if (!hsrc) return nullptr;
    return clone_hist(hsrc, outname);
  }

  inline TMatrixD scale_covariance_by_efficiency(const TMatrixD& cov, TH1D* h_eff)
  {
    TMatrixD out(cov);
    for (int i = 0; i < out.GetNrows(); ++i) {
      const double eff_i  = h_eff->GetBinContent(i + 1);
      const double scale_i = (eff_i > 0.0) ? 1.0 / eff_i : 0.0;
      for (int j = 0; j < out.GetNcols(); ++j) {
        const double eff_j  = h_eff->GetBinContent(j + 1);
        const double scale_j = (eff_j > 0.0) ? 1.0 / eff_j : 0.0;
        out(i, j) = cov(i, j) * scale_i * scale_j;
      }
    }
    return out;
  }

  inline TH1D* make_cov_diag_hist(const TMatrixD& cov, const char* name)
  {
    TH1D* h = new TH1D(name, ";p_{T}^{truth} [GeV];#sigma",
                        n_ptbinjet_truth_pp, ptbinjet_truth_pp);
    h->SetDirectory(nullptr);
    for (int ib = 0; ib < cov.GetNrows(); ++ib)
      h->SetBinContent(ib + 1, std::sqrt(std::max(0.0, cov(ib, ib))));
    return h;
  }

  inline TH2D* make_cov_hist2d(const TMatrixD& cov, const char* name)
  {
    TH2D* h = new TH2D(name, ";Truth bin;Truth bin;Covariance",
                        cov.GetNrows(), 0.5, cov.GetNrows() + 0.5,
                        cov.GetNcols(), 0.5, cov.GetNcols() + 0.5);
    h->SetDirectory(nullptr);
    for (int i = 0; i < cov.GetNrows(); ++i)
      for (int j = 0; j < cov.GetNcols(); ++j)
        h->SetBinContent(i + 1, j + 1, cov(i, j));
    return h;
  }

  inline double quadrature_difference_metric(TH1D* h1, TH1D* h2)
  {
    double sum2 = 0.0;
    for (int ib = 1; ib <= h1->GetNbinsX(); ++ib) {
      const double diff = h2->GetBinContent(ib) - h1->GetBinContent(ib);
      sum2 += diff * diff;
    }
    return std::sqrt(sum2);
  }

  inline double quadrature_difference_metric_nbins(TH1D* h1, TH1D* h2, const int nbins_use)
  {
    const int nbins = std::min({h1->GetNbinsX(), h2->GetNbinsX(), nbins_use});
    double sum2 = 0.0;
    for (int ib = 1; ib <= nbins; ++ib) {
      const double diff = h2->GetBinContent(ib) - h1->GetBinContent(ib);
      sum2 += diff * diff;
    }
    return std::sqrt(sum2);
  }

  inline double covariance_diagonal_scalar(const TMatrixD& cov)
  {
    double sum = 0.0;
    for (int i = 0; i < cov.GetNrows(); ++i) sum += cov(i, i);
    return std::sqrt(std::max(0.0, sum));
  }

  inline double covariance_sum_scalar(const TMatrixD& cov)
  {
    double sum = 0.0;
    for (int i = 0; i < cov.GetNrows(); ++i)
      for (int j = 0; j < cov.GetNcols(); ++j)
        sum += cov(i, j);
    return std::sqrt(std::max(0.0, sum));
  }

  inline bool invert_matrix_svd(const TMatrixD& in, TMatrixD& out)
  {
    TDecompSVD svd(in);
    Bool_t ok = kFALSE;
    out = svd.Invert(ok);
    return ok;
  }

  inline TMatrixD covariance_submatrix(const TMatrixD& cov, const int nbins_use)
  {
    const int nbins = std::min({cov.GetNrows(), cov.GetNcols(), nbins_use});
    TMatrixD out(nbins, nbins);
    for (int i = 0; i < nbins; ++i)
      for (int j = 0; j < nbins; ++j)
        out(i, j) = cov(i, j);
    return out;
  }

  inline std::vector<double> difference_vector(TH1D* h1, TH1D* h2, const int nbins_use)
  {
    const int nbins = std::min({h1->GetNbinsX(), h2->GetNbinsX(), nbins_use});
    std::vector<double> diff(nbins, 0.0);
    for (int i = 0; i < nbins; ++i)
      diff[i] = h2->GetBinContent(i + 1) - h1->GetBinContent(i + 1);
    return diff;
  }

  inline double covariance_chi2_metric(TH1D* h1, TH1D* h2, const TMatrixD& cov, const int nbins_use = -1)
  {
    const int nbins = (nbins_use > 0) ? nbins_use
                                      : std::min({h1->GetNbinsX(), h2->GetNbinsX(),
                                                  cov.GetNrows(), cov.GetNcols()});
    TMatrixD cov_use = covariance_submatrix(cov, nbins);
    TMatrixD inv(cov_use);
    if (!invert_matrix_svd(cov_use, inv)) return -1.0;
    double chi2 = 0.0;
    const std::vector<double> diff = difference_vector(h1, h2, nbins);
    for (int i = 0; i < nbins; ++i) {
      double row_sum = 0.0;
      for (int j = 0; j < nbins; ++j) row_sum += inv(i, j) * diff[j];
      chi2 += diff[i] * row_sum;
    }
    return chi2;
  }

  inline double covariance_chi2_ndf_metric(TH1D* h1, TH1D* h2, const TMatrixD& cov, const int nbins_use = -1)
  {
    const int nbins = (nbins_use > 0) ? nbins_use
                                      : std::min({h1->GetNbinsX(), h2->GetNbinsX(),
                                                  cov.GetNrows(), cov.GetNcols()});
    if (nbins <= 0) return -1.0;
    const double chi2 = covariance_chi2_metric(h1, h2, cov, nbins);
    return (chi2 >= 0.0) ? chi2 / static_cast<double>(nbins) : -1.0;
  }

  inline double covariance_pvalue_metric(TH1D* h1, TH1D* h2, const TMatrixD& cov, const int nbins_use = -1)
  {
    const int nbins = (nbins_use > 0) ? nbins_use
                                      : std::min({h1->GetNbinsX(), h2->GetNbinsX(),
                                                  cov.GetNrows(), cov.GetNcols()});
    if (nbins <= 0) return -1.0;
    const double chi2 = covariance_chi2_metric(h1, h2, cov, nbins);
    return (chi2 >= 0.0) ? TMath::Prob(chi2, nbins) : -1.0;
  }

  inline UnfoldResult run_full_chain(RooUnfoldResponse* response,
                                     TH1D* h_data_input,
                                     TH1D* h_purity,
                                     TH1D* h_efficiency,
                                     const int iter,
                                     const std::string& tag)
  {
    UnfoldResult out;
    out.raw = clone_hist(h_data_input, Form("h_data_reco_raw_%s", tag.c_str()));

    TH1D* h_purity_corr = clone_hist(h_purity,    Form("h_purity_for_corr_%s",    tag.c_str()));
    TH1D* h_eff_corr    = clone_hist(h_efficiency, Form("h_efficiency_for_corr_%s", tag.c_str()));
    zero_bin_errors(h_purity_corr);
    zero_bin_errors(h_eff_corr);

    out.puritycorr = clone_hist(h_data_input, Form("h_data_reco_puritycorr_%s", tag.c_str()));
    out.puritycorr->Multiply(h_purity_corr);

    RooUnfoldBayes unfold(response, out.puritycorr, iter);
    unfold.SetVerbose(0);
    out.stage = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
    out.stage->SetName(Form("h_data_unfold_stage_%s", tag.c_str()));
    out.stage->SetDirectory(nullptr);
    {
      const TMatrixD cov_stage(unfold.Eunfold(RooUnfolding::kCovariance));
      out.cov_stage.ResizeTo(cov_stage);
      out.cov_stage = cov_stage;
    }

    out.final = clone_hist(out.stage, Form("h_data_unfold_final_%s", tag.c_str()));
    out.final->Divide(h_eff_corr);
    {
      const TMatrixD cov_final(scale_covariance_by_efficiency(out.cov_stage, h_eff_corr));
      out.cov_final.ResizeTo(cov_final);
      out.cov_final = cov_final;
    }

    delete h_purity_corr;
    delete h_eff_corr;
    return out;
  }

  inline TMatrixD data_covariance_from_toys(RooUnfoldResponse* response,
                                            TH1D* h_data_input,
                                            TH1D* h_purity,
                                            TH1D* h_efficiency,
                                            const int iter,
                                            const int ntoys)
  {
    TH1D* h_purity_corr = clone_hist(h_purity,    Form("h_purity_for_cov_iter%d",    iter));
    TH1D* h_eff_corr    = clone_hist(h_efficiency, Form("h_efficiency_for_cov_iter%d", iter));
    TH1D* h_measured    = clone_hist(h_data_input, Form("h_measured_for_cov_iter%d",   iter));
    zero_bin_errors(h_purity_corr);
    zero_bin_errors(h_eff_corr);
    h_measured->Multiply(h_purity_corr);

    RooUnfoldBayes unfold(response, h_measured, iter);
    unfold.SetVerbose(0);
    unfold.SetNToys(ntoys);
    TMatrixD cov_stage = unfold.Eunfold(RooUnfolding::kCovToys);
    TMatrixD cov_final = scale_covariance_by_efficiency(cov_stage, h_eff_corr);

    delete h_purity_corr;
    delete h_eff_corr;
    delete h_measured;
    return cov_final;
  }

  inline TH2D* make_toy_response_matrix(TH2D* h_nominal, TRandom3& rng, int& n_clipped)
  {
    TH2D* htoy = clone_hist2(h_nominal, Form("%s_toy", h_nominal->GetName()));
    for (int ix = 1; ix <= htoy->GetNbinsX(); ++ix) {
      for (int iy = 1; iy <= htoy->GetNbinsY(); ++iy) {
        const double mean  = h_nominal->GetBinContent(ix, iy);
        const double sigma = h_nominal->GetBinError(ix, iy);
        double value = (sigma > 0.0) ? rng.Gaus(mean, sigma) : mean;
        if (value < 0.0) { value = 0.0; ++n_clipped; }
        htoy->SetBinContent(ix, iy, value);
        htoy->SetBinError(ix, iy, sigma);
      }
    }
    return htoy;
  }

  inline void update_sample_covariance(const std::vector<double>& values,
                                       long long n,
                                       std::vector<double>& mean,
                                       TMatrixD& m2)
  {
    if (mean.empty()) mean.assign(values.begin(), values.end());
    if (n == 1) return;
    std::vector<double> delta(values.size(), 0.0);
    std::vector<double> delta2(values.size(), 0.0);
    for (size_t i = 0; i < values.size(); ++i) {
      delta[i]  = values[i] - mean[i];
      mean[i]  += delta[i] / static_cast<double>(n);
      delta2[i] = values[i] - mean[i];
    }
    for (size_t i = 0; i < values.size(); ++i)
      for (size_t j = 0; j < values.size(); ++j)
        m2(i, j) += delta[i] * delta2[j];
  }

  inline TMatrixD finalize_sample_covariance(const TMatrixD& m2, const long long n)
  {
    TMatrixD cov(m2);
    if (n > 1) cov *= 1.0 / static_cast<double>(n - 1);
    return cov;
  }

} // namespace IterCheckUtils

#endif // UNFOLD_ITER_CHECK_UTILS_PP_H
