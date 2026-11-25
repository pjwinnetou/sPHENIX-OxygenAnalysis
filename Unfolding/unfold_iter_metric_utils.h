#ifndef UNFOLD_ITER_METRIC_UTILS_H
#define UNFOLD_ITER_METRIC_UTILS_H

#include <cmath>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TRandom3.h"

#include "../Headers/basicplotutils.h"

namespace IterMetricUtils
{
  constexpr int kSelections = nCentBins + 1;

  struct UnfoldResult
  {
    TH1D* final = nullptr;
  };

  inline const char* selection_label(const int isel)
  {
    return (isel == 0) ? "all" : Form("cent%d", isel - 1);
  }

  inline std::string selection_suffix(const int isel)
  {
    return (isel == 0) ? "" : Form("_cent%d", isel - 1);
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

  inline void zero_bin_errors(TH1D* h)
  {
    if (!h) return;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) h->SetBinError(ib, 0.0);
  }

  inline TH1D* load_histmaker_data(TFile* fdata, const int isel, const char* outname)
  {
    TH1D* hsrc = static_cast<TH1D*>(fdata->Get((isel == 0) ? "h_sub_jet_pt_calib_cent_all"
                                                           : Form("h_sub_jet_pt_calib_cent_%d", isel - 1)));
    if (!hsrc) return nullptr;
    return clone_hist(hsrc, outname);
  }

  inline TH1D* load_histmaker_data(TFile* fdata, const int isel, const char* rSuffix, const char* outname)
  {
    const std::string base = (isel == 0) ? std::string("h_sub_jet_pt_calib_cent_all")
                                         : Form("h_sub_jet_pt_calib_cent_%d", isel - 1);
    const std::string full = base + "_" + std::string(rSuffix);
    TH1D* hsrc = static_cast<TH1D*>(fdata->Get(full.c_str()));
    if (!hsrc) return nullptr;
    return clone_hist(hsrc, outname);
  }

  inline UnfoldResult run_full_chain(RooUnfoldResponse* response,
                                     TH1D* h_data_input,
                                     TH1D* h_purity,
                                     TH1D* h_efficiency,
                                     const int iter,
                                     const std::string& tag)
  {
    UnfoldResult out;
    TH1D* h_purity_corr = clone_hist(h_purity, Form("h_purity_for_corr_%s", tag.c_str()));
    TH1D* h_eff_corr = clone_hist(h_efficiency, Form("h_efficiency_for_corr_%s", tag.c_str()));
    zero_bin_errors(h_purity_corr);
    zero_bin_errors(h_eff_corr);

    TH1D* h_input = clone_hist(h_data_input, Form("h_input_%s", tag.c_str()));
    h_input->Multiply(h_purity_corr);

    RooUnfoldBayes unfold(response, h_input, iter);
    unfold.SetVerbose(0);
    TH1D* h_stage = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
    h_stage->SetDirectory(nullptr);

    out.final = clone_hist(h_stage, Form("h_unfold_final_%s", tag.c_str()));
    out.final->Divide(h_eff_corr);

    delete h_purity_corr;
    delete h_eff_corr;
    delete h_input;
    delete h_stage;
    return out;
  }

  inline TH1D* fluctuate_data_poisson(TH1D* h, TRandom3& rng, const char* name)
  {
    TH1D* out = clone_hist(h, name);
    for (int ib = 1; ib <= out->GetNbinsX(); ++ib) {
      const double mean = std::max(0.0, h->GetBinContent(ib));
      const double val = static_cast<double>(rng.PoissonD(mean));
      out->SetBinContent(ib, val);
      out->SetBinError(ib, std::sqrt(val));
    }
    return out;
  }

  inline double gaussian_bin_fluctuation(const double mean, const double sigma, TRandom3& rng)
  {
    if (!(sigma > 0.0)) return std::max(0.0, mean);
    const double val = rng.Gaus(mean, sigma);
    return std::max(0.0, val);
  }

  inline TH1D* fluctuate_hist_gaussian(TH1D* h, TRandom3& rng, const char* name,
                                       const bool clamp_unit_interval = false)
  {
    TH1D* out = clone_hist(h, name);
    for (int ib = 1; ib <= out->GetNbinsX(); ++ib) {
      double val = gaussian_bin_fluctuation(h->GetBinContent(ib), h->GetBinError(ib), rng);
      if (clamp_unit_interval) val = std::min(1.0, std::max(0.0, val));
      out->SetBinContent(ib, val);
      out->SetBinError(ib, 0.0);
    }
    return out;
  }

  inline TH2D* fluctuate_hist2_gaussian(TH2D* h, TRandom3& rng, const char* name)
  {
    TH2D* out = clone_hist2(h, name);
    for (int ix = 1; ix <= out->GetNbinsX(); ++ix) {
      for (int iy = 1; iy <= out->GetNbinsY(); ++iy) {
        const double val = gaussian_bin_fluctuation(h->GetBinContent(ix, iy), h->GetBinError(ix, iy), rng);
        out->SetBinContent(ix, iy, val);
        out->SetBinError(ix, iy, 0.0);
      }
    }
    return out;
  }

  inline RooUnfoldResponse* build_response_from_hists(TH1D* h_reco_total,
                                                      TH1D* h_truth_total,
                                                      TH2D* h_response,
                                                      const char* name)
  {
    RooUnfoldResponse* response = new RooUnfoldResponse(h_reco_total, h_truth_total, h_response, name, "");
    return response;
  }
}

#endif
