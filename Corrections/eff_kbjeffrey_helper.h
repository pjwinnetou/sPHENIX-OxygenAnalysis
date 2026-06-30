#pragma once

#include <algorithm>
#include <memory>
#include <string>

#include <TEfficiency.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>

namespace mbdeff {

struct EffPair {
  TH1D* h = nullptr;               // symmetric err = max(upper, lower) of asym interval
  TGraphAsymmErrors* g = nullptr;  // true asymmetric errors (X errors = 0)
};

// Bayesian Jeffrey (Beta(0.5,0.5)) prior, CL=0.683 (~1σ).
// Handles weighted histograms via TEfficiency::SetUseWeightedEvents().
// Numerator is clipped to [0, denominator] so TEfficiency invariants hold even
// when weighted Fill() lets the count drift slightly above the denominator.
inline EffPair compute_eff_pair(const TH1D* hnum_in, const TH1D* hden_in,
                                const std::string& name)
{
  EffPair out;
  if (!hnum_in || !hden_in) return out;
  const int nb = hnum_in->GetNbinsX();

  std::unique_ptr<TH1D> hnum(static_cast<TH1D*>(
      hnum_in->Clone((name + "_num_safe").c_str())));
  hnum->SetDirectory(nullptr);
  if (hnum->GetSumw2N() == 0) hnum->Sumw2();
  for (int ib = 1; ib <= nb; ++ib) {
    double n = hnum->GetBinContent(ib);
    const double d = hden_in->GetBinContent(ib);
    if (d <= 0.0) { hnum->SetBinContent(ib, 0.0); continue; }
    if (n < 0.0) n = 0.0;
    if (n > d)   n = d;
    hnum->SetBinContent(ib, n);
  }

  TEfficiency teff(*hnum, *hden_in);
  teff.SetStatisticOption(TEfficiency::kBJeffrey);
  teff.SetConfidenceLevel(0.683);
  teff.SetUseWeightedEvents();

  out.h = static_cast<TH1D*>(hnum_in->Clone(name.c_str()));
  out.h->SetDirectory(nullptr);
  out.h->Reset();

  out.g = new TGraphAsymmErrors();
  out.g->SetName(("g_" + name).c_str());

  int ipt = 0;
  for (int ib = 1; ib <= nb; ++ib) {
    const double d = hden_in->GetBinContent(ib);
    if (d <= 0.0) {
      out.h->SetBinContent(ib, 0.0);
      out.h->SetBinError(ib, 0.0);
      continue;
    }
    // Keep frequentist k/n as the central value; only the credible interval
    // (kBJeffrey) is used for the error bars, re-anchored at p_kn.
    const double k    = hnum->GetBinContent(ib);
    const double p_kn = k / d;

    const double p_post = teff.GetEfficiency(ib);
    const double upper  = p_post + teff.GetEfficiencyErrorUp(ib);
    const double lower  = p_post - teff.GetEfficiencyErrorLow(ib);
    const double eyh    = std::max(0.0, upper - p_kn);
    const double eyl    = std::max(0.0, p_kn - lower);

    out.h->SetBinContent(ib, p_kn);
    out.h->SetBinError(ib, std::max(eyh, eyl));

    const double xc = hnum_in->GetBinCenter(ib);
    out.g->SetPoint(ipt, xc, p_kn);
    out.g->SetPointError(ipt, 0.0, 0.0, eyl, eyh);
    ++ipt;
  }
  return out;
}

}  // namespace mbdeff
