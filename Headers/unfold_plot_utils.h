#ifndef unfold_plot_utils_h
#define unfold_plot_utils_h

// Shared drawing utilities used by draw_unfold_baseline.cc,
// derive_prior_weights_jer.cc, and any other unfolding plot code.
// Requires Style_jaebeom.h (for drawText/SetLegendStyle) to be
// included before this header.

#include <algorithm>
#include <cmath>
#include <iostream>

#include "TH1D.h"
#include "TH2D.h"
#include "TPad.h"

namespace UnfoldPlotUtils
{
  inline void style_top_hist(TH1D* h, const char* xtitle, const char* ytitle)
  {
    h->SetTitle("");
    h->GetXaxis()->SetTitle(xtitle);
    h->GetYaxis()->SetTitle(ytitle);
    h->GetXaxis()->SetLabelSize(0.0);
    h->GetXaxis()->SetTitleSize(0.0);
    h->GetYaxis()->CenterTitle();
    h->GetYaxis()->SetLabelSize(0.05);
    h->GetYaxis()->SetTitleSize(0.05);
    h->GetYaxis()->SetTitleOffset(1.2);
  }

  inline TH1D* make_ratio_frame(TH1D* href, const char* name,
                                 const char* xtitle, const char* ytitle,
                                 double ymin, double ymax)
  {
    TH1D* h = static_cast<TH1D*>(href->Clone(name));
    h->Reset();
    h->GetXaxis()->SetTitle(xtitle);
    h->GetYaxis()->SetTitle(ytitle);
    h->GetYaxis()->SetRangeUser(ymin, ymax);
    h->GetYaxis()->SetNdivisions(505);
    h->GetXaxis()->CenterTitle();
    h->GetYaxis()->CenterTitle();
    h->GetXaxis()->SetLabelSize(0.10);
    h->GetYaxis()->SetLabelSize(0.09);
    h->GetXaxis()->SetTitleSize(0.10);
    h->GetYaxis()->SetTitleSize(0.10);
    h->GetXaxis()->SetTitleOffset(1.1);
    h->GetYaxis()->SetTitleOffset(0.55);
    return h;
  }

  inline void find_hist_range(TH1D* h, double& ymin, double& ymax)
  {
    ymin = 0.0; ymax = 0.0;
    if (!h) return;
    bool found = false;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double v = h->GetBinContent(ib);
      if (!std::isfinite(v)) continue;
      if (!found) { ymin = v; ymax = v; found = true; continue; }
      ymin = std::min(ymin, v);
      ymax = std::max(ymax, v);
    }
    if (!found) { ymin = 0.0; ymax = 1.0; }
  }

  inline void draw_label_block()
  {
    drawText("#bf{#it{sPHENIX}} Internal",       0.60, 0.86, 1, 24);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", 0.60, 0.80, 1, 22);
    drawText("|#eta| < 0.7",                      0.60, 0.70, 1, 17);
    drawText("|v_{z}| < 60 cm",                   0.60, 0.58, 1, 17);
  }
}

#endif // unfold_plot_utils_h
