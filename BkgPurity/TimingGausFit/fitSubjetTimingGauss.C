#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TMath.h"
#include "TStyle.h"
#include "TSystem.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"

namespace {

struct SelectionConfig {
  std::string tag;
  std::string hist_base = "h_sub_jet_mbd_time_nodijet_ptbin";
  std::string display_label;
  bool apply_dijet = false;
  bool apply_emfrac = false;
};

struct FitSummary {
  bool ok = false;
  double amplitude = 0.0;
  double mean = 0.0;
  double sigma = 0.0;
  double fit_lo = 0.0;
  double fit_hi = 0.0;
  double purity = 0.0;
};

constexpr double kTimingPtBins[] = {19, 25, 30, 40, 50, 60, 70};
constexpr int kNTimingPtBins = sizeof(kTimingPtBins) / sizeof(double) - 1;
constexpr double kFitRangeLo = -10.0;
constexpr double kFitRangeHi = 10.0;

double total_gaussian_integral(const double amplitude, const double sigma)
{
  return amplitude * sigma * std::sqrt(2.0 * TMath::Pi());
}

double window_gaussian_integral(const double amplitude,
                                const double mean,
                                const double sigma,
                                const double lo,
                                const double hi)
{
  const double arg_hi = (hi - mean) / (std::sqrt(2.0) * sigma);
  const double arg_lo = (lo - mean) / (std::sqrt(2.0) * sigma);
  return amplitude * sigma * std::sqrt(TMath::Pi() / 2.0) * (TMath::Erf(arg_hi) - TMath::Erf(arg_lo));
}

FitSummary fit_histogram_with_gaussian(TH1D *hist)
{
  FitSummary summary;
  if (!hist || hist->Integral() <= 0.0) return summary;

  const int peak_bin = hist->GetMaximumBin();
  const double peak_x = hist->GetBinCenter(peak_bin);
  const double peak_y = hist->GetBinContent(peak_bin);
  const double rms = hist->GetRMS();
  const double sigma_guess = (rms > 1.0 && std::isfinite(rms)) ? std::min(20.0, rms) : 6.0;

  TF1 fit_final("fit_final", "gaus", kFitRangeLo, kFitRangeHi);
  fit_final.SetParameters(std::max(1.0, peak_y), peak_x, std::max(1.0, sigma_guess));
  fit_final.SetParLimits(0, 0.0, std::max(1e8, peak_y * 10.0));
  fit_final.SetParLimits(1, kFitRangeLo, kFitRangeHi);
  fit_final.SetParLimits(2, 0.5, 30.0);
  const int fit_status = hist->Fit(&fit_final, "RQ0S");
  if (fit_status != 0) return summary;

  summary.ok = true;
  summary.amplitude = fit_final.GetParameter(0);
  summary.mean = fit_final.GetParameter(1);
  summary.sigma = std::abs(fit_final.GetParameter(2));
  summary.fit_lo = kFitRangeLo;
  summary.fit_hi = kFitRangeHi;

  const double total = total_gaussian_integral(summary.amplitude, summary.sigma);
  if (total > 0.0) {
    const double in_window = window_gaussian_integral(summary.amplitude,
                                                      summary.mean,
                                                      summary.sigma,
                                                      jet_time_cut_low,
                                                      jet_time_cut_high);
    summary.purity = in_window / total;
  }
  return summary;
}

void style_histogram(TH1D *hist)
{
  hist->SetDirectory(nullptr);
  hist->SetMarkerStyle(kFullCircle);
  hist->SetMarkerSize(0.8);
  hist->SetMarkerColor(kBlack);
  hist->SetLineColor(kBlack);
  hist->SetLineWidth(2);
  hist->GetXaxis()->SetTitle("Jet time - MBD mean time (ns)");
  hist->GetYaxis()->SetTitle("Counts");
  hist->GetXaxis()->CenterTitle();
  hist->GetYaxis()->CenterTitle();
  hist->GetXaxis()->SetRangeUser(-40.0, 40.0);
}

std::string cent_label(const int icent)
{
  if (icent < 0 || icent >= nCentBins) return "0-100%";
  return cent_str[icent];
}

void draw_fit_plot(TH1D *hist,
                   const FitSummary &fit,
                   const SelectionConfig &config,
                   const int ptbin,
                   const int icent,
                   const std::string &plot_dir,
                   const bool isMB)
{
  const std::string cent_tag = (icent < 0) ? "all" : Form("cent%d", icent);
  const std::string canvas_name = Form("c_timing_gausfit_%s_ptbin%d_%s_isMB%d",
                                       config.tag.c_str(), ptbin, cent_tag.c_str(), isMB ? 1 : 0);
  TCanvas canvas(canvas_name.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.14);
  canvas.SetRightMargin(0.05);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);

  style_histogram(hist);
  const double ymax = std::max(hist->GetMaximum() * 1.35, 1.0);
  hist->GetYaxis()->SetRangeUser(0.0, ymax);
  hist->Draw("E");

  TF1 fit_draw("fit_draw", "gaus", fit.fit_lo, fit.fit_hi);
  fit_draw.SetParameters(fit.amplitude, fit.mean, fit.sigma);
  fit_draw.SetLineColor(kRed + 1);
  fit_draw.SetLineWidth(3);
  fit_draw.Draw("same");

  TLegend legend(0.56, 0.72, 0.90, 0.88);
  SetLegendStyle(&legend);
  legend.SetTextSize(0.028);
  legend.AddEntry(hist, "Histogram", "lep");
  legend.AddEntry(&fit_draw, "Gaussian fit", "l");
  legend.Draw();

  TLatex text;
  text.SetNDC();
  text.SetTextFont(42);
  text.SetTextSize(0.030);
  text.DrawLatex(0.16, 0.89, "#bf{#it{sPHENIX}} Internal");
  text.DrawLatex(0.16, 0.83, "O+O #sqrt{s_{NN}} = 200 GeV");
  text.DrawLatex(0.16, 0.77, Form("%s", config.display_label.c_str()));
  text.DrawLatex(0.16, 0.71, Form("%.0f < p_{T}^{jet} < %.0f GeV", kTimingPtBins[ptbin], kTimingPtBins[ptbin + 1]));
  text.DrawLatex(0.16, 0.65, Form("Centrality: %s", cent_label(icent).c_str()));
  text.DrawLatex(0.16, 0.59, Form("#mu = %.2f ns, #sigma = %.2f ns", fit.mean, fit.sigma));
  text.DrawLatex(0.16, 0.53, Form("Gaussian fraction in [%.0f, %.0f] ns = %.4f",
                                  jet_time_cut_low, jet_time_cut_high, fit.purity));

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));
}

}  // namespace

void fitSubjetTimingGauss(bool isMB = false)
{
  gStyle->SetOptStat(0);
  TH1::SetDefaultSumw2();

  const std::vector<SelectionConfig> configs = {
      {"dijet0", "h_sub_jet_mbd_time_nodijet_ptbin", "dijet0", false, false},
      {"dijet1", "h_sub_jet_mbd_time_nodijet_ptbin", "dijet1", true, false},
      {"dijet0_emfraccut", "h_sub_jet_mbd_time_nodijet_ptbin", "dijet0_emfraccut", false, true},
      {"dijet1_emfraccut", "h_sub_jet_mbd_time_nodijet_ptbin", "dijet1_emfraccut", true, true},
      {"dijet0_lowemfraconly", "h_sub_jet_mbd_time_lowemfraconly_ptbin", "dijet0, f_{EM} > 0.15 only", false, false},
  };

  gSystem->mkdir("plots", true);

  for (const SelectionConfig &config : configs) {
    const std::string hist_file = Form("../../HistMaker/histjet_isMC0_isMB%d_dijet%d%s.root",
                                       isMB ? 1 : 0,
                                       config.apply_dijet ? 1 : 0,
                                       config.apply_emfrac ? "_emfraccut" : "");
    TFile *fin = TFile::Open(hist_file.c_str(), "READ");
    if (!fin || fin->IsZombie()) {
      std::cerr << "Cannot open " << hist_file << std::endl;
      if (fin) fin->Close();
      continue;
    }

    const std::string plot_dir = Form("plots/%s", config.tag.c_str());
    gSystem->mkdir(plot_dir.c_str(), true);

    for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
      TH1D *h_all = (TH1D *)fin->Get(Form("%s_%d", config.hist_base.c_str(), ipt));
      if (h_all) {
        TH1D *h_all_clone = (TH1D *)h_all->Clone(Form("h_all_%s_ptbin%d", config.tag.c_str(), ipt));
        const FitSummary fit = fit_histogram_with_gaussian(h_all_clone);
        if (fit.ok) draw_fit_plot(h_all_clone, fit, config, ipt, -1, plot_dir, isMB);
        delete h_all_clone;
      }

      for (int ic = 0; ic < nCentBins; ++ic) {
        TH1D *h_cent = (TH1D *)fin->Get(Form("%s_%d_cent_%d", config.hist_base.c_str(), ipt, ic));
        if (!h_cent) continue;
        TH1D *h_cent_clone = (TH1D *)h_cent->Clone(Form("h_%s_ptbin%d_cent%d", config.tag.c_str(), ipt, ic));
        const FitSummary fit = fit_histogram_with_gaussian(h_cent_clone);
        if (fit.ok) draw_fit_plot(h_cent_clone, fit, config, ipt, ic, plot_dir, isMB);
        delete h_cent_clone;
      }
    }
    fin->Close();
  }
}
