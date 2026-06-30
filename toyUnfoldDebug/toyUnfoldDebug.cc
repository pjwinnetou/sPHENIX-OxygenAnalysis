#include <algorithm>
#include <cctype>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TPad.h"
#include "TParameter.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TSystem.h"

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"

namespace
{
  constexpr int kNBins = 9;
  const double kEdges[kNBins + 1] = {15, 19, 24, 30, 36, 43, 51, 60, 70, 82};

  struct ScenarioConfig {
    std::string tag;
    std::string label;
    int n_data;
    double data_slope;
    int extra_tail_bin;
    int extra_tail_counts;
    int min_tail_bin;
    int min_tail_counts;
  };

  double truth_shape(const double pt, const double slope)
  {
    return std::pow(pt / 20.0, -slope);
  }

  double sample_power_law(TRandom3& rng, const double xmin, const double xmax, const double slope)
  {
    const double a = 1.0 - slope;
    const double lo = std::pow(xmin, a);
    const double hi = std::pow(xmax, a);
    return std::pow(lo + rng.Uniform() * (hi - lo), 1.0 / a);
  }

  double smear_pt(TRandom3& rng, const double pt, const double frac_smear)
  {
    return rng.Gaus(pt, frac_smear * pt);
  }

  TH1D* make_hist(const char* name, const char* ytitle)
  {
    TH1D* h = new TH1D(name, Form(";p_{T};%s", ytitle), kNBins, kEdges);
    h->Sumw2();
    h->SetDirectory(nullptr);
    return h;
  }

  std::string scenario_prefix(const ScenarioConfig& cfg)
  {
    return Form("scenario_%s", cfg.tag.c_str());
  }

  void normalize_unit_area(TH1D* h)
  {
    const double integral = h->Integral();
    if (integral > 0.0) h->Scale(1.0 / integral);
  }

  TH1D* normalized_clone(TH1D* h, const char* name)
  {
    TH1D* out = static_cast<TH1D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    normalize_unit_area(out);
    return out;
  }

  TH1D* clone_hist(TH1D* h, const char* name)
  {
    TH1D* out = static_cast<TH1D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    return out;
  }

  void style_hist(TH1D* h, const int color, const int marker)
  {
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetLineWidth(2);
  }

  std::string sanitize_name(const char* text)
  {
    std::string out = text ? text : "obj";
    for (char& ch : out) {
      if (!(std::isalnum(static_cast<unsigned char>(ch)) || ch == '_')) ch = '_';
    }
    return out;
  }

  double positive_minimum(TH1D* h)
  {
    double min_positive = 0.0;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double value = h->GetBinContent(ib);
      if (value <= 0.0) continue;
      if (min_positive <= 0.0 || value < min_positive) min_positive = value;
    }
    return min_positive;
  }

  double positive_minimum(TH2D* h)
  {
    double min_positive = 0.0;
    for (int ix = 1; ix <= h->GetNbinsX(); ++ix) {
      for (int iy = 1; iy <= h->GetNbinsY(); ++iy) {
        const double value = h->GetBinContent(ix, iy);
        if (value <= 0.0) continue;
        if (min_positive <= 0.0 || value < min_positive) min_positive = value;
      }
    }
    return min_positive;
  }

  double fractional_from_absolute(const double abs_unc, const double nominal)
  {
    return (std::isfinite(nominal) && std::abs(nominal) > 0.0) ? abs_unc / std::abs(nominal) : -1.0;
  }

  void accumulate_rms_vectors(std::vector<double>& sum,
                              std::vector<double>& sumsq,
                              const TH1D* h)
  {
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double v = h->GetBinContent(ib);
      sum[ib - 1] += v;
      sumsq[ib - 1] += v * v;
    }
  }

  std::vector<double> rms_from_sums(const std::vector<double>& sum,
                                    const std::vector<double>& sumsq,
                                    const int ntoys)
  {
    std::vector<double> rms(sum.size(), 0.0);
    if (ntoys <= 0) return rms;
    for (size_t i = 0; i < sum.size(); ++i) {
      const double mean = sum[i] / static_cast<double>(ntoys);
      const double mean2 = sumsq[i] / static_cast<double>(ntoys);
      rms[i] = std::sqrt(std::max(0.0, mean2 - mean * mean));
    }
    return rms;
  }

  double quadrature_sum_over_bins(const std::vector<double>& values,
                                  const int first_bin,
                                  const int last_bin)
  {
    double sum2 = 0.0;
    for (int ib = first_bin; ib <= last_bin; ++ib) {
      const double v = values[ib - 1];
      if (!std::isfinite(v) || v < 0.0) continue;
      sum2 += v * v;
    }
    return std::sqrt(sum2);
  }

  int first_minimum_bin(TH1D* h)
  {
    double minv = std::numeric_limits<double>::infinity();
    int minbin = 1;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double v = h->GetBinContent(ib);
      if (!std::isfinite(v) || v < 0.0) continue;
      if (v < minv) {
        minv = v;
        minbin = ib;
      }
    }
    return minbin;
  }

  TH1D* fluctuate_hist_poisson(TH1D* h, TRandom3& rng, const char* name)
  {
    TH1D* out = clone_hist(h, name);
    for (int ib = 1; ib <= out->GetNbinsX(); ++ib) {
      const double v = std::max(0.0, h->GetBinContent(ib));
      const double toy = rng.PoissonD(v);
      out->SetBinContent(ib, toy);
      out->SetBinError(ib, std::sqrt(toy));
    }
    return out;
  }

  TH2D* fluctuate_hist2_poisson(TH2D* h, TRandom3& rng, const char* name)
  {
    TH2D* out = static_cast<TH2D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    for (int ix = 1; ix <= out->GetNbinsX(); ++ix) {
      for (int iy = 1; iy <= out->GetNbinsY(); ++iy) {
        const double v = std::max(0.0, h->GetBinContent(ix, iy));
        const double toy = rng.PoissonD(v);
        out->SetBinContent(ix, iy, toy);
        out->SetBinError(ix, iy, std::sqrt(toy));
      }
    }
    return out;
  }

  TH1D* make_ratio_frame(TH1D* href, const char* name, const char* ytitle,
                         const double ymin, const double ymax)
  {
    TH1D* h = static_cast<TH1D*>(href->Clone(name));
    h->SetDirectory(nullptr);
    h->Reset();
    h->SetTitle("");
    h->GetXaxis()->SetTitle("p_{T}");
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

  void draw_single_hist(TH1D* h, const char* outname, const char* title,
                        const char* ytitle, const int color, const int marker,
                        const bool normalize = false)
  {
    if (!h) return;

    TH1D* hd = normalize ? normalized_clone(h, Form("%s_unit_area_draw", h->GetName()))
                         : static_cast<TH1D*>(h->Clone(Form("%s_counts_draw", h->GetName())));
    hd->SetDirectory(nullptr);
    hd->SetTitle("");
    hd->GetXaxis()->SetTitle("p_{T}");
    hd->GetYaxis()->SetTitle(ytitle);
    hd->GetXaxis()->CenterTitle();
    hd->GetYaxis()->CenterTitle();
    style_hist(hd, color, marker);

    TCanvas* c = new TCanvas(Form("c_%s", hd->GetName()), "", 850, 650);
    c->SetLogy();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetBottomMargin(0.12);

    const double ymin = positive_minimum(hd);
    const double ymax = hd->GetMaximum();
    hd->GetYaxis()->SetRangeUser(std::max(1e-8, ymin * 0.5), std::max(1.0, ymax) * 30.0);
    hd->Draw("E");

    TLegend* leg = new TLegend(0.48, 0.76, 0.86, 0.86);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.034);
    leg->AddEntry(hd, title, "lep");
    leg->Draw();

    c->SaveAs(outname);
    delete c;
    delete hd;
  }

  void draw_response_matrix(TH2D* h, const char* outname)
  {
    if (!h) return;

    TCanvas* c = new TCanvas("c_toy_response_matrix", "", 920, 780);
    c->SetTopMargin(0.08);
    c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.14);
    c->SetRightMargin(0.22);
    c->SetTicks(1, 1);
    c->SetLogz();

    h->SetTitle("");
    h->GetXaxis()->SetTitle("p_{T}^{reco}");
    h->GetYaxis()->SetTitle("p_{T}^{truth}");
    h->GetZaxis()->SetTitle("Response counts");
    h->GetXaxis()->CenterTitle();
    h->GetYaxis()->CenterTitle();
    h->GetXaxis()->SetTitleSize(0.045);
    h->GetYaxis()->SetTitleSize(0.045);
    h->GetZaxis()->SetTitleSize(0.043);
    h->GetXaxis()->SetLabelSize(0.040);
    h->GetYaxis()->SetLabelSize(0.040);
    h->GetZaxis()->SetLabelSize(0.036);
    h->GetYaxis()->SetTitleOffset(1.35);
    h->GetZaxis()->SetTitleOffset(1.30);

    const double zmin = positive_minimum(h);
    const double zmax = h->GetMaximum();
    if (zmin > 0.0 && zmax > zmin) {
      h->SetMinimum(std::max(1e-12, zmin * 0.8));
      h->SetMaximum(zmax * 1.05);
    }
    h->Draw("COLZ");

    c->SaveAs(outname);
    delete c;
  }

  void draw_response_truth_vs_reco(TH1D* htruth, TH1D* hreco, const char* outname)
  {
    if (!htruth || !hreco) return;

    TH1D* ht = normalized_clone(htruth, "toy_response_truth_norm");
    TH1D* hr = normalized_clone(hreco, "toy_response_reco_norm");
    style_hist(ht, kBlack, 20);
    style_hist(hr, kBlue + 1, 24);

    TCanvas* c = new TCanvas("c_toy_response_truth_vs_reco", "", 800, 800);
    TPad* pad1 = new TPad("pad1_response_truth_vs_reco", "", 0.0, 0.32, 1.0, 1.0);
    TPad* pad2 = new TPad("pad2_response_truth_vs_reco", "", 0.0, 0.0, 1.0, 0.32);
    pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0); pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04); pad1->SetTicks(1, 1); pad1->SetLogy();
    pad2->SetTopMargin(0.0); pad2->SetBottomMargin(0.32); pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04); pad2->SetTicks(1, 1); pad2->SetGridy();
    c->cd(); pad1->Draw(); pad2->Draw();

    pad1->cd();
    ht->SetTitle("");
    ht->GetXaxis()->SetLabelSize(0.0);
    ht->GetXaxis()->SetTitleSize(0.0);
    ht->GetYaxis()->SetTitle("Unit-area counts");
    ht->GetYaxis()->CenterTitle();
    const double ymin = std::min(positive_minimum(ht), positive_minimum(hr));
    const double ymax = std::max(ht->GetMaximum(), hr->GetMaximum());
    ht->GetYaxis()->SetRangeUser(std::max(1e-8, ymin * 0.5), ymax * 40.0);
    ht->Draw("E");
    hr->Draw("E SAME");

    TLegend* leg = new TLegend(0.18, 0.16, 0.50, 0.31);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.034);
    leg->AddEntry(ht, "initial truth / prior", "lep");
    leg->AddEntry(hr, "smeared reco", "lep");
    leg->Draw();

    pad2->cd();
    TH1D* frame = make_ratio_frame(ht, "toy_response_truth_vs_reco_ratio_frame", "Reco / Truth", 0.0, 2.0);
    frame->Draw();
    TH1D* ratio = static_cast<TH1D*>(hr->Clone("toy_response_reco_over_truth"));
    ratio->SetDirectory(nullptr);
    ratio->Divide(ht);
    style_hist(ratio, kBlue + 1, 24);
    ratio->Draw("E SAME");
    TLine* line = new TLine(kEdges[0], 1.0, kEdges[kNBins], 1.0);
    line->SetLineStyle(2);
    line->Draw("SAME");

    c->SaveAs(outname);
    delete c;
    delete ht;
    delete hr;
    delete frame;
    delete ratio;
    delete line;
  }

  void draw_iterations(const std::vector<TH1D*>& hists,
                       TH1D* htruth,
                       const char* outname,
                       const bool normalize,
                       const char* truth_label = "truth")
  {
    static const int colors[] = {kBlack, kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1,
                                 kOrange + 7, kCyan + 2, kViolet + 1, kGray + 2, kPink + 7};
    const std::string safe_name = sanitize_name(outname);
    TCanvas* c = new TCanvas(Form("c_%s", safe_name.c_str()), "", 800, 800);
    TPad* pad1 = new TPad(Form("pad1_%s", safe_name.c_str()), "", 0.0, 0.32, 1.0, 1.0);
    TPad* pad2 = new TPad(Form("pad2_%s", safe_name.c_str()), "", 0.0, 0.0, 1.0, 0.32);
    pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0); pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04); pad1->SetTicks(1, 1); pad1->SetLogy();
    pad2->SetTopMargin(0.0); pad2->SetBottomMargin(0.32); pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04); pad2->SetTicks(1, 1); pad2->SetGridy();
    c->cd(); pad1->Draw(); pad2->Draw();

    std::vector<TH1D*> draw_hists;
    TH1D* truth_draw = normalize ? normalized_clone(htruth, "truth_unit_area") : static_cast<TH1D*>(htruth->Clone("truth_counts"));
    truth_draw->SetDirectory(nullptr);
    truth_draw->SetTitle("");
    truth_draw->GetXaxis()->SetTitle("p_{T}");
    truth_draw->GetYaxis()->SetTitle(normalize ? "Unit-area counts" : "Counts");
    truth_draw->GetXaxis()->CenterTitle();
    truth_draw->GetYaxis()->CenterTitle();
    truth_draw->GetXaxis()->SetLabelSize(0.0);
    truth_draw->GetXaxis()->SetTitleSize(0.0);
    style_hist(truth_draw, kGray + 2, 24);

    double ymin = positive_minimum(truth_draw);
    double ymax = truth_draw->GetMaximum();

    TLegend* leg = new TLegend(0.55, 0.58, 0.86, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.030);
    leg->AddEntry(truth_draw, truth_label, "lep");

    for (size_t i = 0; i < hists.size(); ++i) {
      TH1D* h = normalize ? normalized_clone(hists[i], Form("iter%zu_unit_area", i + 1))
                          : static_cast<TH1D*>(hists[i]->Clone(Form("iter%zu_counts", i + 1)));
      h->SetDirectory(nullptr);
      style_hist(h, colors[(i + 1) % 10], 20 + (i % 5));
      const double hmin = positive_minimum(h);
      if (hmin > 0.0) ymin = std::min(ymin, hmin);
      ymax = std::max(ymax, h->GetMaximum());
      leg->AddEntry(h, Form("iter %zu", i + 1), "lep");
      draw_hists.push_back(h);
    }

    pad1->cd();
    truth_draw->GetYaxis()->SetRangeUser(std::max(1e-8, ymin * 0.5), ymax * 50.0);
    truth_draw->Draw("E");
    for (TH1D* h : draw_hists) h->Draw("E SAME");
    leg->Draw();

    pad2->cd();
    TH1D* frame = make_ratio_frame(truth_draw, Form("ratio_frame_%s", safe_name.c_str()),
                                   "Unfold / Truth", 0.4, 1.6);
    frame->Draw();
    TLine* line = new TLine(kEdges[0], 1.0, kEdges[kNBins], 1.0);
    line->SetLineStyle(2);
    line->Draw("SAME");
    std::vector<TH1D*> ratios;
    for (size_t i = 0; i < draw_hists.size(); ++i) {
      TH1D* ratio = static_cast<TH1D*>(draw_hists[i]->Clone(Form("ratio_iter%zu_%s", i + 1, safe_name.c_str())));
      ratio->SetDirectory(nullptr);
      ratio->Divide(truth_draw);
      ratio->Draw("E SAME");
      ratios.push_back(ratio);
    }

    c->SaveAs(outname);
    delete c;
    delete truth_draw;
    for (TH1D* h : draw_hists) delete h;
    for (TH1D* h : ratios) delete h;
    delete frame;
    delete line;
  }

  void draw_tail_evolution(const std::vector<TH1D*>& hists, const char* outname)
  {
    TGraph* g55 = new TGraph();
    TGraph* g65 = new TGraph();
    for (size_t i = 0; i < hists.size(); ++i) {
      TH1D* h = normalized_clone(hists[i], Form("tail_norm_%zu", i + 1));
      g55->SetPoint(i, i + 1, h->GetBinContent(8));
      g65->SetPoint(i, i + 1, h->GetBinContent(9));
      delete h;
    }

    TCanvas* c = new TCanvas("c_tail_evolution", "", 800, 600);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetBottomMargin(0.12);
    g55->SetTitle(";Bayes iteration;Unit-area tail-bin content");
    g55->SetMarkerStyle(20);
    g55->SetMarkerColor(kBlue + 1);
    g55->SetLineColor(kBlue + 1);
    g55->SetLineWidth(2);
    g65->SetMarkerStyle(21);
    g65->SetMarkerColor(kRed + 1);
    g65->SetLineColor(kRed + 1);
    g65->SetLineWidth(2);
    g55->Draw("APL");
    g65->Draw("PL SAME");
    TLegend* leg = new TLegend(0.55, 0.70, 0.83, 0.84);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.034);
    leg->AddEntry(g55, "55-60 bin", "lp");
    leg->AddEntry(g65, "60-70 bin", "lp");
    leg->Draw();
    c->SaveAs(outname);
    delete c;
    delete g55;
    delete g65;
  }

  void draw_scalar_metrics(TH1D* h_iter, TH1D* h_data, TH1D* h_mc, TH1D* h_total,
                           const int best_iter, const char* label, const char* outname)
  {
    const std::string out_path(outname);
    TCanvas* c = new TCanvas(Form("c_%s", h_total->GetName()), "", 800, 650);
    c->SetTopMargin(0.08);
    c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.15);
    c->SetRightMargin(0.05);
    c->SetTicks(1, 1);

    style_hist(h_iter, kBlue + 1, 20);
    style_hist(h_data, kRed + 1, 24);
    style_hist(h_mc, kGreen + 2, 25);
    style_hist(h_total, kBlack, 21);

    const double ymax = std::max({h_iter->GetMaximum(), h_data->GetMaximum(),
                                  h_mc->GetMaximum(), h_total->GetMaximum()});
    h_total->SetTitle("");
    h_total->GetXaxis()->SetTitle("n_{iter}");
    h_total->GetYaxis()->SetTitle("#sqrt{#Sigma#sigma^{2}} / #sqrt{N_{bins}}");
    h_total->GetXaxis()->CenterTitle();
    h_total->GetYaxis()->CenterTitle();
    h_total->GetXaxis()->SetTitleSize(0.05);
    h_total->GetYaxis()->SetTitleSize(0.05);
    h_total->GetYaxis()->SetTitleOffset(1.35);
    h_total->GetYaxis()->SetRangeUser(0.0, std::max(1e-6, 1.35 * ymax));
    h_total->GetXaxis()->SetRangeUser(0.5, h_total->GetNbinsX() + 0.5);
    h_total->Draw("PL");
    h_iter->Draw("PL SAME");
    h_data->Draw("PL SAME");
    h_mc->Draw("PL SAME");

    TLine* best = new TLine(best_iter, 0.0, best_iter, std::max(1e-6, 1.25 * ymax));
    best->SetLineStyle(2);
    best->SetLineWidth(2);
    best->Draw("SAME");

    TLegend* leg = new TLegend(0.28, 0.64, 0.55, 0.84);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.034);
    leg->AddEntry(h_total, "#sigma_{tot}", "lep");
    leg->AddEntry(h_iter, "#delta_{iter}", "lep");
    leg->AddEntry(h_data, "#sigma_{data}", "lep");
    leg->AddEntry(h_mc, "#sigma_{MC}", "lep");
    leg->Draw();

    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(42);
    latex.SetTextSize(0.034);
    latex.DrawLatex(0.62, 0.86, label);
    latex.DrawLatex(0.62, 0.80, Form("N_{iter}^{best} = %d", best_iter));

    c->SaveAs(out_path.c_str());
    delete best;
    delete c;
  }

  void fill_pseudo_data(TRandom3& rng, const ScenarioConfig& cfg, const double frac_smear,
                        TH1D* htruth_data, TH1D* hdata_reco)
  {
    for (int i = 0; i < cfg.n_data; ++i) {
      const double truth = sample_power_law(rng, kEdges[0], kEdges[kNBins], cfg.data_slope);
      const double reco = smear_pt(rng, truth, frac_smear);
      htruth_data->Fill(truth);
      if (reco >= kEdges[0] && reco < kEdges[kNBins]) hdata_reco->Fill(reco);
    }

    if (cfg.extra_tail_bin >= 1 && cfg.extra_tail_bin <= kNBins && cfg.extra_tail_counts > 0) {
      for (int i = 0; i < cfg.extra_tail_counts; ++i) {
        hdata_reco->AddBinContent(cfg.extra_tail_bin, 1.0);
        hdata_reco->SetBinError(cfg.extra_tail_bin, std::sqrt(hdata_reco->GetBinContent(cfg.extra_tail_bin)));
      }
    }

    if (cfg.min_tail_bin >= 1 && cfg.min_tail_bin <= kNBins && cfg.min_tail_counts > 0) {
      for (int ib = cfg.min_tail_bin; ib <= kNBins; ++ib) {
        const double current = hdata_reco->GetBinContent(ib);
        if (current >= cfg.min_tail_counts) continue;
        hdata_reco->AddBinContent(ib, cfg.min_tail_counts - current);
        hdata_reco->SetBinError(ib, std::sqrt(hdata_reco->GetBinContent(ib)));
      }
    }
  }

  std::vector<TH1D*> unfold_iterations(RooUnfoldResponse& response, TH1D* hdata_reco,
                                       const int max_iter, const std::string& prefix)
  {
    std::vector<TH1D*> unfolded;
    for (int iter = 1; iter <= max_iter; ++iter) {
      RooUnfoldBayes unfold(&response, hdata_reco, iter);
      unfold.SetVerbose(0);
      TH1D* h = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
      h->SetName(Form("%s_h_unfold_iter%d", prefix.c_str(), iter));
      h->SetDirectory(nullptr);
      unfolded.push_back(h);
    }
    return unfolded;
  }

  void draw_total_metric(RooUnfoldResponse& response, TH1D* hdata_reco,
                         TH1D* hreco_response, TH1D* htruth_response, TH2D* hmatrix,
                         const int max_iter, const int n_data_toys, const int n_mc_toys,
                         const int first_active_bin, const int last_active_bin,
                         const int seed, const char* label, const char* outname,
                         TFile* fout, const std::string& prefix)
  {
    const std::string out_path(outname);
    const int max_metric_iter = std::max(2, max_iter);
    const int n_metric_bins = max_metric_iter - 1;
    const int last_bin_use = (last_active_bin > 0) ? std::min(last_active_bin, kNBins) : kNBins;
    const int first_bin_use = std::max(1, first_active_bin);
    const int nbins_active = std::max(1, last_bin_use - first_bin_use + 1);
    const double scalar_scale = 1.0 / std::sqrt(static_cast<double>(nbins_active));

    TRandom3 rng_data(seed + 3000);
    TRandom3 rng_mc(seed + 9000);

    std::vector<TH1D*> h_nominal(max_metric_iter + 1, nullptr);
    for (int iter = 1; iter <= max_metric_iter; ++iter) {
      RooUnfoldBayes unfold(&response, hdata_reco, iter);
      unfold.SetVerbose(0);
      h_nominal[iter] = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
      h_nominal[iter]->SetName(Form("%s_metric_nominal_iter%d", prefix.c_str(), iter));
      h_nominal[iter]->SetDirectory(nullptr);
    }

    std::vector<std::vector<double>> data_rms_abs(max_metric_iter + 1, std::vector<double>(kNBins, 0.0));
    for (int iter = 1; iter <= max_metric_iter; ++iter) {
      std::vector<double> sum(kNBins, 0.0);
      std::vector<double> sumsq(kNBins, 0.0);
      for (int itoy = 0; itoy < n_data_toys; ++itoy) {
        TH1D* htoy = fluctuate_hist_poisson(hdata_reco, rng_data,
                                            Form("%s_data_toy_iter%d_toy%d", prefix.c_str(), iter, itoy));
        RooUnfoldBayes unfold(&response, htoy, iter);
        unfold.SetVerbose(0);
        TH1D* hunf = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
        hunf->SetDirectory(nullptr);
        accumulate_rms_vectors(sum, sumsq, hunf);
        delete hunf;
        delete htoy;
      }
      data_rms_abs[iter] = rms_from_sums(sum, sumsq, n_data_toys);
    }

    std::vector<std::vector<double>> mc_rms_abs(max_metric_iter + 1, std::vector<double>(kNBins, 0.0));
    for (int iter = 1; iter <= max_metric_iter; ++iter) {
      std::vector<double> sum(kNBins, 0.0);
      std::vector<double> sumsq(kNBins, 0.0);
      for (int itoy = 0; itoy < n_mc_toys; ++itoy) {
        TH2D* hmatrix_toy = fluctuate_hist2_poisson(hmatrix, rng_mc,
                                                    Form("%s_response_toy_iter%d_toy%d", prefix.c_str(), iter, itoy));
        TH1D* hreco_ref = clone_hist(hreco_response, Form("%s_reco_ref_iter%d_toy%d", prefix.c_str(), iter, itoy));
        TH1D* htruth_ref = clone_hist(htruth_response, Form("%s_truth_ref_iter%d_toy%d", prefix.c_str(), iter, itoy));
        RooUnfoldResponse response_toy(hreco_ref, htruth_ref, hmatrix_toy,
                                       Form("%s_response_toy_iter%d_toy%d", prefix.c_str(), iter, itoy), "");
        RooUnfoldBayes unfold(&response_toy, hdata_reco, iter);
        unfold.SetVerbose(0);
        TH1D* hunf = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
        hunf->SetDirectory(nullptr);
        accumulate_rms_vectors(sum, sumsq, hunf);
        delete hunf;
        delete hreco_ref;
        delete htruth_ref;
        delete hmatrix_toy;
      }
      mc_rms_abs[iter] = rms_from_sums(sum, sumsq, n_mc_toys);
    }

    TH1D* h_iter_scalar = new TH1D(Form("%s_h_iter_variation_scalar", prefix.c_str()),
                                   ";Iteration N;Quadrature sum over active bins",
                                   n_metric_bins, 0.5, max_metric_iter - 0.5);
    TH1D* h_data_scalar = new TH1D(Form("%s_h_data_stat_scalar", prefix.c_str()),
                                   ";Iteration N;Quadrature sum over active bins",
                                   n_metric_bins, 0.5, max_metric_iter - 0.5);
    TH1D* h_mc_scalar = new TH1D(Form("%s_h_mc_stat_scalar", prefix.c_str()),
                                 ";Iteration N;Quadrature sum over active bins",
                                 n_metric_bins, 0.5, max_metric_iter - 0.5);
    TH1D* h_total_scalar = new TH1D(Form("%s_h_total_metric_scalar", prefix.c_str()),
                                    ";Iteration N;Quadrature sum over active bins",
                                    n_metric_bins, 0.5, max_metric_iter - 0.5);
    TH2D* h_total_bin = new TH2D(Form("%s_h_total_metric_bin", prefix.c_str()),
                                 ";Iteration N;Truth bin;Fractional uncertainty",
                                 n_metric_bins, 0.5, max_metric_iter - 0.5,
                                 kNBins, 0.5, kNBins + 0.5);
    h_iter_scalar->SetDirectory(nullptr);
    h_data_scalar->SetDirectory(nullptr);
    h_mc_scalar->SetDirectory(nullptr);
    h_total_scalar->SetDirectory(nullptr);
    h_total_bin->SetDirectory(nullptr);

    for (int iter = 1; iter < max_metric_iter; ++iter) {
      std::vector<double> iter_frac(kNBins, -1.0);
      std::vector<double> data_frac(kNBins, -1.0);
      std::vector<double> mc_frac(kNBins, -1.0);
      std::vector<double> total_frac(kNBins, -1.0);

      for (int ib = 1; ib <= kNBins; ++ib) {
        const double nominal = h_nominal[iter]->GetBinContent(ib);
        const double next = h_nominal[iter + 1]->GetBinContent(ib);
        const double a = fractional_from_absolute(std::abs(next - nominal), nominal);
        const double b = fractional_from_absolute(data_rms_abs[iter][ib - 1], nominal);
        const double c = fractional_from_absolute(mc_rms_abs[iter][ib - 1], nominal);
        if (a >= 0.0) iter_frac[ib - 1] = a;
        if (b >= 0.0) data_frac[ib - 1] = b;
        if (c >= 0.0) mc_frac[ib - 1] = c;
        if (a >= 0.0 && b >= 0.0 && c >= 0.0) total_frac[ib - 1] = std::sqrt(a * a + b * b + c * c);
        h_total_bin->SetBinContent(iter, ib, total_frac[ib - 1] > 0.0 ? total_frac[ib - 1] : 0.0);
      }

      h_iter_scalar->SetBinContent(iter, scalar_scale * quadrature_sum_over_bins(iter_frac, first_bin_use, last_bin_use));
      h_data_scalar->SetBinContent(iter, scalar_scale * quadrature_sum_over_bins(data_frac, first_bin_use, last_bin_use));
      h_mc_scalar->SetBinContent(iter, scalar_scale * quadrature_sum_over_bins(mc_frac, first_bin_use, last_bin_use));
      h_total_scalar->SetBinContent(iter, scalar_scale * quadrature_sum_over_bins(total_frac, first_bin_use, last_bin_use));
    }

    const int selected_iter = first_minimum_bin(h_total_scalar);
    draw_scalar_metrics(h_iter_scalar, h_data_scalar, h_mc_scalar, h_total_scalar,
                        selected_iter, label, out_path.c_str());

    fout->cd();
    h_iter_scalar->Write();
    h_data_scalar->Write();
    h_mc_scalar->Write();
    h_total_scalar->Write();
    h_total_bin->Write();
    TParameter<int>(Form("%s_selected_iter_total_metric", prefix.c_str()), selected_iter).Write();
    TParameter<int>(Form("%s_n_data_toys", prefix.c_str()), n_data_toys).Write();
    TParameter<int>(Form("%s_n_mc_toys", prefix.c_str()), n_mc_toys).Write();
    TParameter<int>(Form("%s_active_first_bin", prefix.c_str()), first_bin_use).Write();
    TParameter<int>(Form("%s_active_last_bin", prefix.c_str()), last_bin_use).Write();

    std::cout << "Total-metric selection for " << prefix
              << " = " << selected_iter
              << " | iter=" << h_iter_scalar->GetBinContent(selected_iter)
              << " data=" << h_data_scalar->GetBinContent(selected_iter)
              << " mc=" << h_mc_scalar->GetBinContent(selected_iter)
              << " total=" << h_total_scalar->GetBinContent(selected_iter)
              << std::endl;

    for (TH1D* h : h_nominal) delete h;
    delete h_iter_scalar;
    delete h_data_scalar;
    delete h_mc_scalar;
    delete h_total_scalar;
    delete h_total_bin;
  }

  void run_scenario(TRandom3& rng, RooUnfoldResponse& response, const ScenarioConfig& cfg,
                    const double frac_smear, const int max_iter, TH1D* htruth_response,
                    TH1D* hreco_response, TH2D* hmatrix,
                    const int n_metric_toys, TFile* fout)
  {
    const std::string prefix = scenario_prefix(cfg);
    TH1D* htruth_data = make_hist(Form("%s_h_truth_data_expectation", prefix.c_str()),
                                  "truth pseudo-data expectation");
    TH1D* hdata_reco = make_hist(Form("%s_h_data_reco", prefix.c_str()),
                                 "reco pseudo-data counts");
    fill_pseudo_data(rng, cfg, frac_smear, htruth_data, hdata_reco);

    std::vector<TH1D*> unfolded = unfold_iterations(response, hdata_reco, max_iter, prefix);

    const std::string plot_dir = Form("plots/%s", prefix.c_str());
    gSystem->mkdir(plot_dir.c_str(), true);
    draw_single_hist(htruth_data, Form("%s/truth_data_expectation.pdf", plot_dir.c_str()),
                     cfg.label.c_str(), "Truth pseudo-data counts", kBlack, 20);
    draw_single_hist(hdata_reco, Form("%s/reco_pseudo_data.pdf", plot_dir.c_str()),
                     cfg.label.c_str(), "Reco pseudo-data counts", kRed + 1, 21);
    draw_iterations(unfolded, htruth_response,
                    Form("%s/nominal_equivalent_iterations_vs_prior_counts.pdf", plot_dir.c_str()),
                    false, "response truth / prior");
    draw_iterations(unfolded, htruth_response,
                    Form("%s/nominal_equivalent_iterations_vs_prior_unit_area.pdf", plot_dir.c_str()),
                    true, "response truth / prior");
    draw_iterations(unfolded, htruth_data,
                    Form("%s/closure_iterations_vs_data_truth_unit_area.pdf", plot_dir.c_str()),
                    true, "data truth");
    draw_tail_evolution(unfolded, Form("%s/tail_evolution.pdf", plot_dir.c_str()));
    draw_total_metric(response, hdata_reco, hreco_response, htruth_response, hmatrix,
                      max_iter, n_metric_toys, n_metric_toys, 1, kNBins,
                      12345 + static_cast<int>(std::hash<std::string>{}(cfg.tag) % 100000),
                      cfg.label.c_str(),
                      Form("%s/total_metric.pdf", plot_dir.c_str()), fout, prefix);

    fout->cd();
    htruth_data->Write();
    hdata_reco->Write();
    for (TH1D* h : unfolded) h->Write();

    std::cout << "Scenario " << cfg.tag
              << ": n_data=" << cfg.n_data
              << " data_slope=" << cfg.data_slope
              << " extra_tail_bin=" << cfg.extra_tail_bin
              << " extra_tail_counts=" << cfg.extra_tail_counts
              << std::endl;

    for (TH1D* h : unfolded) delete h;
    delete htruth_data;
    delete hdata_reco;
  }
}

void toyUnfoldDebug(const int n_response = 2000000,
                    const int n_data = 1800,
                    const double slope = 7.0,
                    const double frac_smear = 0.18,
                    const int max_iter = 10,
                    const int seed = 12345,
                    const int extra_tail_bin = 9,
                    const int extra_tail_counts = 2,
                    const bool run_stat_shape_scan = true,
                    const double alternate_data_slope = 6.4,
                    const int n_metric_toys = 1000)
{
  gStyle->SetOptStat(0);
  gSystem->mkdir("plots", true);

  TRandom3 rng(seed);

  TH1D* htruth_response = make_hist("h_truth_response", "truth response counts");
  TH1D* hreco_response = make_hist("h_reco_response", "reco response counts");
  TH2D* hmatrix = new TH2D("h_response_matrix", ";p_{T}^{reco};p_{T}^{truth}",
                           kNBins, kEdges, kNBins, kEdges);
  hmatrix->SetDirectory(nullptr);

  RooUnfoldResponse response(hreco_response, htruth_response, hmatrix, "response", "");
  for (int i = 0; i < n_response; ++i) {
    const double truth = sample_power_law(rng, kEdges[0], kEdges[kNBins], slope);
    const double reco = smear_pt(rng, truth, frac_smear);
    htruth_response->Fill(truth);
    if (reco >= kEdges[0] && reco < kEdges[kNBins]) {
      hreco_response->Fill(reco);
      hmatrix->Fill(reco, truth);
      response.Fill(reco, truth);
    } else {
      response.Miss(truth);
    }
  }

  ScenarioConfig nominal_cfg = {
    "nominal_lowstat_same_shape",
    "same shape, low stats",
    n_data,
    slope,
    extra_tail_bin,
    extra_tail_counts,
    0,
    0
  };

  TH1D* htruth_data = make_hist("h_truth_data_expectation", "truth pseudo-data expectation");
  TH1D* hdata_reco = make_hist("h_data_reco", "reco pseudo-data counts");
  fill_pseudo_data(rng, nominal_cfg, frac_smear, htruth_data, hdata_reco);

  std::vector<TH1D*> unfolded = unfold_iterations(response, hdata_reco, max_iter, "nominal");

  draw_iterations(unfolded, htruth_response, "plots/toy_nominal_equivalent_iterations_vs_prior_counts.pdf",
                  false, "response truth / prior");
  draw_iterations(unfolded, htruth_response, "plots/toy_nominal_equivalent_iterations_vs_prior_unit_area.pdf",
                  true, "response truth / prior");
  draw_iterations(unfolded, htruth_data, "plots/toy_unfold_iterations_counts.pdf", false, "data truth");
  draw_iterations(unfolded, htruth_data, "plots/toy_unfold_iterations_unit_area.pdf", true, "data truth");
  draw_tail_evolution(unfolded, "plots/toy_tail_evolution.pdf");
  draw_single_hist(htruth_response, "plots/toy_initial_prior_truth.pdf",
                   "initial truth / prior", "Response-training counts", kBlack, 20);
  draw_single_hist(hreco_response, "plots/toy_smeared_reco.pdf",
                   "smeared reco from same events", "Response-training counts", kBlue + 1, 24);
  draw_response_truth_vs_reco(htruth_response, hreco_response,
                              "plots/toy_prior_vs_smeared_reco_unit_area.pdf");
  draw_response_matrix(hmatrix, "plots/toy_response_matrix.pdf");
  draw_single_hist(hdata_reco, "plots/toy_pseudo_data_reco.pdf",
                   "low-stat reco pseudo-data", "Pseudo-data counts", kRed + 1, 21);

  TFile* fout = TFile::Open("toyUnfoldDebug.root", "RECREATE");
  htruth_response->Write();
  hreco_response->Write();
  hmatrix->Write();
  htruth_data->Write();
  hdata_reco->Write();
  for (TH1D* h : unfolded) h->Write();
  draw_total_metric(response, hdata_reco, hreco_response, htruth_response, hmatrix,
                    max_iter, n_metric_toys, n_metric_toys, 1, kNBins, seed + 50000,
                    "nominal low-stat same shape", "plots/toy_total_metric.pdf", fout, "nominal");

  if (run_stat_shape_scan) {
    const int high_stats = std::max(200000, n_data * 100);
    const int low_stats = std::max(12000, n_data);
    const int poor_stats = std::max(3000, n_data / 2);
    const std::vector<ScenarioConfig> scenarios = {
      {"same_shape_highstat", "same shape, high stats", high_stats, slope, 0, 0, 0, 0},
      {"same_shape_lowstat", "same shape, low stats", low_stats, slope, extra_tail_bin, extra_tail_counts, 6, 5},
      {"same_shape_poorstat", "same shape, poor stats", poor_stats, slope, extra_tail_bin, extra_tail_counts, 6, 1},
      {"different_shape_highstat", "different shape, high stats", high_stats, alternate_data_slope, 0, 0, 0, 0},
      {"different_shape_lowstat", "different shape, low stats", low_stats, alternate_data_slope, extra_tail_bin, extra_tail_counts, 6, 5},
      {"different_shape_poorstat", "different shape, poor stats", poor_stats, alternate_data_slope, extra_tail_bin, extra_tail_counts, 6, 1}
    };

    for (const ScenarioConfig& cfg : scenarios) {
      run_scenario(rng, response, cfg, frac_smear, max_iter, htruth_response,
                   hreco_response, hmatrix, n_metric_toys, fout);
    }
  }

  fout->Close();

  std::cout << "Toy settings: n_response=" << n_response
            << " n_data=" << n_data
            << " slope=" << slope
            << " alternate_data_slope=" << alternate_data_slope
            << " frac_smear=" << frac_smear
            << " extra_tail_bin=" << extra_tail_bin
            << " extra_tail_counts=" << extra_tail_counts
            << " run_stat_shape_scan=" << run_stat_shape_scan
            << " n_metric_toys=" << n_metric_toys << std::endl;
  std::cout << "Wrote toyUnfoldDebug.root and plots/*.pdf" << std::endl;

  for (TH1D* h : unfolded) delete h;
  delete htruth_response;
  delete hreco_response;
  delete hmatrix;
  delete htruth_data;
  delete hdata_reco;
}
