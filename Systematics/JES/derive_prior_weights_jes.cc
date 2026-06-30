#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TMath.h"
#include "TPad.h"
#include "TParameter.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

#include "../../Headers/basicplotutils.h"
#include "../../Headers/unfold_plot_utils.h"

namespace {
  const int kJESPriorSelections = nCentBins + 1;
  const int kJESPriorIter = 1;

  const char* sel_label(const int isel) {
    return (isel == 0) ? "all" : Form("cent%d", isel - 1);
  }
  std::string sel_suffix(const int isel) {
    return (isel == 0) ? "" : Form("_cent%d", isel - 1);
  }
  const char* cent_text(const int isel) {
    return (isel == 0) ? "0-100%" : cent_str[isel - 1].c_str();
  }

  using UnfoldPlotUtils::style_top_hist;
  using UnfoldPlotUtils::make_ratio_frame;
  using UnfoldPlotUtils::find_hist_range;
  using UnfoldPlotUtils::draw_label_block;

  bool find_valid_fit_range(TH1D* h, double& xmin, double& xmax) {
    if (!h) return false;
    int first = -1;
    int last = -1;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double value = h->GetBinContent(ib);
      if (!std::isfinite(value) || value <= 0.0) continue;
      if (first < 0) first = ib;
      last = ib;
    }
    if (first < 0 || last < 0 || first >= last) return false;
    xmin = h->GetXaxis()->GetBinLowEdge(first);
    xmax = h->GetXaxis()->GetBinUpEdge(last);
    return xmax > xmin;
  }

  // ============================================================================
  // Per-(jes_tag × dijet × cent) fit-spec dispatch.
  // To change the formula / init / bounds for a single plot, edit ONLY its branch.
  // Each spec is: { formula, name_suffix, init_params, {(idx, low, high), ...} }.
  // Defaults: fit range [10, 80]. Override xmin/xmax by adding to the FitSpec.
  // ============================================================================
  struct FitSpec {
    std::string formula;
    std::string name_sfx;
    std::vector<double> init;
    std::vector<std::tuple<int, double, double>> limits;
    double xmin = 10.0;
    double xmax = 80.0;
  };

  // Form constants — define new ones here when needed.
  constexpr const char* kFormSigmoid5    = "([0] + [1]/(1.+exp((x-[2])/[3]))) * (1. + [4]*x)";
  constexpr const char* kFormSigmoidLin  = "[0] + [1]/(1.+exp(-(x-[2])/[3])) + [4]*x";
  constexpr const char* kFormLinear      = "[0] + [1]*x";
  constexpr const char* kFormLinGauss    = "[0] + [1]*x + [2]*exp(-0.5*((x-[3])/[4])^2)";
  constexpr const char* kFormLinMinusGauss = "[0] + [1]*x - [2]*exp(-0.5*((x-[3])/[4])^2)";
  constexpr const char* kFormLinMinusDoubleGauss =
      "[0] + [1]*x - [2]*exp(-0.5*((x-[3])/[4])^2) - [5]*exp(-0.5*((x-[6])/[7])^2)";
  constexpr const char* kFormLinMinusGaussPlusGauss =
      "[0] + [1]*x - [2]*exp(-0.5*((x-[3])/[4])^2) + [5]*exp(-0.5*((x-[6])/[7])^2)";
  constexpr const char* kFormThreshPower = "[0] + [1]*x + [2]*pow(TMath::Max(0.,x-[3]),[4])";

  FitSpec choose_fit_spec(const char* jes_tag, bool is_dijet1, const std::string& sel,
                          TH1D* hpw)
  {
    const bool is_jes_up = (strcmp(jes_tag, "jes_up") == 0);

    // data-driven seeds (used by some specs)
    double first_value = 1.0, last_value = 1.0, min_value = 1.0;
    if (hpw) {
      bool init_set = false;
      for (int ib = 1; ib <= hpw->GetNbinsX(); ++ib) {
        const double v = hpw->GetBinContent(ib);
        if (!std::isfinite(v) || v <= 0.0) continue;
        if (!init_set) { first_value = v; min_value = v; init_set = true; }
        last_value = v;
        if (v < min_value) min_value = v;
      }
    }
    (void)min_value;  // kept for future per-cell init formulas

    // Spec used by jes_down branches that previously used sigmoid_lin with data-driven init.
    auto spec_jesdown_sigmoid_lin = [&]() -> FitSpec {
      return { kFormSigmoidLin, "sigmoid_lin",
               {first_value, last_value - first_value, 50.0, 10.0, 0.0},
               {{1, 0.0, 5.0}, {3, 1.0, 30.0}} };
    };
    auto spec_jesdown_sigmoid5 = []() -> FitSpec {
      return { kFormSigmoid5, "sigmoid5",
               {0.8, 0.2, 35.0, 12.0, 0.0}, {} };
    };

    // ============ jes_up dijet0 ============
    if (is_jes_up && !is_dijet1) {
      if (sel == "all")   return { kFormSigmoidLin, "sigmoid_lin",  // smooth fall 1.0→0.5 across full range, sigmoid does most of the drop
                                    {1.02, -0.50, 45.0, 12.0, -0.0001},
                                    {{1, -0.60, -0.40}, {2, 35.0, 55.0}, {3, 6.0, 18.0}, {4, -0.0005, 0.0}} };
      if (sel == "cent0") return { kFormSigmoidLin, "sigmoid_lin",  // smooth fall 1.01→0.66; relax [1] so plateau lands at data, not below
                                    {1.02, -0.36, 33.0, 10.0, -0.0001},
                                    {{1, -0.45, -0.25}, {2, 25.0, 45.0}, {3, 5.0, 15.0}, {4, -0.0005, 0.0}} };
      if (sel == "cent1") return { kFormSigmoidLin, "sigmoid_lin",  // plateau then fall 1.0→0.66; center near data midpoint (~42 GeV)
                                    {1.02, -0.36, 42.0, 8.0, -0.0002},
                                    {{1, -0.50, -0.25}, {2, 35.0, 50.0}, {3, 4.0, 15.0}, {4, -0.002, 0.0}} };
      if (sel == "cent2") return { kFormSigmoid5,   "sigmoid5",     // hump-then-fall
                                    {0.65, 0.37, 50.0, 6.0, 0.001},
                                    {{2, 40.0, 65.0}, {3, 1.0, 30.0}} };
      if (sel == "cent3") return { kFormLinGauss, "lin_gauss",      // plateau + neg-gauss dip at ~47 GeV; slope locked near 0 to avoid high-pT overshoot
                                    {1.00, 0.0, -0.25, 47.0, 12.0},
                                    {{0, 0.90, 1.10}, {1, -0.0005, 0.0005}, {2, -0.45, -0.10}, {3, 40.0, 55.0}, {4, 8.0, 18.0}} };
    }

    // ============ jes_up dijet1 ============
    if (is_jes_up && is_dijet1) {
      if (sel == "all")   return { kFormSigmoidLin,  "sigmoid_lin",     // monotonic rise into a broad plateau with only mild late softening
                                    {0.97, 0.42, 37.0, 7.0, -0.0020},
                                    {{1, 0.20, 0.70}, {2, 30.0, 48.0}, {3, 3.5, 16.0}, {4, -0.0040, -0.0005}} };
      if (sel == "cent0") return { kFormSigmoidLin,  "sigmoid_lin",     // same shape family, but explicitly force a lower high-pT tail
                                    {1.03, 0.46, 36.0, 6.5, -0.0060},
                                    {{1, 0.28, 0.52}, {2, 30.0, 46.0}, {3, 3.5, 12.0}, {4, -0.0080, -0.0048}} };
      if (sel == "cent1") return { kFormLinGauss,    "lin_gauss",       {1.0,   0.0,    0.20, 40.0, 15.0}, {} };
      if (sel == "cent2") return { kFormLinGauss,    "lin_gauss",       {1.0,   0.0,    0.20, 40.0, 15.0}, {} };
      if (sel == "cent3") return { kFormThreshPower, "threshold_power", {0.9,   0.005,  0.001, 50.0, 2.0}, {{3, 45.0, 60.0}, {4, 1.0, 4.0}} };
    }

    // ============ jes_down dijet0 ============
    if (!is_jes_up && !is_dijet1) {
      if (sel == "all")   return spec_jesdown_sigmoid5();   // bowl-then-rise, same trend as cent0
      if (sel == "cent0") return { kFormSigmoid5, "sigmoid5",  // flat-then-fall: bound p2 to the fall region so the sigmoid can't escape
                                    {0.73, 0.27, 52.0, 6.0, 0.001},
                                    {{2, 40.0, 65.0}, {3, 1.0, 30.0}} };
      if (sel == "cent1") return { kFormSigmoid5, "sigmoid5",  // hump-then-fall: seed real sigmoid, bound p3 off zero
                                    {0.68, 0.32, 50.0, 7.0, 0.002},
                                    {{3, 1.0, 30.0}} };
      if (sel == "cent2") return { kFormSigmoidLin, "sigmoid_lin",  // broad dip with gentle late recovery
                                    {1.02, -0.45, 51.0, 8.5, 0.005},
                                    {{1, -1.5, 0.0}, {2, 40.0, 62.0}, {3, 2.0, 20.0}, {4, -0.002, 0.015}} };
      if (sel == "cent3") return { kFormSigmoidLin, "sigmoid_lin",  // smooth fall 1.0→0.65 plateau; linear locked near 0
                                    {1.05, -0.35, 35.0, 8.0, -0.0001},
                                    {{1, -0.50, -0.25}, {2, 25.0, 50.0}, {3, 4.0, 16.0}, {4, -0.0005, 0.0}} };
    }

    // ============ jes_down dijet1 ============
    if (!is_jes_up && is_dijet1) {
      if (sel == "all")   return { kFormLinGauss, "lin_gauss",  // mild rise to ~35-40, then fall
                                    {0.98, -0.0040, 0.22, 39.0, 11.0},
                                    {{1, -0.008, -0.0010}, {2, 0.05, 0.40}, {3, 28.0, 48.0}, {4, 5.0, 20.0}} };
      if (sel == "cent0") return { kFormLinGauss, "lin_gauss",  // stronger mid-pT hump, steeper tail
                                    {0.99, -0.0050, 0.24, 40.0, 10.0},
                                    {{1, -0.010, -0.0015}, {2, 0.06, 0.45}, {3, 30.0, 48.0}, {4, 5.0, 18.0}} };
      if (sel == "cent1") return { kFormLinGauss, "lin_gauss",  // largest hump among the bad cases
                                    {1.00, -0.0060, 0.28, 38.0, 10.0},
                                    {{1, -0.012, -0.0020}, {2, 0.08, 0.55}, {3, 28.0, 46.0}, {4, 5.0, 18.0}} };
      if (sel == "cent2") return { kFormLinGauss, "lin_gauss",  // broad hump with a shallower fall
                                    {1.00, -0.0040, 0.20, 39.0, 12.0},
                                    {{1, -0.008, -0.0010}, {2, 0.04, 0.40}, {3, 30.0, 50.0}, {4, 6.0, 22.0}} };
      if (sel == "cent3") return { kFormSigmoidLin, "sigmoid_lin",  // hump-then-strong-fall
                                    {0.85, 1.0, 50.0, 8.0, -0.015},
                                    {{1, 0.0, 5.0}, {3, 1.0, 30.0}} };
    }

    // Fallback (should not be reached)
    return { "pol3", "pol3", {}, {} };
  }
}

void derive_prior_weights_jes(const char* jes_tag,
                              bool applyDijetCut = false)
{
  const int dijet_num = applyDijetCut ? 1 : 0;
  TFile* funfold = TFile::Open(Form("unfolding_baseline_%s_dijet%d_ptrecoweight0.root", jes_tag, dijet_num), "READ");
  TFile* finit   = TFile::Open(Form("unfold_iter_baseline_%s_dijet%d_ptrecoweight0.root", jes_tag, dijet_num), "READ");
  if (!funfold || funfold->IsZombie() || !finit || finit->IsZombie()) {
    std::cerr << "derive_prior_weights_jes: failed to open inputs for " << jes_tag << std::endl;
    return;
  }

  TFile* fprior = TFile::Open(Form("baseline_prior_weights_%s_dijet%d_ptrecoweight0.root", jes_tag, dijet_num), "RECREATE");
  if (!fprior || fprior->IsZombie()) {
    std::cerr << "derive_prior_weights_jes: failed to create output" << std::endl;
    return;
  }
  TParameter<int>("baseline_prior_iter", kJESPriorIter).Write();

  const std::string plot_dir = Form("plots_prior_weights_%s_dijet%d_ptrecoweight0", jes_tag, dijet_num);
  gSystem->mkdir(plot_dir.c_str(), true);

  for (int isel = 0; isel < kJESPriorSelections; ++isel) {
    const std::string suffix = sel_suffix(isel);

    TH1D* h_truth_total = static_cast<TH1D*>(funfold->Get(Form("h_truth_total%s_baseline", suffix.c_str())));
    TH1D* h_unfold_final = static_cast<TH1D*>(finit->Get(Form("h_data_unfold_final_%s_baseline_iter%d", sel_label(isel), kJESPriorIter)));

    if (!h_truth_total || !h_unfold_final) {
      std::cerr << "derive_prior_weights_jes: missing hists for " << sel_label(isel) << std::endl;
      continue;
    }

    // normalize both
    TH1D* h_truth_norm = static_cast<TH1D*>(h_truth_total->Clone(Form("h_truth_norm_%s", sel_label(isel))));
    h_truth_norm->SetDirectory(nullptr);
    if (h_truth_norm->Integral() > 0) h_truth_norm->Scale(1.0 / h_truth_norm->Integral());

    TH1D* h_unfold_norm = static_cast<TH1D*>(h_unfold_final->Clone(Form("h_unfold_norm_%s", sel_label(isel))));
    h_unfold_norm->SetDirectory(nullptr);
    if (h_unfold_norm->Integral() > 0) h_unfold_norm->Scale(1.0 / h_unfold_norm->Integral());

    TH1D* h_prior_weight = static_cast<TH1D*>(h_unfold_norm->Clone(Form("h_prior_weight_%s", sel_label(isel))));
    h_prior_weight->SetDirectory(nullptr);
    h_prior_weight->Divide(h_truth_norm);

    fprior->cd();
    h_prior_weight->Write();

    TF1* f_prior_weight = nullptr;
    double fit_xmin = 0.0, fit_xmax = 0.0;
    const FitSpec spec = choose_fit_spec(jes_tag, applyDijetCut, sel_label(isel), h_prior_weight);
    if (find_valid_fit_range(h_prior_weight, fit_xmin, fit_xmax)) {
      fit_xmin = spec.xmin;
      fit_xmax = spec.xmax;
      f_prior_weight = new TF1(Form("f_prior_weight_%s_%s", sel_label(isel), spec.name_sfx.c_str()),
                                spec.formula.c_str(), fit_xmin, fit_xmax);
      for (size_t ip = 0; ip < spec.init.size(); ++ip) {
        f_prior_weight->SetParameter(static_cast<int>(ip), spec.init[ip]);
      }
      for (const auto& lim : spec.limits) {
        f_prior_weight->SetParLimits(std::get<0>(lim), std::get<1>(lim), std::get<2>(lim));
      }
      f_prior_weight->SetLineColor(kBlue + 1);
      f_prior_weight->SetLineWidth(2);
      h_prior_weight->Fit(f_prior_weight, "QR0");
    } else {
      f_prior_weight = new TF1(Form("f_prior_weight_%s_%s", sel_label(isel), spec.name_sfx.c_str()),
                                "1.0", ptbinjet_truth[0], ptbinjet_truth[n_ptbinjet_truth]);
      f_prior_weight->SetLineColor(kBlue + 1);
      f_prior_weight->SetLineWidth(2);
    }
    fprior->cd();
    f_prior_weight->Write();

    // --- draw prior weight plot (same layout as nominal draw_unfold_baseline) ---
    TCanvas* c = new TCanvas(Form("c_prior_%s_%s", jes_tag, sel_label(isel)), "", 800, 800);
    TPad* pad1 = new TPad("pad1", "", 0.0, 0.32, 1.0, 1.0);
    TPad* pad2 = new TPad("pad2", "", 0.0, 0.0,  1.0, 0.32);
    pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0);
    pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04);
    pad1->SetTicks(1, 1); pad1->SetLogy();
    pad2->SetTopMargin(0.0); pad2->SetBottomMargin(0.32);
    pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04);
    pad2->SetTicks(1, 1); pad2->SetGridy();
    c->cd(); pad1->Draw(); pad2->Draw();

    pad1->cd();
    h_truth_norm->SetLineColor(kBlack);
    h_truth_norm->SetMarkerColor(kBlack);
    h_truth_norm->SetMarkerStyle(20);
    h_truth_norm->SetLineWidth(2);
    style_top_hist(h_truth_norm, "p_{T}^{truth} [GeV]", "Normalized Counts");
    h_truth_norm->Draw("E");
    h_unfold_norm->SetLineColor(kRed + 1);
    h_unfold_norm->SetMarkerColor(kRed + 1);
    h_unfold_norm->SetMarkerStyle(24);
    h_unfold_norm->SetLineWidth(2);
    h_unfold_norm->Draw("E SAME");

    TLegend* leg = new TLegend(0.18, 0.16, 0.48, 0.32);
    SetLegendStyle(leg);
    leg->SetTextSize(0.035);
    leg->AddEntry(h_truth_norm,  "Baseline truth",       "lep");
    leg->AddEntry(h_unfold_norm, "Baseline data unfold", "lep");
    leg->Draw();
    drawText(cent_text(isel), 0.60, 0.73, 1, 18);
    drawText(Form("JES %s", jes_tag), 0.60, 0.66, 1, 18);
    draw_label_block();

    pad2->cd();
    double prior_ymin = 0.0, prior_ymax = 0.0;
    find_hist_range(h_prior_weight, prior_ymin, prior_ymax);
    const double prior_span = std::max(prior_ymax - prior_ymin, 1.0);
    prior_ymin = std::min(0.0, prior_ymin - 0.25 * prior_span);
    prior_ymax += 0.50 * prior_span;
    TH1D* h_frame = make_ratio_frame(h_truth_total,
                                     Form("h_prior_frame_%s_%s", jes_tag, sel_label(isel)),
                                     "p_{T}^{truth} [GeV]", "Unfold/Truth",
                                     prior_ymin, prior_ymax);
    h_frame->Draw();
    h_prior_weight->SetLineColor(kRed + 1);
    h_prior_weight->SetMarkerColor(kRed + 1);
    h_prior_weight->SetMarkerStyle(24);
    h_prior_weight->SetLineWidth(2);
    h_prior_weight->Draw("E SAME");
    if (f_prior_weight) f_prior_weight->Draw("SAME");

    c->SaveAs(Form("%s/c_prior_weight_%s_baseline.pdf", plot_dir.c_str(), sel_label(isel)));
    delete c;
    delete h_frame;
    // ---

    delete h_truth_norm;
    delete h_unfold_norm;
    delete h_prior_weight;
  }

  fprior->Close();
  finit->Close();
  funfold->Close();
  std::cout << "derive_prior_weights_jes: wrote " << Form("baseline_prior_weights_%s_dijet0_ptrecoweight0.root", jes_tag) << std::endl;
}
