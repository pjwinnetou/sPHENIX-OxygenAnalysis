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
  const int kJERPriorSelections = nCentBins + 1;
  const int kJERPriorIter = 1;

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
  // Per-(jer_tag × dijet × cent) fit-spec dispatch.
  // To change the formula / init / bounds for a single plot, edit ONLY its branch.
  // Each spec is: { formula, name_suffix, init_params, {(idx, low, high), ...} }.
  // Defaults: fit range [10, 80].
  // ============================================================================
  struct FitSpec {
    std::string formula;
    std::string name_sfx;
    std::vector<double> init;
    std::vector<std::tuple<int, double, double>> limits;
    double xmin = 10.0;
    double xmax = 80.0;
  };

  // Form constants
  constexpr const char* kFormSigmoidPow = "[0] + [1] / TMath::Power(1.0 + TMath::Exp([3] * (x - [2])), [4])";
  constexpr const char* kFormPoly2Gaus  = "[0] + [1]*x + [2]*x*x + [3]*exp(-0.5*((x-[4])/[5])^2)";
  constexpr const char* kFormLinGauss   = "[0] + [1]*x + [2]*exp(-0.5*((x-[3])/[4])^2)";
  // Baseline 1.0 + small positive Gauss bump (low-pT) + negative Gauss dip (mid-pT); high-pT returns to 1.0.
  // Same form used for nominal BG cent3.
  constexpr const char* kFormFlatPlusTwoGauss = "1.0 + [0]*exp(-0.5*((x-[1])/[2])*((x-[1])/[2])) + [3]*exp(-0.5*((x-[4])/[5])*((x-[4])/[5]))";

  FitSpec choose_fit_spec_jer(const char* jer_tag, bool is_dijet1, const std::string& sel,
                              TH1D* hpw)
  {
    const bool is_jer_up = (strcmp(jer_tag, "jer_up") == 0);
    (void)is_jer_up;  // currently no per-tag specialization; kept for future overrides

    // data-driven seeds
    double first_value = 1.0, last_value = 0.5;
    if (hpw) {
      for (int ib = 1; ib <= hpw->GetNbinsX(); ++ib) {
        const double v = hpw->GetBinContent(ib);
        if (std::isfinite(v) && v > 0.0) { first_value = v; break; }
      }
      for (int ib = hpw->GetNbinsX(); ib >= 1; --ib) {
        const double v = hpw->GetBinContent(ib);
        if (std::isfinite(v) && v > 0.0) { last_value = v; break; }
      }
    }
    const double amplitude = std::max(0.05, first_value - last_value);

    // Default sigmoid-power spec used by all/cent0/cent1/cent2 in current behavior.
    auto spec_sigmoid_pow = [&]() -> FitSpec {
      return { kFormSigmoidPow, "sigmoid",
               {last_value, amplitude, 30.0, 0.12, 1.0},
               {{0, 0.0, 2.0},
                {1, 0.0, 2.0},
                {2, 10.0, 80.0},
                {3, 1e-3, 1.0},
                {4, 0.25, 5.0}} };
    };
    auto spec_poly2_gaus = []() -> FitSpec {
      return { kFormPoly2Gaus, "poly2_gaus",
               {1.0, 0.0, 0.0, 0.1, 30.0, 10.0},
               {{5, 1e-3, 100.0}} };
    };
    // cent3: match nominal draw_unfold_baseline.cc lin_gauss spec
    // (linear baseline + negative-Gaussian dip; range [10,80]).
    auto spec_cent3_nominal_lin_gauss = []() -> FitSpec {
      return { kFormLinGauss, "lin_gauss",
               {1.0, 0.005, -0.30, 45.0, 12.0},
               {{0, 0.5, 1.5},
                {1, 0.0, 0.02},
                {2, -0.6, -0.05},
                {3, 30.0, 60.0},
                {4, 5.0, 25.0}} };
    };

    // ============ jer_up dijet0 ============
    if (is_jer_up && !is_dijet1) {
      if (sel == "all")   return spec_sigmoid_pow();
      if (sel == "cent0") return spec_sigmoid_pow();
      if (sel == "cent1") return spec_sigmoid_pow();
      if (sel == "cent2") return spec_sigmoid_pow();
      if (sel == "cent3") return { kFormSigmoidPow, "sigmoid",  // plateau ~1.0 then decline to floor ~0.65; no upward extrapolation
                                    {0.65, 0.35, 30.0, 0.12, 1.0},
                                    {{0, 0.50, 0.85}, {1, 0.10, 0.60}, {2, 22.0, 45.0},
                                     {3, 0.02, 1.0}, {4, 0.25, 5.0}} };
    }

    // ============ jer_up dijet1 ============
    if (is_jer_up && is_dijet1) {
      if (sel == "all")   return { kFormSigmoidPow, "sigmoid",  // hump-then-strong-fall: low floor + slow transition so tail descends to 0.47
                                    {0.35, 0.70, 52.0, 0.08, 1.0},
                                    {{0, 0.15, 0.50}, {1, 0.0, 2.0}, {2, 40.0, 70.0},
                                     {3, 0.02, 1.0}, {4, 0.25, 5.0}} };
      if (sel == "cent0") return spec_sigmoid_pow();
      if (sel == "cent1") return spec_sigmoid_pow();
      if (sel == "cent2") return { kFormLinGauss, "lin_gauss",  // hump-then-fall: declining linear baseline + Gaussian bump
                                    {1.074, -0.0057, 0.16, 27.0, 9.0},
                                    {{4, 5.0, 25.0}} };
      if (sel == "cent3") return spec_cent3_nominal_lin_gauss();
    }

    // ============ jer_down dijet0 ============
    if (!is_jer_up && !is_dijet1) {
      if (sel == "all")   return spec_sigmoid_pow();
      if (sel == "cent0") return spec_sigmoid_pow();
      if (sel == "cent1") return spec_sigmoid_pow();
      if (sel == "cent2") return spec_sigmoid_pow();
      if (sel == "cent3") return { kFormFlatPlusTwoGauss, "two_gauss",  // baseline=1.0 + small bump (~22) + dip (~47); high pT returns to 1.0
                                    {0.04, 22.0, 6.0, -0.22, 47.0, 10.0},
                                    {{0, 0.01, 0.12}, {1, 18.0, 28.0}, {2, 3.0, 10.0},
                                     {3, -0.35, -0.10}, {4, 40.0, 52.0}, {5, 6.0, 14.0}} };
    }

    // ============ jer_down dijet1 ============
    if (!is_jer_up && is_dijet1) {
      if (sel == "all")   return spec_sigmoid_pow();
      if (sel == "cent0") return { kFormSigmoidPow, "sigmoid",  // flat-then-fall: low floor + slow transition so tail descends to 0.55
                                    {0.40, 0.60, 60.0, 0.08, 1.0},
                                    {{0, 0.15, 0.55}, {1, 0.0, 2.0}, {2, 45.0, 70.0},
                                     {3, 0.02, 1.0}, {4, 0.25, 5.0}} };
      if (sel == "cent1") return { kFormLinGauss, "lin_gauss",  // hump-then-steep-fall: declining linear baseline + Gaussian bump
                                    {1.13, -0.010, 0.28, 33.0, 10.0},
                                    {{4, 5.0, 25.0}} };
      if (sel == "cent2") return { kFormLinGauss, "lin_gauss",  // hump-then-fall: declining linear baseline + Gaussian bump
                                    {0.97, -0.0016, 0.19, 33.0, 10.0},
                                    {{4, 5.0, 25.0}} };
      if (sel == "cent3") return spec_cent3_nominal_lin_gauss();
    }

    return { "pol3", "pol3", {}, {} };
  }
}

void derive_prior_weights_jer(const char* jer_tag,
                              bool applyDijetCut = false)
{
  const int dijet_num = applyDijetCut ? 1 : 0;
  TFile* funfold = TFile::Open(Form("unfolding_baseline_%s_dijet%d_ptrecoweight0.root", jer_tag, dijet_num), "READ");
  TFile* finit   = TFile::Open(Form("unfold_iter_baseline_%s_dijet%d_ptrecoweight0.root", jer_tag, dijet_num), "READ");
  if (!funfold || funfold->IsZombie() || !finit || finit->IsZombie()) {
    std::cerr << "derive_prior_weights_jer: failed to open inputs for " << jer_tag << std::endl;
    return;
  }

  TFile* fprior = TFile::Open(Form("baseline_prior_weights_%s_dijet%d_ptrecoweight0.root", jer_tag, dijet_num), "RECREATE");
  if (!fprior || fprior->IsZombie()) {
    std::cerr << "derive_prior_weights_jer: failed to create output" << std::endl;
    return;
  }
  TParameter<int>("baseline_prior_iter", kJERPriorIter).Write();

  const std::string plot_dir = Form("plots_prior_weights_%s_dijet%d_ptrecoweight0", jer_tag, dijet_num);
  gSystem->mkdir(plot_dir.c_str(), true);

  for (int isel = 0; isel < kJERPriorSelections; ++isel) {
    const std::string suffix = sel_suffix(isel);

    TH1D* h_truth_total = static_cast<TH1D*>(funfold->Get(Form("h_truth_total%s_baseline", suffix.c_str())));
    TH1D* h_unfold_final = static_cast<TH1D*>(finit->Get(Form("h_data_unfold_final_%s_baseline_iter%d", sel_label(isel), kJERPriorIter)));

    if (!h_truth_total || !h_unfold_final) {
      std::cerr << "derive_prior_weights_jer: missing hists for " << sel_label(isel) << std::endl;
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
    const FitSpec spec = choose_fit_spec_jer(jer_tag, applyDijetCut, sel_label(isel), h_prior_weight);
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
    TCanvas* c = new TCanvas(Form("c_prior_%s_%s", jer_tag, sel_label(isel)), "", 800, 800);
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
    drawText(Form("JER %s", jer_tag), 0.60, 0.66, 1, 18);
    draw_label_block();

    pad2->cd();
    double prior_ymin = 0.0, prior_ymax = 0.0;
    find_hist_range(h_prior_weight, prior_ymin, prior_ymax);
    const double prior_span = std::max(prior_ymax - prior_ymin, 1.0);
    prior_ymin = std::min(0.0, prior_ymin - 0.25 * prior_span);
    prior_ymax += 0.50 * prior_span;
    TH1D* h_frame = make_ratio_frame(h_truth_total,
                                     Form("h_prior_frame_%s_%s", jer_tag, sel_label(isel)),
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
  std::cout << "derive_prior_weights_jer: wrote " << Form("baseline_prior_weights_%s_dijet0_ptrecoweight0.root", jer_tag) << std::endl;
}
