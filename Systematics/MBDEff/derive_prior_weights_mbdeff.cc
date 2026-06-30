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

// MBD-efficiency systematic: baseline prior weights.

namespace {
  const int kPriorSelections = nCentBins + 1;
  const int kPriorIter = 1;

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

  struct FitSpec {
    std::string formula;
    std::string name_sfx;
    std::vector<double> init;
    std::vector<std::tuple<int, double, double>> limits;
    double xmin = 10.0;
    double xmax = 80.0;
  };

  // Bounded physical forms — pol3 extrapolates wildly at the high-pT edge
  // (dives or overshoots), so each cell gets a shape-matched function.
  //   sigmoid5   : flat plateau -> drop -> flat floor (monotonic decline)
  //   sigmoid_lin: flat -> sharp rise (for the 60-80% upturn)
  //   lin_minus_gauss_plus_gauss: shallow dip, then broad late recovery
  constexpr const char* kFormSigmoid5   = "([0] + [1]/(1.+exp((x-[2])/[3]))) * (1. + [4]*x)";
  constexpr const char* kFormSigmoidLin = "[0] + [1]/(1.+exp(-(x-[2])/[3])) + [4]*x";
  constexpr const char* kFormLinMinusGaussPlusGauss =
      "[0] + [1]*x - [2]*exp(-0.5*((x-[3])/[4])^2) + [5]*exp(-0.5*((x-[6])/[7])^2)";

  // Per-centrality fit-spec for the dijet0 MBD-efficiency prior weight.
  // Each spec: { formula, name_suffix, init_params, {(idx, low, high), ...} }.
  // all / cent0 / cent1 share one sigmoid5 spec; cent2 its own sigmoid5;
  // cent3 a gentle sigmoid_lin for the 60-80% upturn.
  FitSpec choose_fit_spec(const std::string& sel)
  {
    if (sel == "all" || sel == "cent0" || sel == "cent1")
      return { kFormSigmoid5, "sigmoid5",        // monotonic decline, flat plateau -> drop -> floor
               {0.47, 0.54, 50.0, 6.0, 0.0},
               {{2, 42.0, 60.0}, {3, 2.0, 14.0}} };
    if (sel == "cent2") return { kFormSigmoid5, "sigmoid5",     // flat ~1.0 then decline, floor ~0.78
                                  {0.78, 0.24, 47.0, 6.0, 0.0},
                                  {{2, 38.0, 58.0}, {3, 2.0, 14.0}} };
    if (sel == "cent3") return { kFormLinMinusGaussPlusGauss, "lin_minus_gauss_plus_gauss", // same smooth dip+recovery style as Background/JES-up cent3
                                  {1.00, -0.0012, 0.08, 42.0, 10.0, 0.38, 72.0, 13.0},
                                  {{1, -0.0030, 0.0005}, {2, 0.02, 0.18}, {3, 34.0, 52.0}, {4, 6.0, 18.0},
                                   {5, 0.10, 0.55}, {6, 64.0, 78.0}, {7, 9.0, 20.0}} };
    // Fallback (should not be reached for dijet0 MBDEff)
    return { "pol3", "pol3", {}, {} };
  }
}

void derive_prior_weights_mbdeff(bool applyDijetCut = false)
{
  const int dijet_num = applyDijetCut ? 1 : 0;
  TFile* funfold = TFile::Open(Form("unfolding_baseline_mbdeff_dijet%d_ptrecoweight0.root", dijet_num), "READ");
  TFile* finit   = TFile::Open(Form("unfold_iter_baseline_mbdeff_dijet%d_ptrecoweight0.root", dijet_num), "READ");
  if (!funfold || funfold->IsZombie() || !finit || finit->IsZombie()) {
    std::cerr << "derive_prior_weights_mbdeff: failed to open inputs" << std::endl;
    return;
  }

  TFile* fprior = TFile::Open(Form("baseline_prior_weights_mbdeff_dijet%d_ptrecoweight0.root", dijet_num), "RECREATE");
  if (!fprior || fprior->IsZombie()) {
    std::cerr << "derive_prior_weights_mbdeff: failed to create output" << std::endl;
    return;
  }
  TParameter<int>("baseline_prior_iter", kPriorIter).Write();

  const std::string plot_dir = Form("plots_prior_weights_mbdeff_dijet%d_ptrecoweight0", dijet_num);
  gSystem->mkdir(plot_dir.c_str(), true);

  for (int isel = 0; isel < kPriorSelections; ++isel) {
    const std::string suffix = sel_suffix(isel);

    TH1D* h_truth_total = static_cast<TH1D*>(funfold->Get(Form("h_truth_total%s_baseline", suffix.c_str())));
    TH1D* h_unfold_final = static_cast<TH1D*>(finit->Get(Form("h_data_unfold_final_%s_baseline_iter%d", sel_label(isel), kPriorIter)));

    if (!h_truth_total || !h_unfold_final) {
      std::cerr << "derive_prior_weights_mbdeff: missing hists for " << sel_label(isel) << std::endl;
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
    const FitSpec spec = choose_fit_spec(sel_label(isel));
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
    TCanvas* c = new TCanvas(Form("c_prior_mbdeff_%s", sel_label(isel)), "", 800, 800);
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
    drawText("MBD eff. alt fit", 0.60, 0.66, 1, 18);
    draw_label_block();

    pad2->cd();
    double prior_ymin = 0.0, prior_ymax = 0.0;
    find_hist_range(h_prior_weight, prior_ymin, prior_ymax);
    const double prior_span = std::max(prior_ymax - prior_ymin, 1.0);
    prior_ymin = std::min(0.0, prior_ymin - 0.25 * prior_span);
    prior_ymax += 0.50 * prior_span;
    TH1D* h_frame = make_ratio_frame(h_truth_total,
                                     Form("h_prior_frame_mbdeff_%s", sel_label(isel)),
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
  std::cout << "derive_prior_weights_mbdeff: wrote "
            << Form("baseline_prior_weights_mbdeff_dijet%d_ptrecoweight0.root", dijet_num) << std::endl;
}
