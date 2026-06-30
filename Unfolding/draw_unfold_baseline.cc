#include <algorithm>
#include <cctype>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TPad.h"
#include "TParameter.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow.h"

const int kBaselineDrawSelections = nCentBins + 1;
const int kBaselineDrawIter = 1;

namespace
{
  std::string macro_output_dir(const char* subdir)
  {
    return Form("%s/%s", gSystem->DirName(__FILE__), subdir);
  }

  const char* selection_label(const int isel)
  {
    return (isel == 0) ? "all" : Form("cent%d", isel - 1);
  }

  const char* centrality_text(const int isel)
  {
    static const char* labels[kBaselineDrawSelections] = {
      "Centrality 0-100%",
      "Centrality 0-20%",
      "Centrality 20-40%",
      "Centrality 40-60%",
      "Centrality 60-80%"
    };
    return labels[isel];
  }

  std::string sanitize_name(const char* text)
  {
    std::string out = text ? text : "obj";
    for (char& ch : out) {
      if (!(std::isalnum(static_cast<unsigned char>(ch)) || ch == '_')) ch = '_';
    }
    return out;
  }

  void style_top_hist(TH1D* h, const char* xtitle, const char* ytitle)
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

  TH1D* make_ratio_frame(TH1D* href, const char* name, const char* xtitle, const char* ytitle, double ymin, double ymax)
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

  double find_hist_max(TH1D* h)
  {
    if (!h) return 1.0;
    double ymax = 0.0;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      ymax = std::max(ymax, h->GetBinContent(ib));
    }
    return (ymax > 0.0) ? ymax : 1.0;
  }

  TH1D* make_normalized_copy(TH1D* h, const char* name)
  {
    TH1D* out = static_cast<TH1D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    const double integral = out->Integral();
    if (integral > 0.0) out->Scale(1.0 / integral);
    return out;
  }

  void find_hist_range(TH1D* h, double& ymin, double& ymax)
  {
    ymin = 0.0;
    ymax = 0.0;
    if (!h) return;
    bool found = false;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double value = h->GetBinContent(ib);
      if (!std::isfinite(value)) continue;
      if (!found) {
        ymin = value;
        ymax = value;
        found = true;
        continue;
      }
      ymin = std::min(ymin, value);
      ymax = std::max(ymax, value);
    }
    if (!found) {
      ymin = 0.0;
      ymax = 1.0;
    }
  }

  void draw_label_block(const char* cent_text)
  {
    drawText("#bf{#it{sPHENIX}} Internal", 0.60, 0.86, 1, 24);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", 0.60, 0.80, 1, 22);
    drawText(cent_text, 0.60, 0.70, 1, 17);
    drawText("|#eta| < 0.7", 0.60, 0.64, 1, 17);
    drawText("|v_{z}| < 60 cm", 0.60, 0.58, 1, 17);
  }

  double get_positive_minimum(TH2D* h)
  {
    if (!h) return 0.0;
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

  void style_response_axes(TH2D* h)
  {
    if (!h) return;
    h->SetTitle("");
    h->GetXaxis()->SetTitle("p_{T}^{reco, calib} [GeV]");
    h->GetYaxis()->SetTitle("p_{T}^{truth} [GeV]");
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
  }

  bool find_valid_fit_range(TH1D* h, double& xmin, double& xmax)
  {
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

  void draw_mc_ratio_panel(TH1D* h_total, TH1D* h_matched, TH1D* h_ratio, const char* xtitle,
                           const char* ytitle_top, const char* ytitle_ratio, const char* outname,
                           const char* total_label, const char* matched_label,
                           const char* cent_text)
  {
    if (!h_total || !h_matched || !h_ratio) return;

    const std::string safe_name = sanitize_name(outname);
    TCanvas* c = new TCanvas(Form("c_%s", safe_name.c_str()), "", 800, 800);
    TPad* pad1 = new TPad("pad1_mc_baseline", "", 0.0, 0.32, 1.0, 1.0);
    TPad* pad2 = new TPad("pad2_mc_baseline", "", 0.0, 0.0, 1.0, 0.32);
    pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0); pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04); pad1->SetTicks(1, 1); pad1->SetLogy();
    pad2->SetTopMargin(0.0); pad2->SetBottomMargin(0.32); pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04); pad2->SetTicks(1, 1); pad2->SetGridy();
    c->cd(); pad1->Draw(); pad2->Draw();

    pad1->cd();
    TH1D* h_total_draw = static_cast<TH1D*>(h_total->Clone(Form("%s_total_draw", safe_name.c_str())));
    TH1D* h_matched_draw = static_cast<TH1D*>(h_matched->Clone(Form("%s_matched_draw", safe_name.c_str())));
    h_total_draw->SetDirectory(nullptr);
    h_matched_draw->SetDirectory(nullptr);
    h_total_draw->SetLineColor(kBlack);
    h_total_draw->SetMarkerColor(kBlack);
    h_total_draw->SetMarkerStyle(20);
    h_total_draw->SetLineWidth(2);
    h_matched_draw->SetLineColor(kBlue + 1);
    h_matched_draw->SetMarkerColor(kBlue + 1);
    h_matched_draw->SetMarkerStyle(24);
    h_matched_draw->SetLineWidth(2);
    style_top_hist(h_total_draw, xtitle, ytitle_top);
    h_total_draw->GetYaxis()->SetRangeUser(std::max(1e-8, std::min(h_total_draw->GetMinimum(1e-8), h_matched_draw->GetMinimum(1e-8)) * 0.5),
                                           std::max(h_total_draw->GetMaximum(), h_matched_draw->GetMaximum()) * 50.0);
    h_total_draw->Draw("E");
    h_matched_draw->Draw("E SAME");

    TLegend* leg = new TLegend(0.18, 0.16, 0.50, 0.32);
    SetLegendStyle(leg);
    leg->SetTextSize(0.035);
    leg->AddEntry(h_total_draw, total_label, "lep");
    leg->AddEntry(h_matched_draw, matched_label, "lep");
    leg->Draw();
    draw_label_block(cent_text);

    pad2->cd();
    TH1D* h_frame = make_ratio_frame(h_ratio, Form("%s_ratio_frame", safe_name.c_str()), xtitle, ytitle_ratio, 0.0, 1.2);
    h_frame->Draw();
    TH1D* h_ratio_draw = static_cast<TH1D*>(h_ratio->Clone(Form("%s_ratio_draw", safe_name.c_str())));
    h_ratio_draw->SetDirectory(nullptr);
    h_ratio_draw->SetLineColor(kRed + 1);
    h_ratio_draw->SetMarkerColor(kRed + 1);
    h_ratio_draw->SetMarkerStyle(20);
    h_ratio_draw->SetLineWidth(2);
    h_ratio_draw->Draw("E SAME");
    c->SaveAs(outname);
    delete c;
  }

  void draw_response(TH2D* h, const char* outname, const char* cent_text)
  {
    if (!h) return;
    const std::string safe_name = sanitize_name(outname);
    TCanvas* c = new TCanvas(Form("c_%s", safe_name.c_str()), "", 920, 780);
    c->SetTopMargin(0.08);
    c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.14);
    c->SetRightMargin(0.22);
    c->SetTicks(1, 1);
    c->SetLogz();
    style_response_axes(h);
    const double min_positive = get_positive_minimum(h);
    const double max_value = h->GetMaximum();
    if (min_positive > 0.0 && max_value > min_positive) {
      h->SetMinimum(std::max(min_positive * 0.8, 1e-12));
      h->SetMaximum(max_value * 1.05);
    }
    h->Draw("COLZ");
    draw_label_block(cent_text);
    c->SaveAs(outname);
    delete c;
  }

  void draw_closure_panel(TH1D* h_truth, TH1D* h_unfold, const char* outname,
                          const char* unfold_label, const char* cent_text)
  {
    if (!h_truth || !h_unfold) return;
    const std::string safe_name = sanitize_name(outname);
    TCanvas* c = new TCanvas(Form("c_%s", safe_name.c_str()), "", 800, 800);
    TPad* pad1 = new TPad("pad1_closure_baseline", "", 0.0, 0.32, 1.0, 1.0);
    TPad* pad2 = new TPad("pad2_closure_baseline", "", 0.0, 0.0, 1.0, 0.32);
    pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0); pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04); pad1->SetTicks(1, 1); pad1->SetLogy();
    pad2->SetTopMargin(0.0); pad2->SetBottomMargin(0.32); pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04); pad2->SetTicks(1, 1); pad2->SetGridy();
    c->cd(); pad1->Draw(); pad2->Draw();

    pad1->cd();
    TH1D* h_truth_draw = static_cast<TH1D*>(h_truth->Clone(Form("%s_truth_draw", safe_name.c_str())));
    TH1D* h_unfold_draw = static_cast<TH1D*>(h_unfold->Clone(Form("%s_unfold_draw", safe_name.c_str())));
    h_truth_draw->SetDirectory(nullptr);
    h_unfold_draw->SetDirectory(nullptr);
    h_truth_draw->SetLineColor(kBlack);
    h_truth_draw->SetMarkerColor(kBlack);
    h_truth_draw->SetMarkerStyle(20);
    h_truth_draw->SetLineWidth(2);
    h_unfold_draw->SetLineColor(kRed + 1);
    h_unfold_draw->SetMarkerColor(kRed + 1);
    h_unfold_draw->SetMarkerStyle(24);
    h_unfold_draw->SetLineWidth(2);
    style_top_hist(h_truth_draw, "p_{T}^{truth} [GeV]", "Counts");
    h_truth_draw->GetYaxis()->SetRangeUser(std::max(1e-8, std::min(h_truth_draw->GetMinimum(1e-8), h_unfold_draw->GetMinimum(1e-8)) * 0.5),
                                           std::max(h_truth_draw->GetMaximum(), h_unfold_draw->GetMaximum()) * 50.0);
    h_truth_draw->Draw("E");
    h_unfold_draw->Draw("E SAME");

    TLegend* leg = new TLegend(0.18, 0.16, 0.50, 0.32);
    SetLegendStyle(leg);
    leg->SetTextSize(0.035);
    leg->AddEntry(h_truth_draw, "Truth", "lep");
    leg->AddEntry(h_unfold_draw, unfold_label, "lep");
    leg->Draw();
    draw_label_block(cent_text);

    pad2->cd();
    TH1D* h_frame = make_ratio_frame(h_truth, Form("%s_ratio_frame", safe_name.c_str()), "p_{T}^{truth} [GeV]", "Unfold / Truth", 0.7, 1.3);
    h_frame->Draw();
    TH1D* h_ratio = static_cast<TH1D*>(h_unfold->Clone(Form("%s_ratio", safe_name.c_str())));
    h_ratio->SetDirectory(nullptr);
    h_ratio->Divide(h_truth);
    h_ratio->SetLineColor(kRed + 1);
    h_ratio->SetMarkerColor(kRed + 1);
    h_ratio->SetMarkerStyle(24);
    h_ratio->SetLineWidth(2);
    h_ratio->Draw("E SAME");
    c->SaveAs(outname);
    delete c;
  }
}

void draw_unfold_baseline(const bool apply_reco_pt_reweight = false, const bool applyDijetCut = false,
                          const bool applyEmcalFracCut = false,
                          const bool applyEmcalFracCutNoUpper = false,
                          const bool applyTimeShiftCorrection = true)
{
  gStyle->SetOptStat(0);
  const std::string output_dir = macro_output_dir(UnfoldingWorkflow::option_dir("plots_unfolding_baseline", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str());
  gSystem->mkdir(output_dir.c_str(), true);

  TFile* funfold = TFile::Open(UnfoldingWorkflow::option_root("unfolding_baseline", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "READ");
  TFile* finit = TFile::Open(UnfoldingWorkflow::option_root("unfold_iter_baseline", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "READ");
  if (!funfold || funfold->IsZombie() || !finit || finit->IsZombie()) {
    std::cerr << "Failed to open tagged baseline unfolding inputs" << std::endl;
    return;
  }

  TFile* fprior = TFile::Open(UnfoldingWorkflow::option_root("baseline_prior_weights", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "RECREATE");
  if (!fprior || fprior->IsZombie()) {
    std::cerr << "Failed to create tagged baseline prior weights file" << std::endl;
    return;
  }
  TParameter<int>("baseline_prior_iter", kBaselineDrawIter).Write();

  for (int isel = 0; isel < kBaselineDrawSelections; ++isel) {
    const std::string suffix = (isel == 0) ? "" : Form("_cent%d", isel - 1);
    const char* cent_text = centrality_text(isel);

    TH1D* h_purity = static_cast<TH1D*>(funfold->Get(Form("h_purity%s_baseline", suffix.c_str())));
    TH1D* h_efficiency = static_cast<TH1D*>(funfold->Get(Form("h_efficiency%s_baseline", suffix.c_str())));
    TH2D* h_response = static_cast<TH2D*>(funfold->Get(Form("h_response%s_baseline", suffix.c_str())));
    TH1D* h_truth_total = static_cast<TH1D*>(funfold->Get(Form("h_truth_total%s_baseline", suffix.c_str())));
    TH1D* h_truth_matched = static_cast<TH1D*>(funfold->Get(Form("h_truth_matched%s_baseline", suffix.c_str())));
    TH1D* h_reco_total = static_cast<TH1D*>(funfold->Get(Form("h_reco_total%s_baseline", suffix.c_str())));
    TH1D* h_reco_matched = static_cast<TH1D*>(funfold->Get(Form("h_reco_matched%s_baseline", suffix.c_str())));
    TH1D* h_unfold_final = static_cast<TH1D*>(finit->Get(Form("h_data_unfold_final_%s_baseline_iter%d", selection_label(isel), kBaselineDrawIter)));
    TH1D* h_full_unfold_final = static_cast<TH1D*>(finit->Get(Form("h_full_unfold_final_%s_baseline_iter%d", selection_label(isel), kBaselineDrawIter)));
    TH1D* h_truth_half = static_cast<TH1D*>(funfold->Get(Form("h_truth_total_half_test%s_baseline", suffix.c_str())));
    TH1D* h_half_unfold_final = static_cast<TH1D*>(finit->Get(Form("h_half_unfold_final_%s_baseline_iter%d", selection_label(isel), kBaselineDrawIter)));
    if (!h_purity || !h_efficiency || !h_response || !h_truth_total || !h_truth_matched || !h_reco_total || !h_reco_matched || !h_unfold_final) continue;

    draw_mc_ratio_panel(h_reco_total, h_reco_matched, h_purity,
                        "p_{T}^{reco, calib} [GeV]", "Counts", "Matched / All",
                        Form("%s/c_purity_%s_baseline.pdf", output_dir.c_str(), selection_label(isel)),
                        "MC reco all", "MC reco matched", cent_text);
    draw_mc_ratio_panel(h_truth_total, h_truth_matched, h_efficiency,
                        "p_{T}^{truth} [GeV]", "Counts", "Matched / All",
                        Form("%s/c_efficiency_%s_baseline.pdf", output_dir.c_str(), selection_label(isel)),
                        "MC truth all", "MC truth matched", cent_text);
    draw_response(h_response, Form("%s/c_response_%s_baseline.pdf", output_dir.c_str(), selection_label(isel)), cent_text);

    TH1D* h_truth_norm = make_normalized_copy(h_truth_total, Form("h_truth_norm_%s_baseline", selection_label(isel)));
    TH1D* h_unfold_norm = make_normalized_copy(h_unfold_final, Form("h_unfold_norm_%s_baseline", selection_label(isel)));
    TH1D* h_prior_weight = static_cast<TH1D*>(h_unfold_norm->Clone(Form("h_prior_weight_%s", selection_label(isel))));
    h_prior_weight->SetDirectory(nullptr);
    h_prior_weight->Divide(h_truth_norm);
    fprior->cd();
    h_prior_weight->Write();

    TF1* f_prior_weight = nullptr;
    TFitResultPtr prior_fit_result;
    bool prior_fit_done = false;
    double fit_xmin = 0.0;
    double fit_xmax = 0.0;
    const bool use_sigmoid_fit = !apply_reco_pt_reweight &&
                                 (strcmp(selection_label(isel), "all") == 0 ||
                                  strcmp(selection_label(isel), "cent0") == 0 ||
                                  strcmp(selection_label(isel), "cent1") == 0 ||
                                  strcmp(selection_label(isel), "cent2") == 0);
    // cent3 uses lin_gauss (linear + negative gaussian dip) — handles the
    // peripheral bowl-then-rise shape that sigmoid can't and poly2_gaus
    // overfits (chi2/ndf ~9.5 + unusable covariance).
    const bool use_cent3_lin_gauss = !apply_reco_pt_reweight &&
                                     strcmp(selection_label(isel), "cent3") == 0;
    const bool use_cent3_special_fit = false;
    const char* fit_formula = use_sigmoid_fit
                                ? "[0] + [1] / TMath::Power(1.0 + TMath::Exp([3] * (x - [2])), [4])"
                                : (use_cent3_lin_gauss
                                     ? "[0] + [1]*x + [2]*exp(-0.5*((x-[3])/[4])^2)"
                                     : (use_cent3_special_fit
                                          ? "[0] + [1]*x + [2]*x*x + [3]*exp(-0.5*((x-[4])/[5])^2)"
                                          : "pol3"));
    const char* fit_name_sfx = use_sigmoid_fit ? "sigmoid"
                                : (use_cent3_lin_gauss ? "lin_gauss"
                                   : (use_cent3_special_fit ? "poly2_gaus" : "pol3"));
    if (find_valid_fit_range(h_prior_weight, fit_xmin, fit_xmax)) {
      if (use_cent3_special_fit || use_cent3_lin_gauss) {
        fit_xmin = 10.0;
        fit_xmax = 80.0;
      }
      f_prior_weight = new TF1(Form("f_prior_weight_%s_%s", selection_label(isel), fit_name_sfx),
                               fit_formula, fit_xmin, fit_xmax);
      if (use_sigmoid_fit) {
        double first_value = 1.0;
        double last_value = 0.5;
        for (int ib = 1; ib <= h_prior_weight->GetNbinsX(); ++ib) {
          const double value = h_prior_weight->GetBinContent(ib);
          if (!std::isfinite(value) || value <= 0.0) continue;
          first_value = value;
          break;
        }
        for (int ib = h_prior_weight->GetNbinsX(); ib >= 1; --ib) {
          const double value = h_prior_weight->GetBinContent(ib);
          if (!std::isfinite(value) || value <= 0.0) continue;
          last_value = value;
          break;
        }
        const double amplitude = std::max(0.05, first_value - last_value);
        f_prior_weight->SetParameters(last_value, amplitude, 30.0, 0.12, 1.0);
        f_prior_weight->SetParLimits(0, 0.0, 2.0);
        f_prior_weight->SetParLimits(1, 0.0, 2.0);
        f_prior_weight->SetParLimits(2, fit_xmin, fit_xmax);
        f_prior_weight->SetParLimits(3, 1e-3, 1.0);
        f_prior_weight->SetParLimits(4, 0.25, 5.0);
      } else if (use_cent3_lin_gauss) {
        // [0] baseline + [1] linear slope (locked to 0 — prevents high-pT overshoot >1.0) + [2] gauss amplitude (negative = dip) + [3] center + [4] width
        f_prior_weight->SetParameters(1.0, 0.0, -0.30, 45.0, 12.0);
        f_prior_weight->SetParLimits(0, 0.5, 1.5);
        f_prior_weight->FixParameter(1, 0.0);
        f_prior_weight->SetParLimits(2, -0.6, -0.05);
        f_prior_weight->SetParLimits(3, 30.0, 60.0);
        f_prior_weight->SetParLimits(4, 5.0, 25.0);
      } else if (use_cent3_special_fit) {
        f_prior_weight->SetParameters(1.0, 0.0, 0.0, 0.1, 30.0, 10.0);
        f_prior_weight->SetParLimits(5, 1e-3, 100.0);
      }
      f_prior_weight->SetLineColor(kBlue + 1);
      f_prior_weight->SetLineWidth(2);
      // "S" only adds the returned TFitResult (covariance + params); the
      // minimization and the fitted f_prior_weight are unchanged vs "QR0".
      prior_fit_result = h_prior_weight->Fit(f_prior_weight, "QRS0");
      prior_fit_done = true;
    } else {
      f_prior_weight = new TF1(Form("f_prior_weight_%s_%s", selection_label(isel), fit_name_sfx),
                               "1.0", ptbinjet_truth[0], ptbinjet_truth[n_ptbinjet_truth]);
      f_prior_weight->SetLineColor(kBlue + 1);
      f_prior_weight->SetLineWidth(2);
    }
    fprior->cd();
    f_prior_weight->Write();
    // Persist the fit result (covariance + params) so the prior-weight 1-sigma
    // band can be rebuilt downstream. No result for the constant-1.0 fallback.
    if (prior_fit_done && prior_fit_result.Get()) {
      prior_fit_result->Write(Form("fitresult_prior_weight_%s_%s",
                                   selection_label(isel), fit_name_sfx));
    }

    TCanvas* c = new TCanvas(Form("c_prior_%s_baseline", selection_label(isel)), "", 800, 800);
    TPad* pad1 = new TPad("pad1_prior_baseline", "", 0.0, 0.32, 1.0, 1.0);
    TPad* pad2 = new TPad("pad2_prior_baseline", "", 0.0, 0.0, 1.0, 0.32);
    pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0); pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04); pad1->SetTicks(1, 1); pad1->SetLogy();
    pad2->SetTopMargin(0.0); pad2->SetBottomMargin(0.32); pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04); pad2->SetTicks(1, 1); pad2->SetGridy();
    c->cd(); pad1->Draw(); pad2->Draw();

    pad1->cd();
    h_truth_norm->SetLineColor(kBlack);
    h_truth_norm->SetMarkerColor(kBlack);
    h_truth_norm->SetMarkerStyle(20);
    h_truth_norm->SetLineWidth(2);
    style_top_hist(h_truth_norm, "p_{T}^{truth} [GeV]", "Normalized Counts");
    {
      const double top_ymin = h_truth_norm->GetMinimum()*1e-02; 
      const double top_ymax = h_truth_norm->GetMaximum()*1e+02; 
      //h_truth_norm->GetYaxis()->SetRangeUser(top_ymin, top_ymax);
    }
    h_truth_norm->Draw("E");
    h_unfold_norm->SetLineColor(kRed + 1);
    h_unfold_norm->SetMarkerColor(kRed + 1);
    h_unfold_norm->SetMarkerStyle(24);
    h_unfold_norm->SetLineWidth(2);
    h_unfold_norm->Draw("E SAME");

    TLegend* leg = new TLegend(0.18, 0.16, 0.48, 0.32);
    SetLegendStyle(leg);
    leg->SetTextSize(0.035);
    leg->AddEntry(h_truth_norm, "Baseline truth", "lep");
    leg->AddEntry(h_unfold_norm, "Baseline data unfold", "lep");
    leg->Draw();
    draw_label_block(cent_text);

    pad2->cd();
    double prior_ymin = 0.0;
    double prior_ymax = 0.0;
    find_hist_range(h_prior_weight, prior_ymin, prior_ymax);
    const double prior_span = std::max(prior_ymax - prior_ymin, 1.0);
    prior_ymin = std::min(0.0, prior_ymin - 0.25 * prior_span);
    prior_ymax += 0.50 * prior_span;
    TH1D* h_frame = make_ratio_frame(h_truth_total, Form("h_prior_frame_%s_baseline", selection_label(isel)),
                                     "p_{T}^{truth} [GeV]", "Unfold/Truth", prior_ymin, prior_ymax);
    h_frame->Draw();
    h_prior_weight->SetLineColor(kRed + 1);
    h_prior_weight->SetMarkerColor(kRed + 1);
    h_prior_weight->SetMarkerStyle(24);
    h_prior_weight->SetLineWidth(2);
    h_prior_weight->Draw("E SAME");
    if (f_prior_weight) f_prior_weight->Draw("SAME");
    c->SaveAs(Form("%s/c_prior_weight_%s_baseline.pdf", output_dir.c_str(), selection_label(isel)));
    delete c;

    draw_closure_panel(h_truth_total, h_full_unfold_final,
                       Form("%s/c_closure_full_%s_baseline.pdf", output_dir.c_str(), selection_label(isel)),
                       "Full unfold", cent_text);
    draw_closure_panel(h_truth_half, h_half_unfold_final,
                       Form("%s/c_closure_half_%s_baseline.pdf", output_dir.c_str(), selection_label(isel)),
                       "Half unfold", cent_text);
  }

  fprior->Close();
  finit->Close();
  funfold->Close();
}
