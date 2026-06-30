#include <algorithm>
#include <cmath>
#include <iostream>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TPad.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "pp_unfolding_utils_unsub.h"

namespace
{
using namespace PPUnfoldingUnsub;

bool find_valid_fit_range(TH1D* h, double& xmin, double& xmax)
{
  xmin = 0.0;
  xmax = 0.0;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
    const double value = h->GetBinContent(ib);
    if (!std::isfinite(value) || value <= 0.0) continue;
    xmin = h->GetXaxis()->GetBinLowEdge(ib);
    break;
  }
  for (int ib = h->GetNbinsX(); ib >= 1; --ib) {
    const double value = h->GetBinContent(ib);
    if (!std::isfinite(value) || value <= 0.0) continue;
    xmax = h->GetXaxis()->GetBinUpEdge(ib);
    break;
  }
  return xmax > xmin;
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
  h->SetTitle("");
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

void draw_label_block()
{
  drawText("#bf{#it{sPHENIX}} Internal", 0.60, 0.86, 1, 24);
  drawText("p+p #sqrt{#it{s}} = 200 GeV (unsub)", 0.60, 0.80, 1, 22);
  drawText("|#eta| < 0.7", 0.60, 0.70, 1, 17);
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

void draw_mc_ratio_panel(TH1D* hall, TH1D* hmatched, TH1D* hratio,
                         const char* xtitle, const char* top_ytitle, const char* ratio_ytitle,
                         const char* outname, const char* leg_all, const char* leg_matched)
{
  TCanvas* c = new TCanvas("c_tmp_pp_unsub_ratio", "", 800, 800);
  TPad* pad1 = new TPad("pad1_tmp_pp_unsub_ratio", "", 0.0, 0.32, 1.0, 1.0);
  TPad* pad2 = new TPad("pad2_tmp_pp_unsub_ratio", "", 0.0, 0.0, 1.0, 0.32);
  pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0); pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04); pad1->SetTicks(1, 1); pad1->SetLogy();
  pad2->SetTopMargin(0.0); pad2->SetBottomMargin(0.32); pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04); pad2->SetTicks(1, 1); pad2->SetGridy();
  c->cd(); pad1->Draw(); pad2->Draw();

  TH1D* h_all = static_cast<TH1D*>(hall->Clone("h_all_draw"));
  TH1D* h_mat = static_cast<TH1D*>(hmatched->Clone("h_mat_draw"));
  TH1D* h_rat = static_cast<TH1D*>(hratio->Clone("h_rat_draw"));
  h_all->SetDirectory(nullptr); h_mat->SetDirectory(nullptr); h_rat->SetDirectory(nullptr);
  h_all->SetLineColor(kBlack); h_all->SetMarkerColor(kBlack); h_all->SetMarkerStyle(20); h_all->SetLineWidth(2);
  h_mat->SetLineColor(kRed + 1); h_mat->SetMarkerColor(kRed + 1); h_mat->SetMarkerStyle(24); h_mat->SetLineWidth(2);
  h_rat->SetLineColor(kBlue + 1); h_rat->SetMarkerColor(kBlue + 1); h_rat->SetMarkerStyle(20); h_rat->SetLineWidth(2);

  pad1->cd();
  style_top_hist(h_all, xtitle, top_ytitle);
  h_all->GetYaxis()->SetRangeUser(find_positive_minimum(h_all) * 0.5, std::max(h_all->GetMaximum(), h_mat->GetMaximum()) * 50.0);
  h_all->Draw("EP");
  h_mat->Draw("EP SAME");
  TLegend* leg = new TLegend(0.18, 0.16, 0.50, 0.32);
  SetLegendStyle(leg);
  leg->SetTextSize(0.035);
  leg->AddEntry(h_all, leg_all, "lep");
  leg->AddEntry(h_mat, leg_matched, "lep");
  leg->Draw();
  draw_label_block();

  pad2->cd();
  TH1D* h_frame = make_ratio_frame(h_rat, "h_ratio_frame_pp_unsub", xtitle, ratio_ytitle, 0.0, 1.2);
  h_frame->Draw();
  h_rat->SetTitle("");
  h_rat->Draw("EP SAME");
  TLine* line = new TLine(h_rat->GetXaxis()->GetXmin(), 1.0, h_rat->GetXaxis()->GetXmax(), 1.0);
  line->SetLineStyle(2);
  line->Draw("SAME");

  c->SaveAs(outname);
  delete h_frame;
  delete line;
  delete leg;
  delete h_all;
  delete h_mat;
  delete h_rat;
  delete pad1;
  delete pad2;
  delete c;
}

void draw_closure_panel(TH1D* h_truth, TH1D* h_unfold, const char* outname, const char* unfold_label)
{
  if (!h_truth || !h_unfold) return;

  TCanvas* c = new TCanvas("c_tmp_pp_unsub_baseline_closure", "", 800, 800);
  TPad* pad1 = new TPad("pad1_tmp_pp_unsub_baseline_closure", "", 0.0, 0.32, 1.0, 1.0);
  TPad* pad2 = new TPad("pad2_tmp_pp_unsub_baseline_closure", "", 0.0, 0.0, 1.0, 0.32);
  pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0); pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04); pad1->SetTicks(1, 1); pad1->SetLogy();
  pad2->SetTopMargin(0.0); pad2->SetBottomMargin(0.32); pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04); pad2->SetTicks(1, 1); pad2->SetGridy();
  c->cd(); pad1->Draw(); pad2->Draw();

  pad1->cd();
  TH1D* h_truth_draw = static_cast<TH1D*>(h_truth->Clone("h_truth_draw_pp_unsub_baseline"));
  TH1D* h_unfold_draw = static_cast<TH1D*>(h_unfold->Clone("h_unfold_draw_pp_unsub_baseline"));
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
  draw_label_block();

  pad2->cd();
  TH1D* h_frame = make_ratio_frame(h_truth, "h_ratio_frame_pp_unsub_baseline_closure",
                                   "p_{T}^{truth} [GeV]", "Unfold / Truth", 0.7, 1.3);
  h_frame->Draw();
  TH1D* h_ratio = static_cast<TH1D*>(h_unfold->Clone("h_ratio_pp_unsub_baseline_closure"));
  h_ratio->SetDirectory(nullptr);
  h_ratio->Divide(h_truth);
  h_ratio->SetLineColor(kRed + 1);
  h_ratio->SetMarkerColor(kRed + 1);
  h_ratio->SetMarkerStyle(24);
  h_ratio->SetLineWidth(2);
  h_ratio->Draw("E SAME");
  c->SaveAs(outname);

  delete h_ratio;
  delete h_frame;
  delete leg;
  delete h_truth_draw;
  delete h_unfold_draw;
  delete pad1;
  delete pad2;
  delete c;
}
}

void draw_unfold_baseline_pp_unsub()
{
  gStyle->SetOptStat(0);
  gSystem->mkdir("plots_baseline_pp_unsub", true);

  TFile* funfold = TFile::Open(baseline_output_path(), "READ");
  TFile* finit = TFile::Open(baseline_iter_output_path(), "READ");
  if (!funfold || funfold->IsZombie() || !finit || finit->IsZombie()) {
    std::cerr << "Failed to open baseline pp_unsub inputs" << std::endl;
    return;
  }

  TH1D* h_purity = static_cast<TH1D*>(funfold->Get("h_purity"));
  TH1D* h_efficiency = static_cast<TH1D*>(funfold->Get("h_efficiency"));
  TH2D* h_response = static_cast<TH2D*>(funfold->Get("h_response"));
  TH1D* h_truth_total = static_cast<TH1D*>(funfold->Get("h_truth_total"));
  TH1D* h_truth_matched = static_cast<TH1D*>(funfold->Get("h_truth_matched"));
  TH1D* h_reco_total = static_cast<TH1D*>(funfold->Get("h_reco_total"));
  TH1D* h_reco_matched = static_cast<TH1D*>(funfold->Get("h_reco_matched"));
  TH1D* h_unfold_iter1_effcorr = static_cast<TH1D*>(finit->Get("h_data_unfold_final_pp_unsub_baseline_iter1"));
  TH1D* h_full_unfold_iter1_effcorr = static_cast<TH1D*>(finit->Get("h_full_unfold_final_pp_unsub_baseline_iter1"));
  TH1D* h_truth_half = static_cast<TH1D*>(funfold->Get("h_truth_total_half_test"));
  TH1D* h_half_unfold_iter1_effcorr = static_cast<TH1D*>(finit->Get("h_half_unfold_final_pp_unsub_baseline_iter1"));
  if (!h_purity || !h_efficiency || !h_response || !h_truth_total || !h_truth_matched || !h_reco_total || !h_reco_matched ||
      !h_unfold_iter1_effcorr || !h_full_unfold_iter1_effcorr || !h_truth_half || !h_half_unfold_iter1_effcorr) {
    std::cerr << "Missing required baseline pp_unsub inputs" << std::endl;
    funfold->Close();
    finit->Close();
    return;
  }

  draw_mc_ratio_panel(h_reco_total, h_reco_matched, h_purity,
                      "p_{T}^{reco, calib} [GeV]", "Counts", "Matched / All",
                      "plots_baseline_pp_unsub/c_purity_pp_unsub_baseline.pdf", "Reco all", "Reco matched");
  draw_mc_ratio_panel(h_truth_total, h_truth_matched, h_efficiency,
                      "p_{T}^{truth} [GeV]", "Counts", "Matched / All",
                      "plots_baseline_pp_unsub/c_efficiency_pp_unsub_baseline.pdf", "Truth all", "Truth matched");

  TCanvas* cresp = new TCanvas("c_response_pp_unsub_baseline", "", 920, 780);
  cresp->SetTopMargin(0.08);
  cresp->SetBottomMargin(0.13);
  cresp->SetLeftMargin(0.14);
  cresp->SetRightMargin(0.22);
  cresp->SetTicks(1, 1);
  cresp->SetLogz();
  style_response_axes(h_response);
  const double min_positive = get_positive_minimum(h_response);
  const double max_value = h_response->GetMaximum();
  if (min_positive > 0.0 && max_value > min_positive) {
    h_response->SetMinimum(std::max(min_positive * 0.8, 1e-12));
    h_response->SetMaximum(max_value * 1.05);
  }
  h_response->Draw("COLZ");
  draw_label_block();
  cresp->SaveAs("plots_baseline_pp_unsub/c_response_pp_unsub_baseline.pdf");
  delete cresp;

  TH1D* h_truth_norm = make_normalized_copy(h_truth_total, "h_truth_total_norm");
  TH1D* h_unfold_norm = make_normalized_copy(h_unfold_iter1_effcorr, "h_unfold_iter1_effcorr_norm");
  TH1D* h_prior_weight = static_cast<TH1D*>(h_unfold_norm->Clone("h_prior_weight"));
  h_prior_weight->SetDirectory(nullptr);
  h_prior_weight->Divide(h_truth_norm);

  double fit_xmin = 0.0;
  double fit_xmax = 0.0;
  TF1* f_prior_weight = nullptr;
  TFitResultPtr fit_result;
  if (find_valid_fit_range(h_prior_weight, fit_xmin, fit_xmax)) {
    double first_value = 1.0;
    double mid_value = 0.8;
    double tail_value = 0.9;
    for (int ib = 1; ib <= h_prior_weight->GetNbinsX(); ++ib) {
      const double value = h_prior_weight->GetBinContent(ib);
      if (!std::isfinite(value) || value <= 0.0) continue;
      first_value = value;
      break;
    }
    for (int ib = 1; ib <= h_prior_weight->GetNbinsX(); ++ib) {
      const double value = h_prior_weight->GetBinContent(ib);
      if (!std::isfinite(value) || value <= 0.0) continue;
      if (h_prior_weight->GetBinCenter(ib) >= 30.0 && h_prior_weight->GetBinCenter(ib) <= 45.0) {
        mid_value = value;
      }
      if (h_prior_weight->GetBinCenter(ib) >= 60.0) {
        tail_value = value;
        break;
      }
    }
    f_prior_weight = new TF1("f_prior_weight_pp_sigmoid",
                             "[0]+[1]/(1.0+TMath::Exp((x-[2])/[3]))+[4]*exp(-0.5*((x-[5])/[6])^2)",
                             fit_xmin, fit_xmax);
    f_prior_weight->SetParameters(0.75, 0.25, 35.0, 5.0, 0.2, 73.0, 7.0);
    f_prior_weight->SetParLimits(0, 0.0, 2.0);
    f_prior_weight->SetParLimits(1, 0.0, 2.0);
    f_prior_weight->SetParLimits(2, fit_xmin, fit_xmax);
    f_prior_weight->SetParLimits(3, 1.0, 30.0);
    f_prior_weight->SetParLimits(4, 0.0, 2.0);
    f_prior_weight->SetParLimits(5, 45.0, 90.0);
    f_prior_weight->SetParLimits(6, 1.0, 30.0);
    fit_result = h_prior_weight->Fit(f_prior_weight, "QRS0");
  } else {
    f_prior_weight = new TF1("f_prior_weight_pp_sigmoid", "1.0", ptbinjet_truth[0], ptbinjet_truth[n_ptbinjet_truth]);
  }

  TFile* fprior = TFile::Open(prior_output_path(), "RECREATE");
  h_unfold_iter1_effcorr->Write();
  h_full_unfold_iter1_effcorr->Write();
  h_half_unfold_iter1_effcorr->Write();
  h_truth_norm->Write();
  h_truth_half->Write();
  h_unfold_norm->Write();
  h_prior_weight->Write();
  f_prior_weight->Write();
  if (fit_result.Get()) fit_result->Write("fitresult_prior_weight_pp_sigmoid");
  fprior->Close();

  TCanvas* cprior = new TCanvas("c_prior_pp_unsub_baseline", "", 800, 800);
  TPad* pad1 = new TPad("pad1_prior_pp_unsub", "", 0.0, 0.32, 1.0, 1.0);
  TPad* pad2 = new TPad("pad2_prior_pp_unsub", "", 0.0, 0.0, 1.0, 0.32);
  pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0); pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04); pad1->SetTicks(1, 1); pad1->SetLogy();
  pad2->SetTopMargin(0.0); pad2->SetBottomMargin(0.32); pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04); pad2->SetTicks(1, 1); pad2->SetGridy();
  cprior->cd(); pad1->Draw(); pad2->Draw();

  pad1->cd();
  h_truth_norm->SetLineColor(kBlack);
  h_truth_norm->SetMarkerColor(kBlack);
  h_truth_norm->SetMarkerStyle(20);
  h_truth_norm->SetLineWidth(2);
  h_unfold_norm->SetLineColor(kRed + 1);
  h_unfold_norm->SetMarkerColor(kRed + 1);
  h_unfold_norm->SetMarkerStyle(24);
  h_unfold_norm->SetLineWidth(2);
  style_top_hist(h_truth_norm, "p_{T}^{truth} [GeV]", "Normalized counts");
  h_truth_norm->GetYaxis()->SetRangeUser(find_positive_minimum(h_truth_norm) * 0.5, std::max(h_truth_norm->GetMaximum(), h_unfold_norm->GetMaximum()) * 50.0);
  h_truth_norm->Draw("EP");
  h_unfold_norm->Draw("EP SAME");
  TLegend* leg = new TLegend(0.18, 0.16, 0.48, 0.32);
  SetLegendStyle(leg);
  leg->SetTextSize(0.035);
  leg->AddEntry(h_truth_norm, "Baseline truth", "lep");
  leg->AddEntry(h_unfold_norm, "Baseline data unfold", "lep");
  leg->Draw();
  draw_label_block();

  pad2->cd();
  double prior_ymin = 0.0;
  double prior_ymax = 0.0;
  find_hist_range(h_prior_weight, prior_ymin, prior_ymax);
  const double prior_span = std::max(prior_ymax - prior_ymin, 1.0);
  prior_ymin = std::min(0.0, prior_ymin - 0.25 * prior_span);
  prior_ymax += 0.50 * prior_span;
  h_prior_weight->SetLineColor(kRed + 1);
  h_prior_weight->SetMarkerColor(kRed + 1);
  h_prior_weight->SetMarkerStyle(24);
  h_prior_weight->SetLineWidth(2);
  TH1D* h_prior_frame = make_ratio_frame(h_truth_total, "h_prior_frame_pp_unsub_baseline", "p_{T}^{truth} [GeV]", "Unfold/Truth", prior_ymin, prior_ymax);
  h_prior_frame->Draw();
  h_prior_weight->SetTitle("");
  h_prior_weight->Draw("EP SAME");
  f_prior_weight->SetLineColor(kBlue + 1);
  f_prior_weight->SetLineWidth(2);
  f_prior_weight->Draw("SAME");
  cprior->SaveAs("plots_baseline_pp_unsub/c_prior_weight_pp_unsub_baseline.pdf");

  delete h_prior_frame;
  delete leg;
  delete pad1;
  delete pad2;
  delete cprior;

  draw_closure_panel(h_truth_total, h_full_unfold_iter1_effcorr,
                     "plots_baseline_pp_unsub/c_closure_full_pp_unsub_baseline.pdf",
                     "Full unfold");
  draw_closure_panel(h_truth_half, h_half_unfold_iter1_effcorr,
                     "plots_baseline_pp_unsub/c_closure_half_pp_unsub_baseline.pdf",
                     "Half unfold");

  delete h_truth_norm;
  delete h_unfold_norm;
  delete h_prior_weight;
  delete f_prior_weight;
  finit->Close();
  funfold->Close();
}
