#include <algorithm>
#include <cctype>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TPad.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "../Headers/basicplotutils.h"
#include "unfold_iter_metric_utils.h"
#include "unfolding_workflow.h"

const int kNominalDrawSelections = nCentBins + 1;
const int kNominalDrawIter = 5;

namespace
{
  const int kIterColors[kNominalDrawIter] = {kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7};
  const int kIterMarkers[kNominalDrawIter] = {21, 22, 23, 24, 25};

  std::string macro_output_dir(const char* subdir)
  {
    return Form("%s/%s", gSystem->DirName(__FILE__), subdir);
  }

  std::string sanitize_name(const char* text)
  {
    std::string out = text ? text : "obj";
    for (char& ch : out) {
      if (!(std::isalnum(static_cast<unsigned char>(ch)) || ch == '_')) ch = '_';
    }
    return out;
  }

  const char* centrality_text(const int isel)
  {
    static const char* labels[kNominalDrawSelections] = {
      "Centrality 0-100%",
      "Centrality 0-20%",
      "Centrality 20-40%",
      "Centrality 40-60%",
      "Centrality 60-80%"
    };
    return labels[isel];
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

  TH1D* make_normalized_copy(TH1D* h, const char* name)
  {
    TH1D* out = static_cast<TH1D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    const double integral = out->Integral();
    if (integral > 0.0) out->Scale(1.0 / integral);
    return out;
  }

  void draw_label_block(const char* cent_text)
  {
    drawText("#bf{#it{sPHENIX}} Internal", 0.60, 0.86, 1, 24);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", 0.60, 0.80, 1, 22);
    drawText("Nominal prior-weighted response", 0.60, 0.74, 1, 17);
    drawText(cent_text, 0.60, 0.68, 1, 17);
    drawText("|#eta| < 0.7", 0.60, 0.61, 1, 17);
    drawText("|v_{z}| < 60 cm", 0.60, 0.54, 1, 17);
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
    h->GetXaxis()->SetTitle("p_{T}^{reco} [GeV]");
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

  void draw_mc_ratio_panel(TH1D* h_total, TH1D* h_matched, TH1D* h_ratio, const char* xtitle,
                           const char* ytitle_top, const char* ytitle_ratio, const char* outname,
                           const char* total_label, const char* matched_label,
                           const char* cent_text)
  {
    if (!h_total || !h_matched || !h_ratio) return;

    const std::string out_path(outname);
    const std::string safe_name = sanitize_name(outname);
    TCanvas* c = new TCanvas(Form("c_%s", safe_name.c_str()), "", 800, 800);
    TPad* pad1 = new TPad("pad1_mc_nominal", "", 0.0, 0.32, 1.0, 1.0);
    TPad* pad2 = new TPad("pad2_mc_nominal", "", 0.0, 0.0, 1.0, 0.32);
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
    c->SaveAs(out_path.c_str());
    delete c;
  }

  void draw_response(TH2D* h, const char* outname, const char* cent_text)
  {
    if (!h) return;
    const std::string out_path(outname);
    const std::string safe_name = sanitize_name(outname);
    TCanvas* c = new TCanvas(Form("c_%s", safe_name.c_str()), "", 920, 780);
    c->SetTopMargin(0.09);
    c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.12);
    c->SetRightMargin(0.15);
    c->SetTicks(1, 1);
    c->SetLogz();

    // Drawing-only normalization: clone so the source histogram (and any
    // downstream consumer of fnom) is untouched.
    TH2D* h_draw = static_cast<TH2D*>(h->Clone(Form("%s_normdraw", safe_name.c_str())));
    h_draw->SetDirectory(nullptr);
    const double total = h_draw->Integral();
    if (total > 0.0) h_draw->Scale(1.0 / total);

    style_response_axes(h_draw);
    h_draw->GetZaxis()->SetTitle("");
    h_draw->GetYaxis()->SetTitleOffset(1.05);
    h_draw->GetXaxis()->SetTitleOffset(1.10);
    h_draw->GetYaxis()->SetRangeUser(h_draw->GetYaxis()->GetXmin(), 60.0);
    h_draw->GetXaxis()->SetTitle("p_{T}^{calib} [GeV]");
    const double min_positive = get_positive_minimum(h_draw);
    const double max_value = h_draw->GetMaximum();
    if (min_positive > 0.0 && max_value > min_positive) {
      h_draw->SetMinimum(std::max(min_positive * 0.8, 1e-12));
      h_draw->SetMaximum(max_value * 1.05);
    }
    h_draw->Draw("COLZ");
    drawText("#bf{#it{sPHENIX}} Simulation", 0.12, 0.935, 1, 28);
    drawText("O+O #kern[-0.25]{#sqrt{#it{s}_{NN}}} = 200 GeV  Pythia-8 + Hijing", 0.42, 0.935, 1, 26);
    drawText(cent_text, 0.62, 0.85, 1, 26);
    drawText("|#eta| < 0.7", 0.62, 0.79, 1, 26);
    c->SaveAs(out_path.c_str());
    delete c;
    delete h_draw;
  }

  // Overlay of unfolded results at iterations 1..kNominalDrawIter against truth.
  // Used for the full closure, half closure and data-iteration panels.
  void draw_iteration_overlay(TH1D* h_truth, const std::vector<TH1D*>& h_iters,
                              const char* ytitle_top, const bool normalize,
                              const char* iter_label_prefix, const char* outname,
                              const char* cent_text,
                              const double ratio_ymin = 0.5, const double ratio_ymax = 1.5,
                              const double xmin = -1.0, const double xmax = -1.0)
  {
    const bool restrict_x = (xmax > xmin);
    if (!h_truth) return;

    const std::string out_path(outname);
    const std::string safe_name = sanitize_name(outname);
    TCanvas* c = new TCanvas(Form("c_%s", safe_name.c_str()), "", 800, 800);
    TPad* pad1 = new TPad("pad1_iter_nominal", "", 0.0, 0.32, 1.0, 1.0);
    TPad* pad2 = new TPad("pad2_iter_nominal", "", 0.0, 0.0, 1.0, 0.32);
    pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0); pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04); pad1->SetTicks(1, 1); pad1->SetLogy();
    pad2->SetTopMargin(0.0); pad2->SetBottomMargin(0.32); pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04); pad2->SetTicks(1, 1); pad2->SetGridy();
    c->cd(); pad1->Draw(); pad2->Draw();

    TH1D* h_truth_draw = normalize ? make_normalized_copy(h_truth, Form("%s_truth_draw", safe_name.c_str()))
                                   : static_cast<TH1D*>(h_truth->Clone(Form("%s_truth_draw", safe_name.c_str())));
    h_truth_draw->SetDirectory(nullptr);
    h_truth_draw->SetLineColor(kBlack);
    h_truth_draw->SetMarkerColor(kBlack);
    h_truth_draw->SetMarkerStyle(20);
    h_truth_draw->SetLineWidth(2);

    std::vector<TH1D*> iters_draw;
    for (size_t i = 0; i < h_iters.size(); ++i) {
      if (!h_iters[i]) { iters_draw.push_back(nullptr); continue; }
      TH1D* hd = normalize ? make_normalized_copy(h_iters[i], Form("%s_iter%zu_draw", safe_name.c_str(), i + 1))
                           : static_cast<TH1D*>(h_iters[i]->Clone(Form("%s_iter%zu_draw", safe_name.c_str(), i + 1)));
      hd->SetDirectory(nullptr);
      hd->SetLineColor(kIterColors[i]);
      hd->SetMarkerColor(kIterColors[i]);
      hd->SetMarkerStyle(kIterMarkers[i]);
      hd->SetLineWidth(2);
      iters_draw.push_back(hd);
    }

    double ymin = 0.0;
    double ymax = 0.0;
    bool found = false;
    auto scan = [&](TH1D* h) {
      if (!h) return;
      for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double v = h->GetBinContent(ib);
        if (v <= 0.0) continue;
        if (!found) { ymin = v; ymax = v; found = true; continue; }
        ymin = std::min(ymin, v);
        ymax = std::max(ymax, v);
      }
    };
    scan(h_truth_draw);
    for (TH1D* h : iters_draw) scan(h);
    if (!found) { ymin = 1e-8; ymax = 1.0; }

    pad1->cd();
    style_top_hist(h_truth_draw, "p_{T}^{truth} [GeV]", ytitle_top);
    h_truth_draw->GetYaxis()->SetRangeUser(std::max(1e-8, ymin * 0.5), ymax * 50.0);
    if (restrict_x) h_truth_draw->GetXaxis()->SetRangeUser(xmin, xmax);
    h_truth_draw->Draw("E");
    for (TH1D* h : iters_draw) if (h) h->Draw("E SAME");

    TLegend* leg = new TLegend(0.18, 0.14, 0.42, 0.40);
    SetLegendStyle(leg);
    leg->SetTextSize(0.032);
    leg->AddEntry(h_truth_draw, "Truth", "lep");
    for (size_t i = 0; i < iters_draw.size(); ++i) {
      if (!iters_draw[i]) continue;
      const std::string label = (iter_label_prefix && iter_label_prefix[0] != '\0')
                                   ? Form("%s iter %zu", iter_label_prefix, i + 1)
                                   : Form("Iter %zu", i + 1);
      leg->AddEntry(iters_draw[i], label.c_str(), "lep");
    }
    leg->Draw();
    draw_label_block(cent_text);

    pad2->cd();
    TH1D* h_frame = make_ratio_frame(h_truth_draw, Form("%s_ratio_frame", safe_name.c_str()),
                                     "p_{T}^{truth} [GeV]", "Unfold / Truth", ratio_ymin, ratio_ymax);
    if (restrict_x) h_frame->GetXaxis()->SetRangeUser(xmin, xmax);
    h_frame->Draw();
    for (size_t i = 0; i < iters_draw.size(); ++i) {
      if (!iters_draw[i]) continue;
      TH1D* h_ratio = static_cast<TH1D*>(iters_draw[i]->Clone(Form("%s_ratio_iter%zu", safe_name.c_str(), i + 1)));
      h_ratio->SetDirectory(nullptr);
      h_ratio->Divide(h_truth_draw);
      h_ratio->SetLineColor(kIterColors[i]);
      h_ratio->SetMarkerColor(kIterColors[i]);
      h_ratio->SetMarkerStyle(kIterMarkers[i]);
      h_ratio->SetLineWidth(2);
      h_ratio->Draw("E SAME");
    }
    c->SaveAs(out_path.c_str());
    delete c;
  }
}

void draw_unfold(const bool apply_reco_pt_reweight = false, const bool applyDijetCut = false,
                 const bool applyEmcalFracCut = false,
                 const bool applyEmcalFracCutNoUpper = false,
                 const bool applyTimeShiftCorrection = true)
{
  gStyle->SetOptStat(0);
  gStyle->SetPalette(kRainbow);
  const std::string output_dir = macro_output_dir(UnfoldingWorkflow::option_dir("plots_unfolding", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str());
  gSystem->mkdir(output_dir.c_str(), true);

  TFile* fnom = TFile::Open(UnfoldingWorkflow::option_root("unfolding_output", apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "READ");
  TFile* fdata = TFile::Open(UnfoldingWorkflow::histmaker_inputdata_file(applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(), "READ");
  if (!fnom || fnom->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "Failed to open tagged nominal unfolding inputs" << std::endl;
    return;
  }

  for (int isel = 0; isel < kNominalDrawSelections; ++isel) {
    const std::string suffix = IterMetricUtils::selection_suffix(isel);
    // selection_label() returns a transient Form() buffer for cent bins; copy it.
    const std::string slabel_s = IterMetricUtils::selection_label(isel);
    const char* slabel = slabel_s.c_str();
    const char* cent_text = centrality_text(isel);

    TH1D* h_purity = static_cast<TH1D*>(fnom->Get(Form("h_purity%s_nominal", suffix.c_str())));
    TH1D* h_efficiency = static_cast<TH1D*>(fnom->Get(Form("h_efficiency%s_nominal", suffix.c_str())));
    TH2D* h_response = static_cast<TH2D*>(fnom->Get(Form("h_response%s_nominal", suffix.c_str())));
    TH1D* h_reco_total = static_cast<TH1D*>(fnom->Get(Form("h_reco_total%s_nominal", suffix.c_str())));
    TH1D* h_truth_total = static_cast<TH1D*>(fnom->Get(Form("h_truth_total%s_nominal", suffix.c_str())));
    TH1D* h_reco_matched = static_cast<TH1D*>(fnom->Get(Form("h_reco_matched%s_nominal", suffix.c_str())));
    TH1D* h_truth_matched = static_cast<TH1D*>(fnom->Get(Form("h_truth_matched%s_nominal", suffix.c_str())));
    RooUnfoldResponse* response_nominal = static_cast<RooUnfoldResponse*>(fnom->Get(Form("response%s_nominal", suffix.c_str())));

    TH1D* h_purity_half = static_cast<TH1D*>(fnom->Get(Form("h_purity_half_response%s_nominal", suffix.c_str())));
    TH1D* h_efficiency_half = static_cast<TH1D*>(fnom->Get(Form("h_efficiency_half_response%s_nominal", suffix.c_str())));
    TH1D* h_reco_total_half = static_cast<TH1D*>(fnom->Get(Form("h_reco_total_half_test%s_nominal", suffix.c_str())));
    TH1D* h_truth_total_half = static_cast<TH1D*>(fnom->Get(Form("h_truth_total_half_test%s_nominal", suffix.c_str())));
    RooUnfoldResponse* response_half = static_cast<RooUnfoldResponse*>(fnom->Get(Form("response_half_response%s_nominal", suffix.c_str())));

    if (!h_purity || !h_efficiency || !h_response || !h_reco_total || !h_truth_total ||
        !h_reco_matched || !h_truth_matched || !response_nominal) {
      std::cerr << "Missing nominal inputs for selection " << slabel << std::endl;
      continue;
    }

    draw_mc_ratio_panel(h_reco_total, h_reco_matched, h_purity,
                        "p_{T}^{reco, calib} [GeV]", "Counts", "Matched / All",
                        Form("%s/c_purity_%s_nominal.pdf", output_dir.c_str(), slabel),
                        "MC reco all", "MC reco matched", cent_text);
    draw_mc_ratio_panel(h_truth_total, h_truth_matched, h_efficiency,
                        "p_{T}^{truth} [GeV]", "Counts", "Matched / All",
                        Form("%s/c_efficiency_%s_nominal.pdf", output_dir.c_str(), slabel),
                        "MC truth all", "MC truth matched", cent_text);
    draw_response(h_response, Form("%s/c_response_%s_nominal.pdf", output_dir.c_str(), slabel), cent_text);

    // Full closure: unfold the MC reco with the nominal response, iter 1..N.
    std::vector<TH1D*> full_iters;
    for (int iter = 1; iter <= kNominalDrawIter; ++iter) {
      IterMetricUtils::UnfoldResult r =
        IterMetricUtils::run_full_chain(response_nominal, h_reco_total, h_purity, h_efficiency, iter,
                                        Form("full_%s_iter%d", slabel, iter));
      full_iters.push_back(r.final);
    }
    draw_iteration_overlay(h_truth_total, full_iters, "Counts", false, "Full",
                           Form("%s/c_closure_full_%s_nominal.pdf", output_dir.c_str(), slabel),
                           cent_text,
                           0.8, 1.2, 19.0, 60.0);
    for (TH1D* h : full_iters) delete h;

    // Half closure: unfold the half-test MC reco with the half-response, iter 1..N.
    if (h_purity_half && h_efficiency_half && h_reco_total_half && h_truth_total_half && response_half) {
      std::vector<TH1D*> half_iters;
      for (int iter = 1; iter <= kNominalDrawIter; ++iter) {
        IterMetricUtils::UnfoldResult r =
          IterMetricUtils::run_full_chain(response_half, h_reco_total_half, h_purity_half, h_efficiency_half, iter,
                                          Form("half_%s_iter%d", slabel, iter));
        half_iters.push_back(r.final);
      }
      draw_iteration_overlay(h_truth_total_half, half_iters, "Counts", false, "Half",
                             Form("%s/c_closure_half_%s_nominal.pdf", output_dir.c_str(), slabel),
                             cent_text,
                             0.8, 1.2, 19.0, 60.0);
      for (TH1D* h : half_iters) delete h;
    } else {
      std::cerr << "Missing half-closure inputs for selection " << slabel << std::endl;
    }

    // Data iterations: unfold the real data with the nominal response, iter 1..N.
    TH1D* h_data_input = IterMetricUtils::load_histmaker_data(fdata, isel, Form("h_data_reco_%s_draw", slabel));
    if (h_data_input) {
      std::vector<TH1D*> data_iters;
      for (int iter = 1; iter <= kNominalDrawIter; ++iter) {
        IterMetricUtils::UnfoldResult r =
          IterMetricUtils::run_full_chain(response_nominal, h_data_input, h_purity, h_efficiency, iter,
                                          Form("data_%s_iter%d", slabel, iter));
        data_iters.push_back(r.final);
      }
      draw_iteration_overlay(h_truth_total, data_iters, "Arb. Units", true, "",
                             Form("%s/c_data_iterations_%s_nominal.pdf", output_dir.c_str(), slabel),
                             cent_text,
                             0.5, 1.5, 19.0, 60.0);
      for (TH1D* h : data_iters) delete h;
      delete h_data_input;
    } else {
      std::cerr << "Missing HistMaker data input for selection " << slabel << std::endl;
    }
  }

  fdata->Close();
  fnom->Close();
}
