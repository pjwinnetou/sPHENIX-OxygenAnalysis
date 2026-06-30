#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

#include "unfold_iter_metric_utils.h"
#include "unfolding_workflow.h"

namespace
{
  using namespace IterMetricUtils;

  std::string macro_output_dir(const char* subdir)
  {
    return Form("%s/%s", gSystem->DirName(__FILE__), subdir);
  }

  const char* cent_text(const int isel)
  {
    return (isel == 0) ? "0-100%" : cent_str[isel - 1].c_str();
  }

  void style_hist(TH1D* h, const int color, const int marker = 20)
  {
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(1.0);
    h->SetLineWidth(2);
  }

  int first_minimum_bin(TH1D* h)
  {
    double minv = std::numeric_limits<double>::infinity();
    int minbin = 1;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double v = h->GetBinContent(ib);
      if (!std::isfinite(v) || v < 0.0) continue;
      if (v < minv) { minv = v; minbin = ib; }
    }
    return minbin;
  }

  void draw_scalar_metrics_abs(TH1D* h_iter, TH1D* h_data, TH1D* h_mc, TH1D* h_total,
                               const char* centlabel, const int best_iter, const char* outname)
  {
    TCanvas* c = new TCanvas(Form("c_%s", h_total->GetName()), "", 800, 650);
    c->SetTopMargin(0.08);
    c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.17);
    c->SetRightMargin(0.05);
    c->SetTicks(1, 1);

    style_hist(h_iter,  kBlue + 1,  20);
    style_hist(h_data,  kRed + 1,   24);
    style_hist(h_mc,    kGreen + 2, 25);
    style_hist(h_total, kBlack,     21);

    const double ymax = std::max({h_iter->GetMaximum(), h_data->GetMaximum(),
                                  h_mc->GetMaximum(), h_total->GetMaximum()});
    h_total->SetTitle("");
    h_total->GetXaxis()->SetTitle("n_{iter}");
    h_total->GetYaxis()->SetTitle("#sqrt{#Sigma#sigma^{2}} [absolute]");
    h_total->GetXaxis()->CenterTitle();
    h_total->GetYaxis()->CenterTitle();
    h_total->GetXaxis()->SetTitleSize(0.05);
    h_total->GetYaxis()->SetTitleSize(0.05);
    h_total->GetYaxis()->SetTitleOffset(1.5);
    h_total->GetYaxis()->SetRangeUser(0.0, std::max(1e-6, 1.35 * ymax));
    h_total->GetXaxis()->SetRangeUser(0.5, h_total->GetNbinsX() + 0.5);
    h_total->Draw("PL");
    h_iter ->Draw("PL SAME");
    h_data ->Draw("PL SAME");
    h_mc   ->Draw("PL SAME");

    TLegend* leg = new TLegend(0.28, 0.64, 0.55, 0.84);
    SetLegendStyle(leg);
    leg->SetTextSize(0.034);
    leg->AddEntry(h_total, "#sigma_{tot}", "lep");
    leg->AddEntry(h_iter,  "#delta_{iter}", "lep");
    leg->AddEntry(h_data,  "#sigma_{data}", "lep");
    leg->AddEntry(h_mc,    "#sigma_{MC}", "lep");
    leg->Draw();

    double xpos = 0.65, ypos = 0.87;
    double ydiff = 0.06;
    drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 24);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", xpos, ypos - ydiff, 1, 22);
    drawText(centlabel, xpos, ypos - 2 * ydiff, 1, 18);
    drawText(Form("N_{iter}^{best} = %d", best_iter), xpos, ypos - 3 * ydiff, 1, 18);

    c->SaveAs(outname);
    delete c;
  }
}

void check_unfold_iter_total_metric_absolute(const bool apply_reco_pt_reweight = false,
                                             const bool applyDijetCut = false,
                                             const bool applyEmcalFracCut = false,
                                             const bool applyEmcalFracCutNoUpper = false,
                                             const bool applyTimeShiftCorrection = true,
                                             const int first_active_bin = 3,
                                             const int last_active_bin = 8,
                                             const int max_iterations = 20,
                                             const int selection_only = -1)
{
  using namespace IterMetricUtils;
  gStyle->SetOptStat(0);

  const std::string tag = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, applyDijetCut,
                                                        applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                                        applyTimeShiftCorrection);
  const std::string range_label = Form("bin%dto%d", first_active_bin, last_active_bin);
  const std::string itertotal_file = Form("itertotal_%s_%s.root", tag.c_str(), range_label.c_str());

  TFile* fitertotal = TFile::Open(itertotal_file.c_str(), "READ");
  TFile* fnom = TFile::Open(
      UnfoldingWorkflow::option_root("unfolding_output", apply_reco_pt_reweight, applyDijetCut,
                                     applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                     applyTimeShiftCorrection).c_str(), "READ");
  TFile* fdata = TFile::Open(
      UnfoldingWorkflow::histmaker_inputdata_file(applyDijetCut, applyEmcalFracCut,
                                                  applyEmcalFracCutNoUpper,
                                                  applyTimeShiftCorrection).c_str(), "READ");
  if (!fitertotal || fitertotal->IsZombie() || !fnom || fnom->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "Failed to open inputs for absolute metric: itertotal=" << itertotal_file << std::endl;
    return;
  }

  const std::string plot_root_dir = macro_output_dir(Form("plots_unfolding_itertotal_%s", tag.c_str()));
  const std::string plot_dir = plot_root_dir + "/" + range_label;
  gSystem->mkdir(plot_root_dir.c_str(), true);
  gSystem->mkdir(plot_dir.c_str(), true);

  for (int isel = 0; isel < kSelections; ++isel) {
    if (selection_only >= 0 && isel != selection_only) continue;

    const std::string suffix = selection_suffix(isel);
    const std::string slabel = selection_label(isel);

    TH2D* h_iter_bin = static_cast<TH2D*>(fitertotal->Get(Form("h_iter_variation_bin_%s", slabel.c_str())));
    TH2D* h_data_bin = static_cast<TH2D*>(fitertotal->Get(Form("h_data_stat_bin_%s", slabel.c_str())));
    TH2D* h_mc_bin   = static_cast<TH2D*>(fitertotal->Get(Form("h_mc_stat_bin_%s",   slabel.c_str())));
    if (!h_iter_bin || !h_data_bin || !h_mc_bin) {
      std::cerr << "Missing fractional 2D histograms for " << slabel << std::endl;
      continue;
    }

    TH1D* h_data_input = load_histmaker_data(fdata, isel, Form("h_data_reco_%s_abs_input", slabel.c_str()));
    TH1D* h_purity     = static_cast<TH1D*>(fnom->Get(Form("h_purity%s_nominal", suffix.c_str())));
    TH1D* h_efficiency = static_cast<TH1D*>(fnom->Get(Form("h_efficiency%s_nominal", suffix.c_str())));
    RooUnfoldResponse* response_nominal =
        static_cast<RooUnfoldResponse*>(fnom->Get(Form("response%s_nominal", suffix.c_str())));
    if (!h_data_input || !h_purity || !h_efficiency || !response_nominal) {
      std::cerr << "Missing nominal-chain inputs for " << slabel << std::endl;
      delete h_data_input;
      continue;
    }

    std::vector<TH1D*> h_nominal(max_iterations + 2, nullptr);
    for (int iter = 1; iter <= max_iterations; ++iter) {
      UnfoldResult r = run_full_chain(response_nominal, h_data_input, h_purity, h_efficiency, iter,
                                      Form("%s_nominal_abs_iter%d", slabel.c_str(), iter));
      h_nominal[iter] = r.final;
    }

    TH1D* h_iter_scalar  = new TH1D(Form("h_iter_abs_scalar_%s",  slabel.c_str()),
                                    ";Iteration N;#sqrt{#Sigma#sigma^{2}_{abs}}",
                                    max_iterations - 1, 0.5, max_iterations - 0.5);
    TH1D* h_data_scalar  = new TH1D(Form("h_data_abs_scalar_%s",  slabel.c_str()), "",
                                    max_iterations - 1, 0.5, max_iterations - 0.5);
    TH1D* h_mc_scalar    = new TH1D(Form("h_mc_abs_scalar_%s",    slabel.c_str()), "",
                                    max_iterations - 1, 0.5, max_iterations - 0.5);
    TH1D* h_total_scalar = new TH1D(Form("h_total_abs_scalar_%s", slabel.c_str()), "",
                                    max_iterations - 1, 0.5, max_iterations - 0.5);
    h_iter_scalar->SetDirectory(nullptr);
    h_data_scalar->SetDirectory(nullptr);
    h_mc_scalar->SetDirectory(nullptr);
    h_total_scalar->SetDirectory(nullptr);

    for (int iter = 1; iter < max_iterations; ++iter) {
      double sum2_iter = 0.0, sum2_data = 0.0, sum2_mc = 0.0, sum2_total = 0.0;
      for (int ib = first_active_bin; ib <= last_active_bin; ++ib) {
        const double U  = std::abs(h_nominal[iter]->GetBinContent(ib));
        const double fi = h_iter_bin->GetBinContent(iter, ib);
        const double fd = h_data_bin->GetBinContent(iter, ib);
        const double fm = h_mc_bin  ->GetBinContent(iter, ib);
        const double ai = fi * U;
        const double ad = fd * U;
        const double am = fm * U;
        const double at = std::sqrt(ai * ai + ad * ad + am * am);
        sum2_iter  += ai * ai;
        sum2_data  += ad * ad;
        sum2_mc    += am * am;
        sum2_total += at * at;
      }
      h_iter_scalar ->SetBinContent(iter, std::sqrt(sum2_iter));
      h_data_scalar ->SetBinContent(iter, std::sqrt(sum2_data));
      h_mc_scalar   ->SetBinContent(iter, std::sqrt(sum2_mc));
      h_total_scalar->SetBinContent(iter, std::sqrt(sum2_total));
    }

    const int best_iter = first_minimum_bin(h_total_scalar);
    std::cout << "Absolute total metric for " << slabel
              << " (" << tag << ", bins " << first_active_bin << "-" << last_active_bin
              << ") best iter = " << best_iter
              << "  iter=" << h_iter_scalar->GetBinContent(best_iter)
              << "  data=" << h_data_scalar->GetBinContent(best_iter)
              << "  mc="   << h_mc_scalar  ->GetBinContent(best_iter)
              << "  total=" << h_total_scalar->GetBinContent(best_iter) << std::endl;

    const std::string outname = Form("%s/c_total_metric_absolute_%s.pdf",
                                     plot_dir.c_str(), slabel.c_str());
    draw_scalar_metrics_abs(h_iter_scalar, h_data_scalar, h_mc_scalar, h_total_scalar,
                            cent_text(isel), best_iter, outname.c_str());

    delete h_iter_scalar;
    delete h_data_scalar;
    delete h_mc_scalar;
    delete h_total_scalar;
    for (int iter = 1; iter <= max_iterations; ++iter) delete h_nominal[iter];
    delete h_data_input;
  }

  fitertotal->Close();
  fdata->Close();
  fnom->Close();
}
