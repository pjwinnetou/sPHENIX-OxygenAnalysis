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
#include "TParameter.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

#include "../Headers/jettreesetup.h"
#include "unfold_iter_metric_utils.h"
#include "unfolding_workflow.h"

namespace
{
  using namespace IterMetricUtils;
  constexpr double kIterTieTolerance = 0.03;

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

  int sanitize_last_bin(const int last_bin)
  {
    return (last_bin > 0) ? std::min(last_bin, n_ptbinjet_truth) : n_ptbinjet_truth;
  }

  std::string metric_range_label(const int first_bin, const int last_bin)
  {
    if (first_bin == 1 && last_bin == n_ptbinjet_truth) return "fullrange";
    return Form("bin%dto%d", first_bin, last_bin);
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

  void draw_scalar_metrics(TH1D* h_iter, TH1D* h_data, TH1D* h_mc, TH1D* h_total,
                           const char* centlabel, const int best_iter, const char* outname)
  {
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
    h_total->GetYaxis()->SetTitle("#sqrt{#Sigma#sigma^{2}}");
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

    TLegend* leg = new TLegend(0.28, 0.64, 0.55, 0.84);
    SetLegendStyle(leg);
    leg->SetTextSize(0.034);
    leg->AddEntry(h_total, "#sigma_{tot}", "lep");
    leg->AddEntry(h_iter, "#delta_{iter}", "lep");
    leg->AddEntry(h_data, "#sigma_{data}", "lep");
    leg->AddEntry(h_mc, "#sigma_{MC}", "lep");
    leg->Draw();

    double xpos = 0.65, ypos = 0.87;
    double ydiff = 0.06;
    drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 24);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", xpos, ypos - ydiff, 1, 22);
    drawText(centlabel, xpos, ypos - 2*ydiff, 1, 18);
    drawText(Form("N_{iter}^{best} = %d", best_iter), xpos, ypos - 3*ydiff, 1, 18);

    c->SaveAs(outname);
    delete c;
  }
}

void check_unfold_iter_total_metric(const bool apply_reco_pt_reweight = true,
                                    const bool applyDijetCut = true,
                                    const bool applyEmcalFracCut = false,
                                    const bool applyEmcalFracCutNoUpper = false,
                                    const bool applyTimeShiftCorrection = true,
                                    const int first_active_bin = 1,
                                    const int last_active_bin = -1,
                                    const int n_data_toys = 1000,
                                    const int n_mc_toys = 1000,
                                    const int max_iterations = 20,
                                    const int selection_only = -1,
                                    const int rng_seed = 12345)
{
  using namespace IterMetricUtils;

  gStyle->SetOptStat(0);
  const int last_bin_use = sanitize_last_bin(last_active_bin);
  const std::string tag = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, applyDijetCut,
                                                        applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                                        applyTimeShiftCorrection);

  TFile* fnom = TFile::Open(
      UnfoldingWorkflow::option_root("unfolding_output", apply_reco_pt_reweight, applyDijetCut,
                                     applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                     applyTimeShiftCorrection).c_str(), "READ");
  TFile* fdata = TFile::Open(
      UnfoldingWorkflow::histmaker_inputdata_file(applyDijetCut, applyEmcalFracCut,
                                                  applyEmcalFracCutNoUpper,
                                                  applyTimeShiftCorrection).c_str(), "READ");
  if (!fnom || fnom->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "Failed to open inputs for total iteration metric" << std::endl;
    return;
  }

  const std::string range_label = metric_range_label(first_active_bin, last_bin_use);
  const std::string out_root = Form("itertotal_%s_%s.root", tag.c_str(), range_label.c_str());
  const std::string plot_root_dir =
      macro_output_dir(Form("plots_unfolding_itertotal_%s", tag.c_str()));
  const std::string plot_dir = plot_root_dir + "/" + range_label;
  gSystem->mkdir(plot_root_dir.c_str(), true);
  gSystem->mkdir(plot_dir.c_str(), true);

  TFile* fout = TFile::Open(out_root.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create output file " << out_root << std::endl;
    fnom->Close();
    fdata->Close();
    return;
  }

  TRandom3 rng_data(rng_seed);
  TRandom3 rng_mc(rng_seed + 1000);

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int isel = 0; isel < kSelections; ++isel) {
      if (selection_only >= 0 && isel != selection_only) continue;

      const std::string suffix = selection_suffix(isel);
      const std::string slabel = selection_label(isel);

      TH1D* h_data_input = load_histmaker_data(fdata, isel, rs, Form("h_data_reco_%s_%s_metric_input", slabel.c_str(), rs));
      TH1D* h_purity = static_cast<TH1D*>(fnom->Get(Form("h_purity%s_nominal_%s", suffix.c_str(), rs)));
      TH1D* h_efficiency = static_cast<TH1D*>(fnom->Get(Form("h_efficiency%s_nominal_%s", suffix.c_str(), rs)));
      TH2D* h_response2d = static_cast<TH2D*>(fnom->Get(Form("h_response%s_nominal_%s", suffix.c_str(), rs)));
      TH1D* h_reco_total = static_cast<TH1D*>(fnom->Get(Form("h_reco_total%s_nominal_%s", suffix.c_str(), rs)));
      TH1D* h_truth_total = static_cast<TH1D*>(fnom->Get(Form("h_truth_total%s_nominal_%s", suffix.c_str(), rs)));
      RooUnfoldResponse* response_nominal = static_cast<RooUnfoldResponse*>(fnom->Get(Form("response%s_nominal_%s", suffix.c_str(), rs)));
      if (!h_data_input || !h_purity || !h_efficiency || !h_response2d || !h_reco_total || !h_truth_total || !response_nominal) {
        std::cerr << "Missing inputs for selection " << slabel << " " << rs << std::endl;
        delete h_data_input;
        continue;
      }

      std::vector<TH1D*> h_nominal(max_iterations + 1, nullptr);
      for (int iter = 1; iter <= max_iterations; ++iter) {
        UnfoldResult result = run_full_chain(response_nominal, h_data_input, h_purity, h_efficiency, iter,
                                             Form("%s_%s_nominal_iter%d", slabel.c_str(), rs, iter));
        h_nominal[iter] = result.final;
      }

      std::vector<std::vector<double>> data_rms_abs(max_iterations + 1, std::vector<double>(n_ptbinjet_truth, 0.0));
      for (int iter = 1; iter <= max_iterations; ++iter) {
        std::vector<double> sum(n_ptbinjet_truth, 0.0);
        std::vector<double> sumsq(n_ptbinjet_truth, 0.0);
        for (int itoy = 0; itoy < n_data_toys; ++itoy) {
          TH1D* htoy = fluctuate_data_poisson(h_data_input, rng_data,
                                              Form("h_data_toy_%s_%s_iter%d_toy%d", slabel.c_str(), rs, iter, itoy));
          UnfoldResult toy_result = run_full_chain(response_nominal, htoy, h_purity, h_efficiency, iter,
                                                   Form("%s_%s_data_toy_iter%d_toy%d", slabel.c_str(), rs, iter, itoy));
          accumulate_rms_vectors(sum, sumsq, toy_result.final);
          delete toy_result.final;
          delete htoy;
        }
        data_rms_abs[iter] = rms_from_sums(sum, sumsq, n_data_toys);
      }

      std::vector<std::vector<double>> mc_rms_abs(max_iterations + 1, std::vector<double>(n_ptbinjet_truth, 0.0));
      for (int iter = 1; iter <= max_iterations; ++iter) {
        std::vector<double> sum(n_ptbinjet_truth, 0.0);
        std::vector<double> sumsq(n_ptbinjet_truth, 0.0);
        for (int itoy = 0; itoy < n_mc_toys; ++itoy) {
          TH2D* h_response_toy = fluctuate_hist2_gaussian(h_response2d, rng_mc,
                                                          Form("h_response_toy_%s_%s_iter%d_toy%d", slabel.c_str(), rs, iter, itoy));
          TH1D* h_purity_toy = fluctuate_hist_gaussian(h_purity, rng_mc,
                                                       Form("h_purity_toy_%s_%s_iter%d_toy%d", slabel.c_str(), rs, iter, itoy),
                                                       true);
          TH1D* h_eff_toy = fluctuate_hist_gaussian(h_efficiency, rng_mc,
                                                    Form("h_eff_toy_%s_%s_iter%d_toy%d", slabel.c_str(), rs, iter, itoy),
                                                    true);
          TH1D* h_reco_ref = clone_hist(h_reco_total, Form("h_reco_ref_%s_%s_iter%d_toy%d", slabel.c_str(), rs, iter, itoy));
          TH1D* h_truth_ref = clone_hist(h_truth_total, Form("h_truth_ref_%s_%s_iter%d_toy%d", slabel.c_str(), rs, iter, itoy));
          RooUnfoldResponse* response_toy = build_response_from_hists(h_reco_ref, h_truth_ref, h_response_toy,
                                                                     Form("response_toy_%s_%s_iter%d_toy%d", slabel.c_str(), rs, iter, itoy));
          UnfoldResult toy_result = run_full_chain(response_toy, h_data_input, h_purity_toy, h_eff_toy, iter,
                                                   Form("%s_%s_mc_toy_iter%d_toy%d", slabel.c_str(), rs, iter, itoy));
          accumulate_rms_vectors(sum, sumsq, toy_result.final);

          delete toy_result.final;
          delete response_toy;
          delete h_reco_ref;
          delete h_truth_ref;
          delete h_response_toy;
          delete h_purity_toy;
          delete h_eff_toy;
        }
        mc_rms_abs[iter] = rms_from_sums(sum, sumsq, n_mc_toys);
      }

      TH1D* h_iter_scalar = new TH1D(Form("h_iter_variation_scalar_%s_%s", slabel.c_str(), rs),
                                     ";Iteration N;Quadrature sum over active bins",
                                     max_iterations - 1, 0.5, max_iterations - 0.5);
      TH1D* h_data_scalar = new TH1D(Form("h_data_stat_scalar_%s_%s", slabel.c_str(), rs),
                                     ";Iteration N;Quadrature sum over active bins",
                                     max_iterations - 1, 0.5, max_iterations - 0.5);
      TH1D* h_mc_scalar = new TH1D(Form("h_mc_stat_scalar_%s_%s", slabel.c_str(), rs),
                                   ";Iteration N;Quadrature sum over active bins",
                                   max_iterations - 1, 0.5, max_iterations - 0.5);
      TH1D* h_total_scalar = new TH1D(Form("h_total_metric_scalar_%s_%s", slabel.c_str(), rs),
                                      ";Iteration N;Quadrature sum over active bins",
                                      max_iterations - 1, 0.5, max_iterations - 0.5);
      TH2D* h_iter_bin = new TH2D(Form("h_iter_variation_bin_%s_%s", slabel.c_str(), rs),
                                  ";Iteration N;Truth bin;Fractional uncertainty",
                                  max_iterations - 1, 0.5, max_iterations - 0.5,
                                  n_ptbinjet_truth, 0.5, n_ptbinjet_truth + 0.5);
      TH2D* h_data_bin = new TH2D(Form("h_data_stat_bin_%s_%s", slabel.c_str(), rs),
                                  ";Iteration N;Truth bin;Fractional uncertainty",
                                  max_iterations - 1, 0.5, max_iterations - 0.5,
                                  n_ptbinjet_truth, 0.5, n_ptbinjet_truth + 0.5);
      TH2D* h_mc_bin = new TH2D(Form("h_mc_stat_bin_%s_%s", slabel.c_str(), rs),
                                ";Iteration N;Truth bin;Fractional uncertainty",
                                max_iterations - 1, 0.5, max_iterations - 0.5,
                                n_ptbinjet_truth, 0.5, n_ptbinjet_truth + 0.5);
      TH2D* h_total_bin = new TH2D(Form("h_total_metric_bin_%s_%s", slabel.c_str(), rs),
                                   ";Iteration N;Truth bin;Fractional uncertainty",
                                   max_iterations - 1, 0.5, max_iterations - 0.5,
                                   n_ptbinjet_truth, 0.5, n_ptbinjet_truth + 0.5);
      h_iter_scalar->SetDirectory(nullptr);
      h_data_scalar->SetDirectory(nullptr);
      h_mc_scalar->SetDirectory(nullptr);
      h_total_scalar->SetDirectory(nullptr);
      h_iter_bin->SetDirectory(nullptr);
      h_data_bin->SetDirectory(nullptr);
      h_mc_bin->SetDirectory(nullptr);
      h_total_bin->SetDirectory(nullptr);

      for (int iter = 1; iter < max_iterations; ++iter) {
        std::vector<double> iter_frac(n_ptbinjet_truth, -1.0);
        std::vector<double> data_frac(n_ptbinjet_truth, -1.0);
        std::vector<double> mc_frac(n_ptbinjet_truth, -1.0);
        std::vector<double> total_frac(n_ptbinjet_truth, -1.0);

        for (int ib = 1; ib <= n_ptbinjet_truth; ++ib) {
          const double nominal = h_nominal[iter]->GetBinContent(ib);
          const double next = h_nominal[iter + 1]->GetBinContent(ib);
          const double iter_abs = std::abs(next - nominal);
          const double a = fractional_from_absolute(iter_abs, nominal);
          const double b = fractional_from_absolute(data_rms_abs[iter][ib - 1], nominal);
          const double c = fractional_from_absolute(mc_rms_abs[iter][ib - 1], nominal);
          if (a >= 0.0) iter_frac[ib - 1] = a;
          if (b >= 0.0) data_frac[ib - 1] = b;
          if (c >= 0.0) mc_frac[ib - 1] = c;
          if (a >= 0.0 && b >= 0.0 && c >= 0.0) total_frac[ib - 1] = std::sqrt(a * a + b * b + c * c);

          h_iter_bin->SetBinContent(iter, ib, iter_frac[ib - 1] > 0.0 ? iter_frac[ib - 1] : 0.0);
          h_data_bin->SetBinContent(iter, ib, data_frac[ib - 1] > 0.0 ? data_frac[ib - 1] : 0.0);
          h_mc_bin->SetBinContent(iter, ib, mc_frac[ib - 1] > 0.0 ? mc_frac[ib - 1] : 0.0);
          h_total_bin->SetBinContent(iter, ib, total_frac[ib - 1] > 0.0 ? total_frac[ib - 1] : 0.0);
        }

        h_iter_scalar->SetBinContent(iter, quadrature_sum_over_bins(iter_frac, first_active_bin, last_bin_use));
        h_data_scalar->SetBinContent(iter, quadrature_sum_over_bins(data_frac, first_active_bin, last_bin_use));
        h_mc_scalar->SetBinContent(iter, quadrature_sum_over_bins(mc_frac, first_active_bin, last_bin_use));
        h_total_scalar->SetBinContent(iter, quadrature_sum_over_bins(total_frac, first_active_bin, last_bin_use));
      }

      const int min_iter = first_minimum_bin(h_total_scalar);
      int selected_iter = min_iter;
      if (min_iter >= 3) {
        const double t_min = h_total_scalar->GetBinContent(min_iter);
        for (int n = 1; n <= std::min(3, min_iter - 1); ++n) {
          const double t_n = h_total_scalar->GetBinContent(n);
          if (!std::isfinite(t_n) || t_n < 0.0) continue;
          const double dq = std::sqrt(std::abs(t_n * t_n - t_min * t_min));
          if (dq <= kIterTieTolerance) { selected_iter = n; break; }
        }
      }
      std::cout << "Total-metric selection for " << slabel << " " << rs << " (" << tag
                << ", active bins " << first_active_bin << "-" << last_bin_use
                << ") = " << selected_iter << " (first minimum at " << min_iter << ")"
                << " | iter=" << h_iter_scalar->GetBinContent(selected_iter)
                << " data=" << h_data_scalar->GetBinContent(selected_iter)
                << " mc=" << h_mc_scalar->GetBinContent(selected_iter)
                << " total=" << h_total_scalar->GetBinContent(selected_iter)
                << std::endl;

      fout->cd();
      h_iter_scalar->Write();
      h_data_scalar->Write();
      h_mc_scalar->Write();
      h_total_scalar->Write();
      h_iter_bin->Write();
      h_data_bin->Write();
      h_mc_bin->Write();
      h_total_bin->Write();
      TParameter<int>(Form("selected_iter_total_metric_%s_%s", slabel.c_str(), rs), selected_iter).Write();
      TParameter<int>(Form("active_first_bin_%s_%s", slabel.c_str(), rs), first_active_bin).Write();
      TParameter<int>(Form("active_last_bin_%s_%s", slabel.c_str(), rs), last_bin_use).Write();
      TParameter<int>(Form("n_data_toys_%s_%s", slabel.c_str(), rs), n_data_toys).Write();
      TParameter<int>(Form("n_mc_toys_%s_%s", slabel.c_str(), rs), n_mc_toys).Write();

      draw_scalar_metrics(h_iter_scalar, h_data_scalar, h_mc_scalar, h_total_scalar,
                          cent_text(isel), selected_iter,
                          Form("%s/c_total_metric_%s_%s.pdf", plot_dir.c_str(), slabel.c_str(), rs));

      delete h_iter_scalar;
      delete h_data_scalar;
      delete h_mc_scalar;
      delete h_total_scalar;
      delete h_iter_bin;
      delete h_data_bin;
      delete h_mc_bin;
      delete h_total_bin;
      for (int iter = 1; iter <= max_iterations; ++iter) delete h_nominal[iter];
      delete h_data_input;
    }
  }

  fout->Close();
  fdata->Close();
  fnom->Close();
}
