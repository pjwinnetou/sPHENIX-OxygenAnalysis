#include <algorithm>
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
#include "TLine.h"
#include "TLatex.h"
#include "TParameter.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TSystem.h"

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"

#include "../Unfolding/unfold_iter_metric_utils.h"

namespace
{
  struct CaseDef {
    std::string tag;
    std::string label;
    TH1D* input = nullptr;
  };

  TH1D* clone_hist(TH1D* h, const char* name)
  {
    TH1D* out = static_cast<TH1D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    return out;
  }

  TH2D* clone_hist2(TH2D* h, const char* name)
  {
    TH2D* out = static_cast<TH2D*>(h->Clone(name));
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

  void zero_errors(TH1D* h)
  {
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) h->SetBinError(ib, 0.0);
  }

  double fractional_from_absolute(const double abs_unc, const double nominal)
  {
    return (std::isfinite(nominal) && std::abs(nominal) > 0.0) ? abs_unc / std::abs(nominal) : -1.0;
  }

  void accumulate_rms(std::vector<double>& sum, std::vector<double>& sumsq, TH1D* h)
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
    for (size_t i = 0; i < sum.size(); ++i) {
      const double mean = sum[i] / static_cast<double>(ntoys);
      const double mean2 = sumsq[i] / static_cast<double>(ntoys);
      rms[i] = std::sqrt(std::max(0.0, mean2 - mean * mean));
    }
    return rms;
  }

  double quadrature_sum(const std::vector<double>& values, const int first_bin, const int last_bin)
  {
    double sum2 = 0.0;
    for (int ib = first_bin; ib <= last_bin; ++ib) {
      const double v = values[ib - 1];
      if (std::isfinite(v) && v >= 0.0) sum2 += v * v;
    }
    return std::sqrt(sum2);
  }

  int first_minimum_bin(TH1D* h)
  {
    double best = std::numeric_limits<double>::infinity();
    int best_bin = 1;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double v = h->GetBinContent(ib);
      if (std::isfinite(v) && v < best) {
        best = v;
        best_bin = ib;
      }
    }
    return best_bin;
  }

  TH1D* fluctuate_poisson(TH1D* h, TRandom3& rng, const char* name)
  {
    TH1D* out = clone_hist(h, name);
    for (int ib = 1; ib <= out->GetNbinsX(); ++ib) {
      const double mean = std::max(0.0, h->GetBinContent(ib));
      const double val = rng.PoissonD(mean);
      out->SetBinContent(ib, val);
      out->SetBinError(ib, std::sqrt(val));
    }
    return out;
  }

  double gaussian_nonnegative(const double mean, const double sigma, TRandom3& rng)
  {
    if (!(sigma > 0.0)) return std::max(0.0, mean);
    return std::max(0.0, rng.Gaus(mean, sigma));
  }

  TH1D* fluctuate_hist_gaussian(TH1D* h, TRandom3& rng, const char* name, const bool clamp_unit)
  {
    TH1D* out = clone_hist(h, name);
    for (int ib = 1; ib <= out->GetNbinsX(); ++ib) {
      double val = gaussian_nonnegative(h->GetBinContent(ib), h->GetBinError(ib), rng);
      if (clamp_unit) val = std::min(1.0, std::max(0.0, val));
      out->SetBinContent(ib, val);
      out->SetBinError(ib, 0.0);
    }
    return out;
  }

  TH2D* fluctuate_hist2_gaussian(TH2D* h, TRandom3& rng, const char* name)
  {
    TH2D* out = clone_hist2(h, name);
    for (int ix = 1; ix <= out->GetNbinsX(); ++ix) {
      for (int iy = 1; iy <= out->GetNbinsY(); ++iy) {
        const double val = gaussian_nonnegative(h->GetBinContent(ix, iy), h->GetBinError(ix, iy), rng);
        out->SetBinContent(ix, iy, val);
        out->SetBinError(ix, iy, 0.0);
      }
    }
    return out;
  }

  TH1D* normalized_clone(TH1D* h, const char* name)
  {
    TH1D* out = clone_hist(h, name);
    const double integral = out->Integral();
    if (integral > 0.0) out->Scale(1.0 / integral);
    return out;
  }

  void draw_metric(TH1D* h_iter, TH1D* h_data, TH1D* h_mc, TH1D* h_total,
                   const int best_iter, const char* label, const char* outname)
  {
    std::string out_path(outname);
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
    const double ymax = std::max({h_iter->GetMaximum(), h_data->GetMaximum(), h_mc->GetMaximum(), h_total->GetMaximum()});

    h_total->SetTitle("");
    h_total->GetXaxis()->SetTitle("n_{iter}");
    h_total->GetYaxis()->SetTitle("#sqrt{#Sigma#sigma^{2}} / #sqrt{N_{bins}}");
    h_total->GetXaxis()->CenterTitle();
    h_total->GetYaxis()->CenterTitle();
    h_total->GetYaxis()->SetRangeUser(0.0, std::max(1e-6, 1.35 * ymax));
    h_total->Draw("PL");
    h_iter->Draw("PL SAME");
    h_data->Draw("PL SAME");
    h_mc->Draw("PL SAME");

    TLine* line = new TLine(best_iter, 0.0, best_iter, std::max(1e-6, 1.25 * ymax));
    line->SetLineStyle(2);
    line->Draw("SAME");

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
    latex.SetTextSize(0.034);
    latex.DrawLatex(0.62, 0.86, label);
    latex.DrawLatex(0.62, 0.80, Form("N_{iter}^{best} = %d", best_iter));

    c->SaveAs(out_path.c_str());
    delete line;
    delete c;
  }

  void draw_input_compare(const std::vector<CaseDef>& cases, TH1D* h_reco_mc, const char* outname)
  {
    TCanvas* c = new TCanvas("c_cent3_replay_inputs", "", 850, 650);
    c->SetLogy();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetBottomMargin(0.12);
    TH1D* hmc = normalized_clone(h_reco_mc, "h_reco_mc_norm");
    style_hist(hmc, kGray + 2, 24);
    hmc->SetTitle("");
    hmc->GetXaxis()->SetTitle("p_{T}^{reco}");
    hmc->GetYaxis()->SetTitle("Unit-area counts");
    hmc->GetYaxis()->SetRangeUser(1e-5, 2.0);
    hmc->Draw("E");
    TLegend* leg = new TLegend(0.50, 0.62, 0.86, 0.86);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.030);
    leg->AddEntry(hmc, "response reco shape", "lep");
    const int colors[] = {kBlack, kRed + 1, kBlue + 1};
    std::vector<TH1D*> drawn;
    for (size_t i = 0; i < cases.size(); ++i) {
      TH1D* h = normalized_clone(cases[i].input, Form("%s_input_norm", cases[i].tag.c_str()));
      style_hist(h, colors[i % 3], 20 + i);
      h->Draw("E SAME");
      leg->AddEntry(h, cases[i].label.c_str(), "lep");
      drawn.push_back(h);
    }
    leg->Draw();
    c->SaveAs(outname);
    delete c;
    delete hmc;
    for (TH1D* h : drawn) delete h;
  }

  void draw_unfold_overlay(const std::vector<TH1D*>& hists, TH1D* h_truth, const char* outname, const char* label)
  {
    TCanvas* c = new TCanvas(Form("c_%s", label), "", 850, 650);
    c->SetLogy();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetBottomMargin(0.12);
    TH1D* href = normalized_clone(h_truth, Form("%s_truth_norm", label));
    style_hist(href, kGray + 2, 24);
    href->SetTitle("");
    href->GetXaxis()->SetTitle("p_{T}^{truth}");
    href->GetYaxis()->SetTitle("Unit-area counts");
    href->GetYaxis()->SetRangeUser(1e-8, 2.0);
    href->Draw("E");
    TLegend* leg = new TLegend(0.55, 0.54, 0.86, 0.86);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.028);
    leg->AddEntry(href, "response truth / prior", "lep");
    const int colors[] = {kBlack, kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1,
                          kOrange + 7, kCyan + 2, kViolet + 1, kGray + 2, kPink + 7};
    std::vector<TH1D*> drawn;
    for (size_t i = 0; i < hists.size(); ++i) {
      TH1D* h = normalized_clone(hists[i], Form("%s_iter%zu_norm", label, i + 1));
      style_hist(h, colors[(i + 1) % 10], 20 + (i % 5));
      h->Draw("E SAME");
      leg->AddEntry(h, Form("iter %zu", i + 1), "lep");
      drawn.push_back(h);
    }
    leg->Draw();
    c->SaveAs(outname);
    delete c;
    delete href;
    for (TH1D* h : drawn) delete h;
  }

  void run_case(const CaseDef& cdef,
                RooUnfoldResponse* response,
                TH1D* h_purity,
                TH1D* h_efficiency,
                TH1D* h_reco_total,
                TH1D* h_truth_total,
                TH2D* h_response2d,
                const int max_iter,
                const int n_toys,
                const int first_active_bin,
                const int last_active_bin,
                const char* outdir,
                TFile* fout)
  {
    std::vector<TH1D*> nominal(max_iter + 1, nullptr);
    for (int iter = 1; iter <= max_iter; ++iter) {
      IterMetricUtils::UnfoldResult r =
        IterMetricUtils::run_full_chain(response, cdef.input, h_purity, h_efficiency, iter,
                                        Form("%s_nominal_iter%d", cdef.tag.c_str(), iter));
      nominal[iter] = r.final;
    }

    const int nb_truth = h_truth_total->GetNbinsX();
    TRandom3 rng_data(1000 + static_cast<int>(std::hash<std::string>{}(cdef.tag) % 100000));
    TRandom3 rng_mc(9000 + static_cast<int>(std::hash<std::string>{}(cdef.tag) % 100000));

    std::vector<std::vector<double>> data_rms(max_iter + 1, std::vector<double>(nb_truth, 0.0));
    for (int iter = 1; iter <= max_iter; ++iter) {
      std::vector<double> sum(nb_truth, 0.0), sumsq(nb_truth, 0.0);
      for (int itoy = 0; itoy < n_toys; ++itoy) {
        TH1D* htoy = fluctuate_poisson(cdef.input, rng_data, Form("%s_data_toy_%d_%d", cdef.tag.c_str(), iter, itoy));
        IterMetricUtils::UnfoldResult r =
          IterMetricUtils::run_full_chain(response, htoy, h_purity, h_efficiency, iter,
                                          Form("%s_data_iter%d_toy%d", cdef.tag.c_str(), iter, itoy));
        accumulate_rms(sum, sumsq, r.final);
        delete r.final;
        delete htoy;
      }
      data_rms[iter] = rms_from_sums(sum, sumsq, n_toys);
    }

    std::vector<std::vector<double>> mc_rms(max_iter + 1, std::vector<double>(nb_truth, 0.0));
    for (int iter = 1; iter <= max_iter; ++iter) {
      std::vector<double> sum(nb_truth, 0.0), sumsq(nb_truth, 0.0);
      for (int itoy = 0; itoy < n_toys; ++itoy) {
        TH2D* hresp_toy = fluctuate_hist2_gaussian(h_response2d, rng_mc, Form("%s_resp_toy_%d_%d", cdef.tag.c_str(), iter, itoy));
        TH1D* hp_toy = fluctuate_hist_gaussian(h_purity, rng_mc, Form("%s_purity_toy_%d_%d", cdef.tag.c_str(), iter, itoy), true);
        TH1D* he_toy = fluctuate_hist_gaussian(h_efficiency, rng_mc, Form("%s_eff_toy_%d_%d", cdef.tag.c_str(), iter, itoy), true);
        TH1D* hreco_ref = clone_hist(h_reco_total, Form("%s_reco_ref_%d_%d", cdef.tag.c_str(), iter, itoy));
        TH1D* htruth_ref = clone_hist(h_truth_total, Form("%s_truth_ref_%d_%d", cdef.tag.c_str(), iter, itoy));
        RooUnfoldResponse response_toy(hreco_ref, htruth_ref, hresp_toy, Form("%s_response_toy_%d_%d", cdef.tag.c_str(), iter, itoy), "");
        IterMetricUtils::UnfoldResult r =
          IterMetricUtils::run_full_chain(&response_toy, cdef.input, hp_toy, he_toy, iter,
                                          Form("%s_mc_iter%d_toy%d", cdef.tag.c_str(), iter, itoy));
        accumulate_rms(sum, sumsq, r.final);
        delete r.final;
        delete hreco_ref;
        delete htruth_ref;
        delete hresp_toy;
        delete hp_toy;
        delete he_toy;
      }
      mc_rms[iter] = rms_from_sums(sum, sumsq, n_toys);
    }

    const int n_metric_bins = max_iter - 1;
    TH1D* h_iter = new TH1D(Form("%s_h_iter_variation_scalar", cdef.tag.c_str()), ";Iteration N;Metric", n_metric_bins, 0.5, max_iter - 0.5);
    TH1D* h_data = new TH1D(Form("%s_h_data_stat_scalar", cdef.tag.c_str()), ";Iteration N;Metric", n_metric_bins, 0.5, max_iter - 0.5);
    TH1D* h_mc = new TH1D(Form("%s_h_mc_stat_scalar", cdef.tag.c_str()), ";Iteration N;Metric", n_metric_bins, 0.5, max_iter - 0.5);
    TH1D* h_total = new TH1D(Form("%s_h_total_metric_scalar", cdef.tag.c_str()), ";Iteration N;Metric", n_metric_bins, 0.5, max_iter - 0.5);
    TH2D* h_total_bin = new TH2D(Form("%s_h_total_metric_bin", cdef.tag.c_str()), ";Iteration N;Truth bin;Fractional uncertainty",
                                 n_metric_bins, 0.5, max_iter - 0.5, nb_truth, 0.5, nb_truth + 0.5);
    const double scale = 1.0 / std::sqrt(static_cast<double>(last_active_bin - first_active_bin + 1));

    for (int iter = 1; iter < max_iter; ++iter) {
      std::vector<double> vf_iter(nb_truth, -1.0), vf_data(nb_truth, -1.0), vf_mc(nb_truth, -1.0), vf_total(nb_truth, -1.0);
      for (int ib = 1; ib <= nb_truth; ++ib) {
        const double nom = nominal[iter]->GetBinContent(ib);
        const double next = nominal[iter + 1]->GetBinContent(ib);
        const double a = fractional_from_absolute(std::abs(next - nom), nom);
        const double b = fractional_from_absolute(data_rms[iter][ib - 1], nom);
        const double d = fractional_from_absolute(mc_rms[iter][ib - 1], nom);
        if (a >= 0.0) vf_iter[ib - 1] = a;
        if (b >= 0.0) vf_data[ib - 1] = b;
        if (d >= 0.0) vf_mc[ib - 1] = d;
        if (a >= 0.0 && b >= 0.0 && d >= 0.0) vf_total[ib - 1] = std::sqrt(a * a + b * b + d * d);
        h_total_bin->SetBinContent(iter, ib, vf_total[ib - 1] > 0.0 ? vf_total[ib - 1] : 0.0);
      }
      h_iter->SetBinContent(iter, scale * quadrature_sum(vf_iter, first_active_bin, last_active_bin));
      h_data->SetBinContent(iter, scale * quadrature_sum(vf_data, first_active_bin, last_active_bin));
      h_mc->SetBinContent(iter, scale * quadrature_sum(vf_mc, first_active_bin, last_active_bin));
      h_total->SetBinContent(iter, scale * quadrature_sum(vf_total, first_active_bin, last_active_bin));
    }

    const int best_iter = first_minimum_bin(h_total);
    draw_metric(h_iter, h_data, h_mc, h_total, best_iter, cdef.label.c_str(),
                Form("%s/%s_total_metric.pdf", outdir, cdef.tag.c_str()));
    std::vector<TH1D*> overlay;
    for (int iter = 1; iter <= std::min(max_iter, 10); ++iter) overlay.push_back(nominal[iter]);
    draw_unfold_overlay(overlay, h_truth_total, Form("%s/%s_iterations_vs_prior_unit_area.pdf", outdir, cdef.tag.c_str()), cdef.tag.c_str());

    fout->cd();
    cdef.input->Write(Form("%s_input_reco", cdef.tag.c_str()));
    h_iter->Write();
    h_data->Write();
    h_mc->Write();
    h_total->Write();
    h_total_bin->Write();
    TParameter<int>(Form("%s_selected_iter_total_metric", cdef.tag.c_str()), best_iter).Write();

    std::cout << cdef.tag << " best=" << best_iter
              << " total@1=" << h_total->GetBinContent(1)
              << " total@2=" << h_total->GetBinContent(2)
              << " total@8=" << h_total->GetBinContent(8)
              << " tail reco b6=" << cdef.input->GetBinContent(6)
              << " b7=" << cdef.input->GetBinContent(7)
              << std::endl;

    for (TH1D* h : nominal) delete h;
    delete h_iter;
    delete h_data;
    delete h_mc;
    delete h_total;
    delete h_total_bin;
  }
}

void cent3ReplayToy(const int n_toys = 1000,
                    const int max_iter = 20)
{
  gStyle->SetOptStat(0);
  const char* outdir = "plots/cent3_replay";
  gSystem->mkdir("plots", true);
  gSystem->mkdir(outdir, true);

  TFile* fun = TFile::Open("../Unfolding/unfolding_output_dijet0_ptrecoweight0.root", "READ");
  TFile* fdata = TFile::Open("../HistMaker/inputdatarecohist_jet_isMB0_dijet0.root", "READ");
  if (!fun || fun->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "Failed to open real Cent3 inputs" << std::endl;
    return;
  }

  TH1D* h_data = static_cast<TH1D*>(fdata->Get("h_sub_jet_pt_calib_cent_3"));
  TH1D* h_reco_total = static_cast<TH1D*>(fun->Get("h_reco_total_cent3_nominal"));
  TH1D* h_truth_total = static_cast<TH1D*>(fun->Get("h_truth_total_cent3_nominal"));
  TH1D* h_purity = static_cast<TH1D*>(fun->Get("h_purity_cent3_nominal"));
  TH1D* h_eff = static_cast<TH1D*>(fun->Get("h_efficiency_cent3_nominal"));
  TH2D* h_response2d = static_cast<TH2D*>(fun->Get("h_response_cent3_nominal"));
  RooUnfoldResponse* response = static_cast<RooUnfoldResponse*>(fun->Get("response_cent3_nominal"));
  if (!h_data || !h_reco_total || !h_truth_total || !h_purity || !h_eff || !h_response2d || !response) {
    std::cerr << "Missing real Cent3 inputs" << std::endl;
    return;
  }

  TH1D* smooth = clone_hist(h_reco_total, "smooth_scaled_input");
  const double data_low = h_data->Integral(1, 5);
  const double mc_low = h_reco_total->Integral(1, 5);
  if (mc_low > 0.0) smooth->Scale(data_low / mc_low);
  for (int ib = 1; ib <= smooth->GetNbinsX(); ++ib) smooth->SetBinError(ib, std::sqrt(std::max(0.0, smooth->GetBinContent(ib))));

  TH1D* real = clone_hist(h_data, "real_cent3_input");
  TH1D* tail_shape = clone_hist(smooth, "smooth_with_real_cent3_tail_input");
  tail_shape->SetBinContent(6, h_data->GetBinContent(6));
  tail_shape->SetBinError(6, h_data->GetBinError(6));
  tail_shape->SetBinContent(7, h_data->GetBinContent(7));
  tail_shape->SetBinError(7, h_data->GetBinError(7));

  std::vector<CaseDef> cases = {
    {"smooth_scaled", "smooth scaled reco input", smooth},
    {"real_cent3", "real Cent3 reco input", real},
    {"smooth_real_tail", "smooth input + real b6/b7 tail", tail_shape}
  };

  draw_input_compare(cases, h_reco_total, Form("%s/reco_input_shape_compare.pdf", outdir));

  TFile* fout = TFile::Open("cent3ReplayToy.root", "RECREATE");
  h_reco_total->Write("real_h_reco_total_cent3_nominal");
  h_truth_total->Write("real_h_truth_total_cent3_nominal");
  h_purity->Write("real_h_purity_cent3_nominal");
  h_eff->Write("real_h_efficiency_cent3_nominal");
  h_response2d->Write("real_h_response_cent3_nominal");

  for (const CaseDef& cdef : cases) {
    run_case(cdef, response, h_purity, h_eff, h_reco_total, h_truth_total, h_response2d,
             max_iter, n_toys, 3, 8, outdir, fout);
  }

  fout->Close();
  delete smooth;
  delete real;
  delete tail_shape;
  fun->Close();
  fdata->Close();
}
