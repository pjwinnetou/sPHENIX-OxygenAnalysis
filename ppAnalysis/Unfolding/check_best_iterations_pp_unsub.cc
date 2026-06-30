#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TParameter.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "pp_unfolding_utils_unsub.h"

namespace
{
using namespace PPUnfoldingUnsub;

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

void zero_bin_errors(TH1D* h)
{
  if (!h) return;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) h->SetBinError(ib, 0.0);
}

TH1D* make_unfold_input(TH1D* hdata, TH1D* hpurity, const char* name)
{
  TH1D* hout = clone_hist(hdata, name);
  hout->Multiply(hpurity);
  return hout;
}

TH1D* run_full_chain(RooUnfoldResponse* response,
                     TH1D* hdata,
                     TH1D* hpurity,
                     TH1D* hefficiency,
                     int iter,
                     const std::string& tag)
{
  TH1D* hpur = clone_hist(hpurity, Form("hpur_%s", tag.c_str()));
  TH1D* heff = clone_hist(hefficiency, Form("heff_%s", tag.c_str()));
  zero_bin_errors(hpur);
  zero_bin_errors(heff);

  TH1D* hinput = make_unfold_input(hdata, hpur, Form("hinput_%s", tag.c_str()));
  RooUnfoldBayes unfold(response, hinput, iter);
  unfold.SetVerbose(0);
  TH1D* hstage = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
  hstage->SetDirectory(nullptr);

  TH1D* hfinal = clone_hist(hstage, Form("h_final_%s", tag.c_str()));
  hfinal->Divide(heff);

  delete hpur;
  delete heff;
  delete hinput;
  delete hstage;
  return hfinal;
}

TH1D* fluctuate_data_poisson(TH1D* h, TRandom3& rng, const char* name)
{
  TH1D* out = clone_hist(h, name);
  for (int ib = 1; ib <= out->GetNbinsX(); ++ib) {
    const double mean = std::max(0.0, h->GetBinContent(ib));
    const double val = static_cast<double>(rng.PoissonD(mean));
    out->SetBinContent(ib, val);
    out->SetBinError(ib, std::sqrt(val));
  }
  return out;
}

double gaussian_bin_fluctuation(const double mean, const double sigma, TRandom3& rng)
{
  if (!(sigma > 0.0)) return std::max(0.0, mean);
  return std::max(0.0, rng.Gaus(mean, sigma));
}

TH1D* fluctuate_hist_gaussian(TH1D* h, TRandom3& rng, const char* name, const bool clamp_unit_interval = false)
{
  TH1D* out = clone_hist(h, name);
  for (int ib = 1; ib <= out->GetNbinsX(); ++ib) {
    double val = gaussian_bin_fluctuation(h->GetBinContent(ib), h->GetBinError(ib), rng);
    if (clamp_unit_interval) val = std::min(1.0, std::max(0.0, val));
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
      const double val = gaussian_bin_fluctuation(h->GetBinContent(ix, iy), h->GetBinError(ix, iy), rng);
      out->SetBinContent(ix, iy, val);
      out->SetBinError(ix, iy, 0.0);
    }
  }
  return out;
}

void accumulate_rms_vectors(std::vector<double>& sum, std::vector<double>& sumsq, const TH1D* h)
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

double fractional_from_absolute(const double abs_unc, const double nominal)
{
  return (std::isfinite(nominal) && std::abs(nominal) > 0.0) ? abs_unc / std::abs(nominal) : -1.0;
}

double quadrature_sum_over_bins(const std::vector<double>& values, const int first_bin, const int last_bin)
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

void style_hist(TH1D* h, const int color, const int marker = 20)
{
  h->SetLineColor(color);
  h->SetMarkerColor(color);
  h->SetMarkerStyle(marker);
  h->SetMarkerSize(1.0);
  h->SetLineWidth(2);
}

TH1D* normalized_clone(TH1D* h, const char* newname, const double scale)
{
  TH1D* out = clone_hist(h, newname);
  if (scale > 0.0) out->Scale(scale);
  for (int ib = 1; ib <= out->GetNbinsX(); ++ib) out->SetBinError(ib, 0.0);
  return out;
}

void draw_scalar_metrics(TH1D* h_iter, TH1D* h_data, TH1D* h_mc, TH1D* h_total,
                         const int best_iter, const char* outname)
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
  h_total->GetXaxis()->SetRangeUser(0.5, 10.0);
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
  drawText("p+p #sqrt{#it{s}} = 200 GeV (unsub)", xpos, ypos - ydiff, 1, 22);
  drawText("|#eta| < 0.7", xpos, ypos - 2 * ydiff, 1, 18);
  drawText(Form("N_{iter}^{best} = %d", best_iter), xpos, ypos - 3 * ydiff, 1, 18);

  c->SaveAs(outname);
  delete c;
}
}

void check_best_iterations_pp_unsub(const int first_active_bin = 1,
                              const int last_active_bin = -1,
                              const int n_data_toys = 1000,
                              const int n_mc_toys = 1000,
                              const int max_iterations = 20,
                              const int rng_seed = 12345)
{
  gStyle->SetOptStat(0);

  const int last_bin_use = (last_active_bin > 0) ? std::min(last_active_bin, n_ptbinjet_truth) : n_ptbinjet_truth;
  const std::string range_label = (first_active_bin == 1 && last_bin_use == n_ptbinjet_truth)
                                    ? "fullrange"
                                    : Form("bin%dto%d", first_active_bin, last_bin_use);
  const std::string plot_root_dir = "plots_unfolding_itertotal_pp_unsub";
  const std::string plot_dir = plot_root_dir + "/" + range_label;
  const std::string out_root = Form("itertotal_pp_unsub_%s.root", range_label.c_str());
  gSystem->mkdir(plot_root_dir.c_str(), true);
  gSystem->mkdir(plot_dir.c_str(), true);

  TFile* fnom = TFile::Open(nominal_output_path(), "READ");
  TFile* fdata = TFile::Open(data_hist_path(), "READ");
  if (!fnom || fnom->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "Failed to open inputs for pp total iteration metric" << std::endl;
    return;
  }

  TH1D* h_data_input = static_cast<TH1D*>(fdata->Get(data_hist_name()));
  TH1D* h_purity = static_cast<TH1D*>(fnom->Get("h_purity"));
  TH1D* h_efficiency = static_cast<TH1D*>(fnom->Get("h_efficiency"));
  TH2D* h_response2d = static_cast<TH2D*>(fnom->Get("h_response"));
  TH1D* h_reco_total = static_cast<TH1D*>(fnom->Get("h_reco_total"));
  TH1D* h_truth_total = static_cast<TH1D*>(fnom->Get("h_truth_total"));
  RooUnfoldResponse* response_nominal = static_cast<RooUnfoldResponse*>(fnom->Get("response"));
  if (!h_data_input || !h_purity || !h_efficiency || !h_response2d || !h_reco_total || !h_truth_total || !response_nominal) {
    std::cerr << "Missing pp iteration-metric inputs" << std::endl;
    if (fnom) fnom->Close();
    if (fdata) fdata->Close();
    return;
  }

  TFile* fout = TFile::Open(out_root.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create output file " << out_root << std::endl;
    fnom->Close();
    fdata->Close();
    return;
  }

  TRandom3 rng_data(rng_seed);
  TRandom3 rng_mc(rng_seed + 1000);

  std::vector<TH1D*> h_nominal(max_iterations + 1, nullptr);
  for (int iter = 1; iter <= max_iterations; ++iter) {
    h_nominal[iter] = run_full_chain(response_nominal, h_data_input, h_purity, h_efficiency, iter,
                                     Form("pp_nominal_iter%d", iter));
  }

  std::vector<std::vector<double>> data_rms_abs(max_iterations + 1, std::vector<double>(n_ptbinjet_truth, 0.0));
  for (int iter = 1; iter <= max_iterations; ++iter) {
    std::vector<double> sum(n_ptbinjet_truth, 0.0);
    std::vector<double> sumsq(n_ptbinjet_truth, 0.0);
    for (int itoy = 0; itoy < n_data_toys; ++itoy) {
      TH1D* htoy = fluctuate_data_poisson(h_data_input, rng_data,
                                          Form("h_data_toy_pp_iter%d_toy%d", iter, itoy));
      TH1D* htoy_final = run_full_chain(response_nominal, htoy, h_purity, h_efficiency, iter,
                                        Form("pp_data_toy_iter%d_toy%d", iter, itoy));
      accumulate_rms_vectors(sum, sumsq, htoy_final);
      delete htoy_final;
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
                                                      Form("h_response_toy_pp_iter%d_toy%d", iter, itoy));
      TH1D* h_purity_toy = fluctuate_hist_gaussian(h_purity, rng_mc,
                                                   Form("h_purity_toy_pp_iter%d_toy%d", iter, itoy), true);
      TH1D* h_eff_toy = fluctuate_hist_gaussian(h_efficiency, rng_mc,
                                                Form("h_eff_toy_pp_iter%d_toy%d", iter, itoy), true);
      TH1D* h_reco_ref = clone_hist(h_reco_total, Form("h_reco_ref_pp_iter%d_toy%d", iter, itoy));
      TH1D* h_truth_ref = clone_hist(h_truth_total, Form("h_truth_ref_pp_iter%d_toy%d", iter, itoy));
      RooUnfoldResponse* response_toy = new RooUnfoldResponse(h_reco_ref, h_truth_ref, h_response_toy,
                                                              Form("response_toy_pp_iter%d_toy%d", iter, itoy), "");
      TH1D* htoy_final = run_full_chain(response_toy, h_data_input, h_purity_toy, h_eff_toy, iter,
                                        Form("pp_mc_toy_iter%d_toy%d", iter, itoy));
      accumulate_rms_vectors(sum, sumsq, htoy_final);

      delete htoy_final;
      delete response_toy;
      delete h_reco_ref;
      delete h_truth_ref;
      delete h_response_toy;
      delete h_purity_toy;
      delete h_eff_toy;
    }
    mc_rms_abs[iter] = rms_from_sums(sum, sumsq, n_mc_toys);
  }

  TH1D* h_iter_scalar = new TH1D("h_iter_variation_scalar_pp",
                                 ";Iteration N;Quadrature sum over active bins",
                                 max_iterations - 1, 0.5, max_iterations - 0.5);
  TH1D* h_data_scalar = new TH1D("h_data_stat_scalar_pp",
                                 ";Iteration N;Quadrature sum over active bins",
                                 max_iterations - 1, 0.5, max_iterations - 0.5);
  TH1D* h_mc_scalar = new TH1D("h_mc_stat_scalar_pp",
                               ";Iteration N;Quadrature sum over active bins",
                               max_iterations - 1, 0.5, max_iterations - 0.5);
  TH1D* h_total_scalar = new TH1D("h_total_metric_scalar_pp",
                                  ";Iteration N;Quadrature sum over active bins",
                                  max_iterations - 1, 0.5, max_iterations - 0.5);
  TH2D* h_iter_bin = new TH2D("h_iter_variation_bin_pp",
                              ";Iteration N;Truth bin;Fractional uncertainty",
                              max_iterations - 1, 0.5, max_iterations - 0.5,
                              n_ptbinjet_truth, 0.5, n_ptbinjet_truth + 0.5);
  TH2D* h_data_bin = new TH2D("h_data_stat_bin_pp",
                              ";Iteration N;Truth bin;Fractional uncertainty",
                              max_iterations - 1, 0.5, max_iterations - 0.5,
                              n_ptbinjet_truth, 0.5, n_ptbinjet_truth + 0.5);
  TH2D* h_mc_bin = new TH2D("h_mc_stat_bin_pp",
                            ";Iteration N;Truth bin;Fractional uncertainty",
                            max_iterations - 1, 0.5, max_iterations - 0.5,
                            n_ptbinjet_truth, 0.5, n_ptbinjet_truth + 0.5);
  TH2D* h_total_bin = new TH2D("h_total_metric_bin_pp",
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

  const int selected_iter = first_minimum_bin(h_total_scalar);
  std::cout << "Total-metric selection for pp (active bins "
            << first_active_bin << "-" << last_bin_use
            << ") = " << selected_iter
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
  TParameter<int>("selected_iter_total_metric_pp_unsub", selected_iter).Write();
  TParameter<int>("active_first_bin_pp_unsub", first_active_bin).Write();
  TParameter<int>("active_last_bin_pp_unsub", last_bin_use).Write();
  TParameter<int>("n_data_toys_pp_unsub", n_data_toys).Write();
  TParameter<int>("n_mc_toys_pp_unsub", n_mc_toys).Write();
  fout->Close();

  const int nbins = std::max(1, last_bin_use - first_active_bin + 1);
  const double scale = 1.0 / std::sqrt(static_cast<double>(nbins));
  TH1D* h_iter_norm = normalized_clone(h_iter_scalar, "h_iter_variation_scalar_pp_norm", scale);
  TH1D* h_data_norm = normalized_clone(h_data_scalar, "h_data_stat_scalar_pp_norm", scale);
  TH1D* h_mc_norm = normalized_clone(h_mc_scalar, "h_mc_stat_scalar_pp_norm", scale);
  TH1D* h_total_norm = normalized_clone(h_total_scalar, "h_total_metric_scalar_pp_norm", scale);

  draw_scalar_metrics(h_iter_norm, h_data_norm, h_mc_norm, h_total_norm,
                      selected_iter, Form("%s/c_total_metric_pp.pdf", plot_dir.c_str()));

  delete h_iter_norm;
  delete h_data_norm;
  delete h_mc_norm;
  delete h_total_norm;
  delete h_iter_scalar;
  delete h_data_scalar;
  delete h_mc_scalar;
  delete h_total_scalar;
  delete h_iter_bin;
  delete h_data_bin;
  delete h_mc_bin;
  delete h_total_bin;
  for (int iter = 1; iter <= max_iterations; ++iter) delete h_nominal[iter];

  fdata->Close();
  fnom->Close();
}
