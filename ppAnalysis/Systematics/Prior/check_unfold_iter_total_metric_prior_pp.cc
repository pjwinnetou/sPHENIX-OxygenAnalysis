// Prior(unit) iteration selection (total-metric) for the pp analysis.
//
// Mirrors check_unfold_iter_total_metric_jer_pp.cc structure; reads the
// Prior(unit) unfolding output and the nominal data hist.
//
// Input : unfolding_output_prior_unit_pp.root  (response, purity, efficiency)
//         HistMaker/inputdatarecohist_pp.root  (nominal h_sub_jet_pt_calib)
// Output: itertotal_prior_unit_pp_bin{first}to{last}.root
//   - TParameter<int>("selected_iter_total_metric_pp", best_iter)
//   PDF: plots_unfolding_itertotal_prior_unit_pp/{range}/c_total_metric_pp.pdf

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

#include "../../Unfolding/pp_unfolding_utils.h"
#include "../pp_sys_paths.h"

namespace
{
using namespace PPUnfolding;

TH1D* clone_hist(TH1D* h, const char* name) { TH1D* o = (TH1D*)h->Clone(name); o->SetDirectory(nullptr); return o; }
TH2D* clone_hist2(TH2D* h, const char* name) { TH2D* o = (TH2D*)h->Clone(name); o->SetDirectory(nullptr); return o; }
void zero_bin_errors(TH1D* h) { if (!h) return; for (int ib = 1; ib <= h->GetNbinsX(); ++ib) h->SetBinError(ib, 0.0); }

TH1D* make_unfold_input(TH1D* hdata, TH1D* hpurity, const char* name)
{
  TH1D* hout = clone_hist(hdata, name);
  hout->Multiply(hpurity);
  return hout;
}

TH1D* run_full_chain(RooUnfoldResponse* response, TH1D* hdata, TH1D* hpurity,
                     TH1D* hefficiency, int iter, const std::string& tag)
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
  delete hpur; delete heff; delete hinput; delete hstage;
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

double gauss_fluc(const double mean, const double sigma, TRandom3& rng)
{ return (sigma > 0.0) ? std::max(0.0, rng.Gaus(mean, sigma)) : std::max(0.0, mean); }

TH1D* fluctuate_hist_gaussian(TH1D* h, TRandom3& rng, const char* name, const bool clamp = false)
{
  TH1D* out = clone_hist(h, name);
  for (int ib = 1; ib <= out->GetNbinsX(); ++ib) {
    double v = gauss_fluc(h->GetBinContent(ib), h->GetBinError(ib), rng);
    if (clamp) v = std::min(1.0, std::max(0.0, v));
    out->SetBinContent(ib, v); out->SetBinError(ib, 0.0);
  }
  return out;
}

TH2D* fluctuate_hist2_gaussian(TH2D* h, TRandom3& rng, const char* name)
{
  TH2D* out = clone_hist2(h, name);
  for (int ix = 1; ix <= out->GetNbinsX(); ++ix)
    for (int iy = 1; iy <= out->GetNbinsY(); ++iy) {
      out->SetBinContent(ix, iy, gauss_fluc(h->GetBinContent(ix, iy), h->GetBinError(ix, iy), rng));
      out->SetBinError(ix, iy, 0.0);
    }
  return out;
}

void accumulate_rms(std::vector<double>& sum, std::vector<double>& sumsq, const TH1D* h)
{ for (int ib = 1; ib <= h->GetNbinsX(); ++ib) { double v = h->GetBinContent(ib); sum[ib-1] += v; sumsq[ib-1] += v*v; } }

std::vector<double> rms_from_sums(const std::vector<double>& sum, const std::vector<double>& sumsq, int n)
{
  std::vector<double> rms(sum.size(), 0.0);
  if (n <= 0) return rms;
  for (size_t i = 0; i < sum.size(); ++i) {
    const double m = sum[i] / n;
    const double m2 = sumsq[i] / n;
    rms[i] = std::sqrt(std::max(0.0, m2 - m*m));
  }
  return rms;
}

double frac(const double abs_unc, const double nom)
{ return (std::isfinite(nom) && std::abs(nom) > 0.0) ? abs_unc / std::abs(nom) : -1.0; }

double quad_sum(const std::vector<double>& v, int lo, int hi)
{ double s = 0; for (int ib = lo; ib <= hi; ++ib) if (std::isfinite(v[ib-1]) && v[ib-1] >= 0) s += v[ib-1]*v[ib-1]; return std::sqrt(s); }

int first_minimum_bin(TH1D* h)
{
  double mn = std::numeric_limits<double>::infinity(); int mb = 1;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
    double v = h->GetBinContent(ib);
    if (std::isfinite(v) && v >= 0 && v < mn) { mn = v; mb = ib; }
  }
  return mb;
}

void style_h(TH1D* h, int c, int m = 20)
{ h->SetLineColor(c); h->SetMarkerColor(c); h->SetMarkerStyle(m); h->SetMarkerSize(1.0); h->SetLineWidth(2); }

TH1D* normalized_clone(TH1D* h, const char* nm, double s)
{ TH1D* o = clone_hist(h, nm); if (s > 0) o->Scale(s); for (int ib = 1; ib <= o->GetNbinsX(); ++ib) o->SetBinError(ib, 0.0); return o; }

void draw_scalar(TH1D* hi, TH1D* hd, TH1D* hm, TH1D* ht, int best, const char* out)
{
  TCanvas* c = new TCanvas(Form("c_%s", ht->GetName()), "", 800, 650);
  c->SetTopMargin(0.08); c->SetBottomMargin(0.13); c->SetLeftMargin(0.15); c->SetRightMargin(0.05); c->SetTicks(1, 1);
  style_h(hi, kBlue + 1, 20); style_h(hd, kRed + 1, 24); style_h(hm, kGreen + 2, 25); style_h(ht, kBlack, 21);
  const double ym = std::max({hi->GetMaximum(), hd->GetMaximum(), hm->GetMaximum(), ht->GetMaximum()});
  ht->SetTitle(""); ht->GetXaxis()->SetTitle("n_{iter}"); ht->GetYaxis()->SetTitle("#sqrt{#Sigma#sigma^{2}}");
  ht->GetXaxis()->CenterTitle(); ht->GetYaxis()->CenterTitle();
  ht->GetXaxis()->SetTitleSize(0.05); ht->GetYaxis()->SetTitleSize(0.05); ht->GetYaxis()->SetTitleOffset(1.35);
  ht->GetYaxis()->SetRangeUser(0.0, std::max(1e-6, 1.35 * ym));
  ht->GetXaxis()->SetRangeUser(0.5, 10.0);
  ht->Draw("PL"); hi->Draw("PL SAME"); hd->Draw("PL SAME"); hm->Draw("PL SAME");
  TLegend* leg = new TLegend(0.28, 0.64, 0.55, 0.84); SetLegendStyle(leg); leg->SetTextSize(0.034);
  leg->AddEntry(ht, "#sigma_{tot}", "lep"); leg->AddEntry(hi, "#delta_{iter}", "lep");
  leg->AddEntry(hd, "#sigma_{data}", "lep"); leg->AddEntry(hm, "#sigma_{MC}", "lep"); leg->Draw();
  drawText("#bf{#it{sPHENIX}} Internal",                  0.65, 0.87, 1, 24);
  drawText("p+p #sqrt{#it{s}} = 200 GeV",                 0.65, 0.81, 1, 22);
  drawText("|#eta| < 0.7",                                0.65, 0.75, 1, 18);
  drawText(Form("Prior(unit), N_{iter}^{best} = %d", best), 0.65, 0.69, 1, 18);
  c->SaveAs(out);
  delete c;
}
}

void check_unfold_iter_total_metric_prior_pp(const int first_active_bin = 3,
                                             const int last_active_bin = 9,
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
  const std::string plot_root_dir = "plots_unfolding_itertotal_prior_unit_pp";
  const std::string plot_dir = plot_root_dir + "/" + range_label;
  const std::string out_root = Form("itertotal_prior_unit_pp_%s.root", range_label.c_str());
  gSystem->mkdir(plot_root_dir.c_str(), true);
  gSystem->mkdir(plot_dir.c_str(), true);

  TFile* fnom = TFile::Open("unfolding_output_prior_unit_pp.root", "READ");
  TFile* fdata = TFile::Open(PPSysPaths::data_hist_path(), "READ");
  if (!fnom || fnom->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "check_unfold_iter_total_metric_prior_pp: failed to open inputs" << std::endl;
    return;
  }

  TH1D* h_data_input  = static_cast<TH1D*>(fdata->Get(data_hist_name()));
  TH1D* h_purity      = static_cast<TH1D*>(fnom->Get("h_purity"));
  TH1D* h_efficiency  = static_cast<TH1D*>(fnom->Get("h_efficiency"));
  TH2D* h_response2d  = static_cast<TH2D*>(fnom->Get("h_response"));
  TH1D* h_reco_total  = static_cast<TH1D*>(fnom->Get("h_reco_total"));
  TH1D* h_truth_total = static_cast<TH1D*>(fnom->Get("h_truth_total"));
  RooUnfoldResponse* response_nominal = static_cast<RooUnfoldResponse*>(fnom->Get("response"));
  if (!h_data_input || !h_purity || !h_efficiency || !h_response2d || !h_reco_total || !h_truth_total || !response_nominal) {
    std::cerr << "Missing Prior(unit) iteration-metric pp inputs" << std::endl;
    fnom->Close(); fdata->Close(); return;
  }

  TFile* fout = TFile::Open(out_root.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) { fnom->Close(); fdata->Close(); return; }

  TRandom3 rng_data(rng_seed);
  TRandom3 rng_mc(rng_seed + 1000);

  std::vector<TH1D*> h_nominal(max_iterations + 1, nullptr);
  for (int iter = 1; iter <= max_iterations; ++iter)
    h_nominal[iter] = run_full_chain(response_nominal, h_data_input, h_purity, h_efficiency, iter,
                                     Form("prior_unit_pp_nominal_iter%d", iter));

  std::vector<std::vector<double>> data_rms_abs(max_iterations + 1, std::vector<double>(n_ptbinjet_truth, 0.0));
  for (int iter = 1; iter <= max_iterations; ++iter) {
    std::vector<double> sum(n_ptbinjet_truth, 0.0), sumsq(n_ptbinjet_truth, 0.0);
    for (int itoy = 0; itoy < n_data_toys; ++itoy) {
      TH1D* htoy = fluctuate_data_poisson(h_data_input, rng_data,
                                          Form("h_data_toy_prior_unit_pp_iter%d_toy%d", iter, itoy));
      TH1D* htoy_final = run_full_chain(response_nominal, htoy, h_purity, h_efficiency, iter,
                                        Form("prior_unit_pp_data_toy_iter%d_toy%d", iter, itoy));
      accumulate_rms(sum, sumsq, htoy_final);
      delete htoy_final; delete htoy;
    }
    data_rms_abs[iter] = rms_from_sums(sum, sumsq, n_data_toys);
  }

  std::vector<std::vector<double>> mc_rms_abs(max_iterations + 1, std::vector<double>(n_ptbinjet_truth, 0.0));
  for (int iter = 1; iter <= max_iterations; ++iter) {
    std::vector<double> sum(n_ptbinjet_truth, 0.0), sumsq(n_ptbinjet_truth, 0.0);
    for (int itoy = 0; itoy < n_mc_toys; ++itoy) {
      TH2D* h_response_toy = fluctuate_hist2_gaussian(h_response2d, rng_mc,
                                                      Form("h_response_toy_prior_unit_pp_iter%d_toy%d", iter, itoy));
      TH1D* h_purity_toy = fluctuate_hist_gaussian(h_purity, rng_mc,
                                                   Form("h_purity_toy_prior_unit_pp_iter%d_toy%d", iter, itoy), true);
      TH1D* h_eff_toy = fluctuate_hist_gaussian(h_efficiency, rng_mc,
                                                Form("h_eff_toy_prior_unit_pp_iter%d_toy%d", iter, itoy), true);
      TH1D* h_reco_ref = clone_hist(h_reco_total, Form("h_reco_ref_prior_unit_pp_iter%d_toy%d", iter, itoy));
      TH1D* h_truth_ref = clone_hist(h_truth_total, Form("h_truth_ref_prior_unit_pp_iter%d_toy%d", iter, itoy));
      RooUnfoldResponse* response_toy = new RooUnfoldResponse(h_reco_ref, h_truth_ref, h_response_toy,
                                                              Form("response_toy_prior_unit_pp_iter%d_toy%d", iter, itoy), "");
      TH1D* htoy_final = run_full_chain(response_toy, h_data_input, h_purity_toy, h_eff_toy, iter,
                                        Form("prior_unit_pp_mc_toy_iter%d_toy%d", iter, itoy));
      accumulate_rms(sum, sumsq, htoy_final);
      delete htoy_final; delete response_toy; delete h_reco_ref; delete h_truth_ref;
      delete h_response_toy; delete h_purity_toy; delete h_eff_toy;
    }
    mc_rms_abs[iter] = rms_from_sums(sum, sumsq, n_mc_toys);
  }

  TH1D* h_iter_scalar  = new TH1D("h_iter_variation_scalar_pp", ";Iteration N;Quadrature sum over active bins",
                                  max_iterations - 1, 0.5, max_iterations - 0.5);
  TH1D* h_data_scalar  = new TH1D("h_data_stat_scalar_pp",     ";Iteration N;Quadrature sum over active bins",
                                  max_iterations - 1, 0.5, max_iterations - 0.5);
  TH1D* h_mc_scalar    = new TH1D("h_mc_stat_scalar_pp",       ";Iteration N;Quadrature sum over active bins",
                                  max_iterations - 1, 0.5, max_iterations - 0.5);
  TH1D* h_total_scalar = new TH1D("h_total_metric_scalar_pp",  ";Iteration N;Quadrature sum over active bins",
                                  max_iterations - 1, 0.5, max_iterations - 0.5);
  h_iter_scalar->SetDirectory(nullptr); h_data_scalar->SetDirectory(nullptr);
  h_mc_scalar->SetDirectory(nullptr);   h_total_scalar->SetDirectory(nullptr);

  for (int iter = 1; iter < max_iterations; ++iter) {
    std::vector<double> ifr(n_ptbinjet_truth, -1.0), dfr(n_ptbinjet_truth, -1.0), mfr(n_ptbinjet_truth, -1.0), tfr(n_ptbinjet_truth, -1.0);
    for (int ib = 1; ib <= n_ptbinjet_truth; ++ib) {
      const double nom = h_nominal[iter]->GetBinContent(ib);
      const double nxt = h_nominal[iter + 1]->GetBinContent(ib);
      const double a = frac(std::abs(nxt - nom), nom);
      const double b = frac(data_rms_abs[iter][ib - 1], nom);
      const double c = frac(mc_rms_abs[iter][ib - 1], nom);
      if (a >= 0) ifr[ib - 1] = a;
      if (b >= 0) dfr[ib - 1] = b;
      if (c >= 0) mfr[ib - 1] = c;
      if (a >= 0 && b >= 0 && c >= 0) tfr[ib - 1] = std::sqrt(a*a + b*b + c*c);
    }
    h_iter_scalar->SetBinContent(iter,  quad_sum(ifr, first_active_bin, last_bin_use));
    h_data_scalar->SetBinContent(iter,  quad_sum(dfr, first_active_bin, last_bin_use));
    h_mc_scalar->SetBinContent(iter,    quad_sum(mfr, first_active_bin, last_bin_use));
    h_total_scalar->SetBinContent(iter, quad_sum(tfr, first_active_bin, last_bin_use));
  }

  const int selected_iter = first_minimum_bin(h_total_scalar);
  std::cout << "Prior(unit) total-metric selection pp (bins " << first_active_bin << "-" << last_bin_use
            << ") = " << selected_iter << std::endl;

  fout->cd();
  h_iter_scalar->Write(); h_data_scalar->Write(); h_mc_scalar->Write(); h_total_scalar->Write();
  TParameter<int>("selected_iter_total_metric_pp", selected_iter).Write();
  TParameter<int>("active_first_bin_pp", first_active_bin).Write();
  TParameter<int>("active_last_bin_pp", last_bin_use).Write();
  TParameter<int>("n_data_toys_pp", n_data_toys).Write();
  TParameter<int>("n_mc_toys_pp", n_mc_toys).Write();
  fout->Close();

  const int nb = std::max(1, last_bin_use - first_active_bin + 1);
  const double s = 1.0 / std::sqrt((double)nb);
  TH1D* hi = normalized_clone(h_iter_scalar,  "h_iter_variation_scalar_pp_norm", s);
  TH1D* hd = normalized_clone(h_data_scalar,  "h_data_stat_scalar_pp_norm",      s);
  TH1D* hm = normalized_clone(h_mc_scalar,    "h_mc_stat_scalar_pp_norm",        s);
  TH1D* ht = normalized_clone(h_total_scalar, "h_total_metric_scalar_pp_norm",   s);
  draw_scalar(hi, hd, hm, ht, selected_iter, Form("%s/c_total_metric_pp.pdf", plot_dir.c_str()));

  delete hi; delete hd; delete hm; delete ht;
  delete h_iter_scalar; delete h_data_scalar; delete h_mc_scalar; delete h_total_scalar;
  for (int iter = 1; iter <= max_iterations; ++iter) delete h_nominal[iter];
  fdata->Close(); fnom->Close();
  std::cout << "Wrote " << out_root << std::endl;
}
