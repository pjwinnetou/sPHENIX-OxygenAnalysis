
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
#include "TParameter.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TVectorD.h"
#include <sys/wait.h>
#include <unistd.h>
#include <cstdio>

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/jettreesetup.h"
#include "../../Unfolding/unfold_iter_metric_utils.h"

namespace
{
  using namespace IterMetricUtils;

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
      const double mean  = sum[i] / static_cast<double>(ntoys);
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

  TH1D* normalized_clone(TH1D* h, const char* newname, const double scale)
  {
    TH1D* out = static_cast<TH1D*>(h->Clone(newname));
    out->SetDirectory(nullptr);
    if (scale > 0.0) out->Scale(scale);
    for (int ib = 1; ib <= out->GetNbinsX(); ++ib) out->SetBinError(ib, 0.0);
    return out;
  }

  void draw_scalar_metrics(TH1D* h_iter, TH1D* h_data, TH1D* h_mc, TH1D* h_total,
                           const char* centlabel, const char* outname,
                           const int first_bin, const int last_bin)
  {
    const int nbins = std::max(1, last_bin - first_bin + 1);
    const double scale = 1.0 / std::sqrt(static_cast<double>(nbins));
    TH1D* hi = normalized_clone(h_iter,  Form("%s_norm", h_iter->GetName()),  scale);
    TH1D* hd = normalized_clone(h_data,  Form("%s_norm", h_data->GetName()),  scale);
    TH1D* hm = normalized_clone(h_mc,    Form("%s_norm", h_mc->GetName()),    scale);
    TH1D* ht = normalized_clone(h_total, Form("%s_norm", h_total->GetName()), scale);

    TCanvas* c = new TCanvas(Form("c_%s", h_total->GetName()), "", 800, 650);
    c->SetTopMargin(0.08);
    c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.15);
    c->SetRightMargin(0.05);
    c->SetTicks(1, 1);

    auto style = [](TH1D* h, int col, int mkr) {
      h->SetLineColor(col); h->SetMarkerColor(col);
      h->SetMarkerStyle(mkr); h->SetMarkerSize(1.0); h->SetLineWidth(2);
    };
    style(hi, kBlue + 1, 20);
    style(hd, kRed  + 1, 24);
    style(hm, kGreen + 2, 25);
    style(ht, kBlack,    21);

    ht->SetTitle("");
    ht->GetXaxis()->SetTitle("n_{iter}");
    ht->GetYaxis()->SetTitle("#sqrt{#Sigma#sigma^{2}}");
    ht->GetXaxis()->CenterTitle();
    ht->GetYaxis()->CenterTitle();
    ht->GetXaxis()->SetTitleSize(0.05);
    ht->GetYaxis()->SetTitleSize(0.05);
    ht->GetYaxis()->SetTitleOffset(1.35);
    ht->GetYaxis()->SetRangeUser(0.0, 1.2);
    ht->GetXaxis()->SetRangeUser(0.5, 12);
    ht->Draw("PL");
    hi->Draw("PL SAME");
    hd->Draw("PL SAME");
    hm->Draw("PL SAME");

    TLegend* leg = new TLegend(0.28, 0.64, 0.55, 0.84);
    SetLegendStyle(leg);
    leg->SetTextSize(0.034);
    leg->AddEntry(ht, "#sigma_{tot}",  "lep");
    leg->AddEntry(hi, "#delta_{iter}", "lep");
    leg->AddEntry(hd, "#sigma_{data}", "lep");
    leg->AddEntry(hm, "#sigma_{MC}",   "lep");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal",       0.65, 0.87, 1, 24);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", 0.65, 0.81, 1, 22);
    drawText("Pythia8 + Hijing",                 0.65, 0.75, 1, 20);
    drawText(centlabel,                          0.65, 0.69, 1, 18);

    c->SaveAs(outname);
    delete c;
    delete hi; delete hd; delete hm; delete ht;
  }
}

void check_unfold_iter_total_metric_background(
    const int   first_active_bin  = 4,
    const int   last_active_bin   = 9,
    const int   n_data_toys       = 1000,
    const int   n_mc_toys         = 1000,
    const int   max_iterations    = 20,
    const int   rng_seed          = 12345,
    bool        applyDijetCut     = false)
{
  const int dijet_num = applyDijetCut ? 1 : 0;
  using namespace IterMetricUtils;

  gStyle->SetOptStat(0);
  const int last_bin_use = sanitize_last_bin(last_active_bin);
  const std::string range_label = metric_range_label(first_active_bin, last_bin_use);

  TFile* fnom = TFile::Open(
      Form("unfolding_output_background_dijet%d_ptrecoweight0.root", dijet_num), "READ");
  // bkgpuritysys data histograms
  TFile* fdata = TFile::Open(
      Form("../../HistMaker/inputdatarecohist_bkgpuritysys_jet_isMB0_dijet%d.root", dijet_num), "READ");

  if (!fnom || fnom->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "check_unfold_iter_total_metric_background: failed to open inputs" << std::endl;
    return;
  }

  const std::string out_root =
      Form("itertotal_background_dijet%d_ptrecoweight0_%s.root", dijet_num, range_label.c_str());
  const std::string plot_dir =
      Form("plots_unfolding_itertotal_background_dijet%d_ptrecoweight0/%s", dijet_num, range_label.c_str());
  gSystem->mkdir(plot_dir.c_str(), true);

  TFile* fout = TFile::Open(out_root.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "check_unfold_iter_total_metric_background: failed to create " << out_root << std::endl;
    fnom->Close(); fdata->Close();
    return;
  }

  TRandom3 rng_data(rng_seed);
  TRandom3 rng_mc(rng_seed + 1000);

  const char* cent_text[kSelections] = {"0-100%", "0-20%", "20-40%", "40-60%", "60-80%"};

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];

    for (int isel = 0; isel < kSelections; ++isel) {
      const std::string suffix = selection_suffix(isel);
      const std::string slabel = selection_label(isel);

      TH1D* h_data_input = nullptr;
      if (isel == 0) {
        TH1D* h = static_cast<TH1D*>(fdata->Get(Form("h_sub_jet_pt_calib_bkgpuritysys_cent_all_%s", rs)));
        if (h) h_data_input = static_cast<TH1D*>(h->Clone(Form("h_data_reco_%s_%s_metric_input", slabel.c_str(), rs)));
      } else {
        TH1D* h = static_cast<TH1D*>(fdata->Get(Form("h_sub_jet_pt_calib_bkgpuritysys_cent_%d_%s", isel - 1, rs)));
        if (h) h_data_input = static_cast<TH1D*>(h->Clone(Form("h_data_reco_%s_%s_metric_input", slabel.c_str(), rs)));
      }
      if (h_data_input) h_data_input->SetDirectory(nullptr);
      TH1D* h_purity         = static_cast<TH1D*>(fnom->Get(Form("h_purity%s_nominal_%s",     suffix.c_str(), rs)));
      TH1D* h_efficiency     = static_cast<TH1D*>(fnom->Get(Form("h_efficiency%s_nominal_%s", suffix.c_str(), rs)));
      TH2D* h_response2d     = static_cast<TH2D*>(fnom->Get(Form("h_response%s_nominal_%s",   suffix.c_str(), rs)));
      TH1D* h_reco_total     = static_cast<TH1D*>(fnom->Get(Form("h_reco_total%s_nominal_%s", suffix.c_str(), rs)));
      TH1D* h_truth_total    = static_cast<TH1D*>(fnom->Get(Form("h_truth_total%s_nominal_%s",suffix.c_str(), rs)));
      RooUnfoldResponse* response_nominal = static_cast<RooUnfoldResponse*>(
          fnom->Get(Form("response%s_nominal_%s", suffix.c_str(), rs)));

      if (!h_data_input || !h_purity || !h_efficiency || !h_response2d ||
          !h_reco_total || !h_truth_total || !response_nominal) {
        std::cerr << "check_unfold_iter_total_metric_background: missing inputs for "
                  << slabel << " " << rs << std::endl;
        delete h_data_input;
        continue;
      }

      // Nominal unfolded spectra at each iteration
      std::vector<TH1D*> h_nominal(max_iterations + 1, nullptr);
      for (int iter = 1; iter <= max_iterations; ++iter) {
        UnfoldResult result = run_full_chain(response_nominal, h_data_input, h_purity, h_efficiency, iter,
                                             Form("background_%s_%s_nominal_iter%d", slabel.c_str(), rs, iter));
        h_nominal[iter] = result.final;
      }

      std::vector<std::vector<double>> data_rms_abs(max_iterations + 1,
                                                    std::vector<double>(n_ptbinjet_truth, 0.0));
      std::vector<std::vector<double>> mc_rms_abs(max_iterations + 1,
                                                  std::vector<double>(n_ptbinjet_truth, 0.0));
      {
        const std::string toy_file = Form("parallel_tmp_itertotal_background_dijet%d_%s_%s.root",
                                          dijet_num, slabel.c_str(), rs);
        const int nvec = (max_iterations + 1) * n_ptbinjet_truth;
        const pid_t pid = fork();
        if (pid < 0) {
          std::cerr << "check_unfold_iter_total_metric_background: fork() failed" << std::endl;
          fout->Close(); fnom->Close(); fdata->Close();
          return;
        }
        if (pid == 0) {
          // Data-stat toys
          for (int iter = 1; iter <= max_iterations; ++iter) {
            std::vector<double> sum(n_ptbinjet_truth, 0.0), sumsq(n_ptbinjet_truth, 0.0);
            for (int itoy = 0; itoy < n_data_toys; ++itoy) {
              TH1D* htoy = fluctuate_data_poisson(h_data_input, rng_data,
                                                  Form("h_data_toy_background_%s_%s_iter%d_toy%d", slabel.c_str(), rs, iter, itoy));
              UnfoldResult r = run_full_chain(response_nominal, htoy, h_purity, h_efficiency, iter,
                                              Form("background_%s_%s_data_toy_iter%d_toy%d", slabel.c_str(), rs, iter, itoy));
              accumulate_rms_vectors(sum, sumsq, r.final);
              delete r.final;
              delete htoy;
            }
            data_rms_abs[iter] = rms_from_sums(sum, sumsq, n_data_toys);
          }

          for (int iter = 1; iter <= max_iterations; ++iter) {
            std::vector<double> sum(n_ptbinjet_truth, 0.0), sumsq(n_ptbinjet_truth, 0.0);
            for (int itoy = 0; itoy < n_mc_toys; ++itoy) {
              TH2D* h_resp_toy  = fluctuate_hist2_gaussian(h_response2d, rng_mc,
                                      Form("h_response_toy_background_%s_%s_iter%d_toy%d", slabel.c_str(), rs, iter, itoy));
              TH1D* h_pur_toy   = fluctuate_hist_gaussian(h_purity, rng_mc,
                                      Form("h_purity_toy_background_%s_%s_iter%d_toy%d",   slabel.c_str(), rs, iter, itoy), true);
              TH1D* h_eff_toy   = fluctuate_hist_gaussian(h_efficiency, rng_mc,
                                      Form("h_eff_toy_background_%s_%s_iter%d_toy%d",      slabel.c_str(), rs, iter, itoy), true);
              TH1D* h_reco_ref  = clone_hist(h_reco_total,
                                      Form("h_reco_ref_background_%s_%s_iter%d_toy%d",     slabel.c_str(), rs, iter, itoy));
              TH1D* h_truth_ref = clone_hist(h_truth_total,
                                      Form("h_truth_ref_background_%s_%s_iter%d_toy%d",    slabel.c_str(), rs, iter, itoy));
              RooUnfoldResponse* resp_toy = build_response_from_hists(h_reco_ref, h_truth_ref, h_resp_toy,
                                      Form("response_toy_background_%s_%s_iter%d_toy%d",   slabel.c_str(), rs, iter, itoy));
              UnfoldResult r = run_full_chain(resp_toy, h_data_input, h_pur_toy, h_eff_toy, iter,
                                              Form("background_%s_%s_mc_toy_iter%d_toy%d", slabel.c_str(), rs, iter, itoy));
              accumulate_rms_vectors(sum, sumsq, r.final);
              delete r.final;
              delete resp_toy;
              delete h_reco_ref; delete h_truth_ref;
              delete h_resp_toy; delete h_pur_toy; delete h_eff_toy;
            }
            mc_rms_abs[iter] = rms_from_sums(sum, sumsq, n_mc_toys);
          }
          TFile* ftoy = TFile::Open(toy_file.c_str(), "RECREATE");
          if (!ftoy || ftoy->IsZombie()) _exit(3);
          TVectorD v_data(nvec), v_mc(nvec);
          for (int iter = 0; iter <= max_iterations; ++iter)
            for (int ib = 0; ib < n_ptbinjet_truth; ++ib) {
              v_data[iter * n_ptbinjet_truth + ib] = data_rms_abs[iter][ib];
              v_mc[iter * n_ptbinjet_truth + ib]   = mc_rms_abs[iter][ib];
            }
          v_data.Write("data_rms_abs");
          v_mc.Write("mc_rms_abs");
          rng_data.Write("rng_data");
          rng_mc.Write("rng_mc");
          ftoy->Close();
          _exit(0);
        }
        int status = 0;
        if (waitpid(pid, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
          std::cerr << "check_unfold_iter_total_metric_background: toy child failed for "
                    << slabel << " " << rs << std::endl;
          fout->Close(); fnom->Close(); fdata->Close();
          return;
        }
        TFile* ftoy = TFile::Open(toy_file.c_str(), "READ");
        TVectorD* v_data = ftoy ? static_cast<TVectorD*>(ftoy->Get("data_rms_abs")) : nullptr;
        TVectorD* v_mc   = ftoy ? static_cast<TVectorD*>(ftoy->Get("mc_rms_abs"))   : nullptr;
        TRandom3* r_data = ftoy ? static_cast<TRandom3*>(ftoy->Get("rng_data"))     : nullptr;
        TRandom3* r_mc   = ftoy ? static_cast<TRandom3*>(ftoy->Get("rng_mc"))       : nullptr;
        if (!v_data || !v_mc || !r_data || !r_mc || v_data->GetNrows() != nvec || v_mc->GetNrows() != nvec) {
          std::cerr << "check_unfold_iter_total_metric_background: cannot read " << toy_file << std::endl;
          fout->Close(); fnom->Close(); fdata->Close();
          return;
        }
        for (int iter = 0; iter <= max_iterations; ++iter)
          for (int ib = 0; ib < n_ptbinjet_truth; ++ib) {
            data_rms_abs[iter][ib] = (*v_data)[iter * n_ptbinjet_truth + ib];
            mc_rms_abs[iter][ib]   = (*v_mc)[iter * n_ptbinjet_truth + ib];
          }
        rng_data = *r_data;
        rng_mc   = *r_mc;
        ftoy->Close();
        std::remove(toy_file.c_str());
        fout->cd();
      }

      // Build scalar metric histograms
      TH1D* h_iter_scalar  = new TH1D(Form("h_iter_variation_scalar_%s_%s", slabel.c_str(), rs),
                                      ";Iteration N;Quadrature Sum Over Active Bins",
                                      max_iterations - 1, 0.5, max_iterations - 0.5);
      TH1D* h_data_scalar  = new TH1D(Form("h_data_stat_scalar_%s_%s", slabel.c_str(), rs),
                                      ";Iteration N;Quadrature Sum Over Active Bins",
                                      max_iterations - 1, 0.5, max_iterations - 0.5);
      TH1D* h_mc_scalar    = new TH1D(Form("h_mc_stat_scalar_%s_%s", slabel.c_str(), rs),
                                      ";Iteration N;Quadrature Sum Over Active Bins",
                                      max_iterations - 1, 0.5, max_iterations - 0.5);
      TH1D* h_total_scalar = new TH1D(Form("h_total_metric_scalar_%s_%s", slabel.c_str(), rs),
                                      ";Iteration N;Quadrature Sum Over Active Bins",
                                      max_iterations - 1, 0.5, max_iterations - 0.5);
      h_iter_scalar->SetDirectory(nullptr);
      h_data_scalar->SetDirectory(nullptr);
      h_mc_scalar->SetDirectory(nullptr);
      h_total_scalar->SetDirectory(nullptr);

      for (int iter = 1; iter < max_iterations; ++iter) {
        std::vector<double> iter_frac(n_ptbinjet_truth, -1.0);
        std::vector<double> data_frac(n_ptbinjet_truth, -1.0);
        std::vector<double> mc_frac(n_ptbinjet_truth,   -1.0);
        std::vector<double> total_frac(n_ptbinjet_truth, -1.0);

        for (int ib = 1; ib <= n_ptbinjet_truth; ++ib) {
          const double nom  = h_nominal[iter]->GetBinContent(ib);
          const double next = h_nominal[iter + 1]->GetBinContent(ib);
          const double a = fractional_from_absolute(std::abs(next - nom), nom);
          const double b = fractional_from_absolute(data_rms_abs[iter][ib - 1], nom);
          const double c = fractional_from_absolute(mc_rms_abs[iter][ib - 1],   nom);
          if (a >= 0.0) iter_frac[ib - 1]  = a;
          if (b >= 0.0) data_frac[ib - 1]  = b;
          if (c >= 0.0) mc_frac[ib - 1]    = c;
          if (a >= 0.0 && b >= 0.0 && c >= 0.0)
            total_frac[ib - 1] = std::sqrt(a * a + b * b + c * c);
        }
        h_iter_scalar->SetBinContent(iter,  quadrature_sum_over_bins(iter_frac,  first_active_bin, last_bin_use));
        h_data_scalar->SetBinContent(iter,  quadrature_sum_over_bins(data_frac,  first_active_bin, last_bin_use));
        h_mc_scalar->SetBinContent(iter,    quadrature_sum_over_bins(mc_frac,    first_active_bin, last_bin_use));
        h_total_scalar->SetBinContent(iter, quadrature_sum_over_bins(total_frac, first_active_bin, last_bin_use));
      }

      const int min_iter = first_minimum_bin(h_total_scalar);
      constexpr double kIterTieTolerance = 0.03;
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
      std::cout << "Total-metric selection for " << slabel << " " << rs << " (background"
                << ", active bins " << first_active_bin << "-" << last_bin_use
                << ") = " << selected_iter
                << " | iter="  << h_iter_scalar->GetBinContent(selected_iter)
                << " data="  << h_data_scalar->GetBinContent(selected_iter)
                << " mc="    << h_mc_scalar->GetBinContent(selected_iter)
                << " total=" << h_total_scalar->GetBinContent(selected_iter)
                << std::endl;

      fout->cd();
      h_iter_scalar->Write();
      h_data_scalar->Write();
      h_mc_scalar->Write();
      h_total_scalar->Write();
      TParameter<int>(Form("selected_iter_total_metric_%s_%s", slabel.c_str(), rs), selected_iter).Write();
      TParameter<int>(Form("active_first_bin_%s_%s", slabel.c_str(), rs), first_active_bin).Write();
      TParameter<int>(Form("active_last_bin_%s_%s",  slabel.c_str(), rs), last_bin_use).Write();
      TParameter<int>(Form("n_data_toys_%s_%s", slabel.c_str(), rs), n_data_toys).Write();
      TParameter<int>(Form("n_mc_toys_%s_%s",   slabel.c_str(), rs), n_mc_toys).Write();

      draw_scalar_metrics(h_iter_scalar, h_data_scalar, h_mc_scalar, h_total_scalar,
                          cent_text[isel],
                          Form("%s/c_total_metric_%s_%s.pdf", plot_dir.c_str(), slabel.c_str(), rs),
                          first_active_bin, last_bin_use);

      delete h_iter_scalar;
      delete h_data_scalar;
      delete h_mc_scalar;
      delete h_total_scalar;
      for (int iter = 1; iter <= max_iterations; ++iter) delete h_nominal[iter];
      delete h_data_input;
    }
  }

  fout->Close();
  fdata->Close();
  fnom->Close();

  std::cout << "Done → " << out_root << std::endl;
}
