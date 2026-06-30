// Stat-assessment of cent3, truth bin 8 (51-60 GeV) for nominal dijet0 + ptrecoweight0.
// Question: is that bin statistically usable post-unfolding?
//
// Tests:
//   (1) Existing per-iter fractional sigmas (data / MC / iter) at N*-1, N*, N*+1
//   (2) Data Poisson toy band: median + 16/84 percentile of Y_unfold[bin8] over N_toy toys
//       (also skew / RMS / mean-vs-median to flag asymmetric error)
//   (3) Coverage / pull test: throw truth-like reco via response, Poisson-fluctuate,
//       unfold, pull = (Y_toy - Y_truth_nom)/sigma_unfold per toy; report mean and width
//   (4) Drop-the-bin: zero reco bin 7 (the [51,60) reco) and unfold; compare bin 8 truth
//
// Run from the analysis root dir:
//   root -l -b -q CrossChecks/StatAssess/assess_cent3_bin8.cc

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>

#include "TBox.h"
#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TParameter.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TSystem.h"

#include "../../Unfolding/unfold_iter_metric_utils.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"

namespace
{
  constexpr int kCent = 3;          // cent3 = 60-80%
  constexpr int kRecoBin = 7;       // reco [51,60) GeV
  constexpr int kTruthBin = 8;      // truth [51,60) GeV
  constexpr int kNDataToys = 2000;
  constexpr int kSeed = 424242;

  // Inputs: nominal unfolding output + itertotal file + raw HistMaker input.
  const char *kFNom    = "Unfolding/unfolding_output_dijet0_ptrecoweight0.root";
  const char *kFIter   = "Unfolding/itertotal_dijet0_ptrecoweight0_bin3to8.root";
  const char *kFData   = "HistMaker/inputdatarecohist_jet_isMB0_dijet0.root";

  // Output dir (created at runtime).
  const char *kOutDir  = "CrossChecks/StatAssess";

  void hline(std::ostream &os, const char *title)
  {
    os << "\n=============== " << title << " ===============\n";
  }

  double percentile(std::vector<double> v, double p)
  {
    if (v.empty()) return std::nan("");
    std::sort(v.begin(), v.end());
    const double idx = p * (v.size() - 1);
    const int lo = static_cast<int>(std::floor(idx));
    const int hi = static_cast<int>(std::ceil(idx));
    if (lo == hi) return v[lo];
    return v[lo] + (idx - lo) * (v[hi] - v[lo]);
  }
}

void assess_cent3_bin8()
{
  using namespace IterMetricUtils;
  gSystem->mkdir(kOutDir, true);
  gStyle->SetOptStat(0);

  std::ofstream log(Form("%s/assess_cent3_bin8.log", kOutDir));
  auto report = [&](const std::string &line) {
    std::cout << line << std::endl;
    log << line << "\n";
  };

  TFile *fnom  = TFile::Open(kFNom,  "READ");
  TFile *fiter = TFile::Open(kFIter, "READ");
  TFile *fdata = TFile::Open(kFData, "READ");
  if (!fnom || !fiter || !fdata ||
      fnom->IsZombie() || fiter->IsZombie() || fdata->IsZombie()) {
    std::cerr << "Cannot open inputs" << std::endl;
    return;
  }

  // --------------------------------------------------------------------------
  // Pull existing toy-derived sigmas (these are *fractional* unc per bin per iter)
  // --------------------------------------------------------------------------
  auto *p_iter = (TParameter<int>*)fiter->Get("selected_iter_total_metric_cent3");
  const int Nstar = p_iter ? p_iter->GetVal() : 1;
  auto *p_ndt   = (TParameter<int>*)fiter->Get("n_data_toys_cent3");
  auto *p_nmt   = (TParameter<int>*)fiter->Get("n_mc_toys_cent3");
  auto *h_data_bin = (TH2D*)fiter->Get("h_data_stat_bin_cent3");
  auto *h_mc_bin   = (TH2D*)fiter->Get("h_mc_stat_bin_cent3");
  auto *h_iter_bin = (TH2D*)fiter->Get("h_iter_variation_bin_cent3");

  hline(log,  "(1) Existing per-iter fractional sigmas (cent3, truth bin8 [51,60))");
  hline(std::cout, "(1) Existing per-iter fractional sigmas (cent3, truth bin8 [51,60))");
  report(Form("selected iter N* = %d   (n_data_toys=%d, n_mc_toys=%d)",
              Nstar, p_ndt->GetVal(), p_nmt->GetVal()));
  report("iter   sigma_data/Y   sigma_mc/Y   |Y(N+1)-Y(N)|/Y(N)   sigma_total/Y");
  for (int it = std::max(1, Nstar - 1); it <= Nstar + 2; ++it) {
    const double sd = h_data_bin->GetBinContent(it, kTruthBin);
    const double sm = h_mc_bin  ->GetBinContent(it, kTruthBin);
    const double sit= h_iter_bin->GetBinContent(it, kTruthBin);
    const double stot = std::sqrt(sd*sd + sm*sm + sit*sit);
    report(Form("%4d   %10.4f   %10.4f   %14.4f   %10.4f",
                it, sd, sm, sit, stot));
  }

  // --------------------------------------------------------------------------
  // Nominal unfolded value Y_unfold[bin8] at N*
  // --------------------------------------------------------------------------
  auto *h_purity     = (TH1D*)fnom->Get("h_purity_cent3_nominal");
  auto *h_efficiency = (TH1D*)fnom->Get("h_efficiency_cent3_nominal");
  auto *response_nom = (RooUnfoldResponse*)fnom->Get("response_cent3_nominal");
  auto *h_truth_nom  = (TH1D*)fnom->Get("h_truth_total_cent3_nominal");
  auto *h_reco_nom_total = (TH1D*)fnom->Get("h_reco_total_cent3_nominal");
  auto *h_data_input = load_histmaker_data(fdata, kCent + 1, "h_data_input_cent3");
  if (!h_purity || !h_efficiency || !response_nom || !h_truth_nom ||
      !h_reco_nom_total || !h_data_input) {
    std::cerr << "Missing one of: purity, efficiency, response, truth, data input" << std::endl;
    return;
  }

  UnfoldResult unfold_nom = run_full_chain(response_nom, h_data_input,
                                           h_purity, h_efficiency, Nstar, "nominal_cent3");
  const double Y_nom    = unfold_nom.final->GetBinContent(kTruthBin);
  const double sig_unf  = unfold_nom.final->GetBinError(kTruthBin);
  report(Form("nominal Y_unfold[bin8] @ N*=%d : %.4f  (RooUnfold sigma = %.4f, frac = %.3f)",
              Nstar, Y_nom, sig_unf, (Y_nom>0?sig_unf/Y_nom:-1)));

  // --------------------------------------------------------------------------
  // (2) Data Poisson toys: store full Y_unfold[bin8] distribution
  // --------------------------------------------------------------------------
  hline(log, "(2) Data Poisson toy band: full distribution of Y_unfold[bin8]");
  hline(std::cout, "(2) Data Poisson toy band: full distribution of Y_unfold[bin8]");
  TRandom3 rng(kSeed);
  std::vector<double> ytoys; ytoys.reserve(kNDataToys);
  for (int it = 0; it < kNDataToys; ++it) {
    TH1D *htoy = fluctuate_data_poisson(h_data_input, rng,
                                        Form("h_data_toy_%d", it));
    UnfoldResult r = run_full_chain(response_nom, htoy, h_purity, h_efficiency, Nstar,
                                    Form("toy%d", it));
    ytoys.push_back(r.final->GetBinContent(kTruthBin));
    delete r.final;
    delete htoy;
  }
  // summary
  const double med  = percentile(ytoys, 0.50);
  const double q16  = percentile(ytoys, 0.16);
  const double q84  = percentile(ytoys, 0.84);
  const double q025 = percentile(ytoys, 0.025);
  const double q975 = percentile(ytoys, 0.975);
  double mean=0, mean2=0;
  for (double v : ytoys) { mean += v; mean2 += v*v; }
  mean  /= ytoys.size();
  mean2 /= ytoys.size();
  const double rms  = std::sqrt(std::max(0.0, mean2 - mean*mean));
  // sample skewness (Fisher-Pearson)
  double m3 = 0.0;
  for (double v : ytoys) { const double d = v - mean; m3 += d*d*d; }
  m3 /= ytoys.size();
  const double skew = (rms>0) ? m3 / (rms*rms*rms) : 0.0;

  report(Form("Ntoys=%d  nominal=%.4f  mean=%.4f  median=%.4f  RMS=%.4f",
              kNDataToys, Y_nom, mean, med, rms));
  report(Form("  68%% band:  Y[16,50,84] = [%.4f, %.4f, %.4f]  -> -%.4f / +%.4f",
              q16, med, q84, med-q16, q84-med));
  report(Form("  95%% band:  Y[2.5,97.5] = [%.4f, %.4f]",
              q025, q975));
  report(Form("  (frac unc using RMS/median = %.3f, +%.3f / -%.3f from percentiles)",
              rms/std::max(1e-12,med),
              (q84-med)/std::max(1e-12,med), (med-q16)/std::max(1e-12,med)));
  report(Form("  skewness = %.3f   (mean-median)/RMS = %.3f", skew,
              (mean-med)/std::max(1e-12,rms)));

  // Save toy distribution histogram for plotting later
  const double ylo = std::max(0.0, q025 - 3*(med-q16));
  const double yhi = q975 + 3*(q84-med);
  TH1D *h_ytoys = new TH1D("h_y_toys_cent3_bin8", ";Y_{unfold}[bin8];toys", 80, ylo, yhi);
  for (double v : ytoys) h_ytoys->Fill(v);

  // --------------------------------------------------------------------------
  // (3) Coverage / pull test
  //   Use h_reco_nom_total (MC reco total at this cent) as the *expected reco*,
  //   Poisson-fluctuate, unfold, compute pull = (Y_toy - Y_truth_nom)/sigma_unf_toy
  //   for bin 8.  Mean(pull)~0, std(pull)~1 if uncertainty is honest.
  // --------------------------------------------------------------------------
  hline(log, "(3) Coverage / pull test for truth bin 8");
  hline(std::cout, "(3) Coverage / pull test for truth bin 8");
  // Bring MC reco AND truth onto the data normalization so toy reco is data-like and
  // the residual (Y_unfold_toy - Y_truth) is in the same units.
  const double scale_to_data = (h_reco_nom_total->Integral()>0)
      ? h_data_input->Integral()/h_reco_nom_total->Integral() : 1.0;
  const double Y_truth_nom = h_truth_nom->GetBinContent(kTruthBin) * scale_to_data;
  TH1D *h_reco_exp = clone_hist(h_reco_nom_total, "h_reco_expected_data_norm");
  h_reco_exp->Scale(scale_to_data);

  std::vector<double> pulls; pulls.reserve(kNDataToys);
  std::vector<double> resids; resids.reserve(kNDataToys);
  int n_pull_ok = 0;
  for (int it = 0; it < kNDataToys; ++it) {
    TH1D *htoy = fluctuate_data_poisson(h_reco_exp, rng, Form("h_pull_toy_%d", it));
    UnfoldResult r = run_full_chain(response_nom, htoy, h_purity, h_efficiency, Nstar,
                                    Form("pull%d", it));
    const double Yi = r.final->GetBinContent(kTruthBin);
    const double si = r.final->GetBinError(kTruthBin);
    resids.push_back(Yi - Y_truth_nom);
    if (si > 0) { pulls.push_back((Yi - Y_truth_nom)/si); ++n_pull_ok; }
    delete r.final;
    delete htoy;
  }
  delete h_reco_exp;

  double mean_resid=0, mean_resid2=0;
  for (double v: resids){ mean_resid+=v; mean_resid2+=v*v; }
  mean_resid /= resids.size();
  mean_resid2 /= resids.size();
  const double rms_resid = std::sqrt(std::max(0.0, mean_resid2 - mean_resid*mean_resid));

  double mean_pull=0, mean_pull2=0;
  for (double v: pulls){ mean_pull+=v; mean_pull2+=v*v; }
  mean_pull  /= std::max(1, n_pull_ok);
  mean_pull2 /= std::max(1, n_pull_ok);
  const double rms_pull = std::sqrt(std::max(0.0, mean_pull2 - mean_pull*mean_pull));

  report(Form("Y_truth_nom[bin8] = %.4f   (scale MC reco -> data = %.4g)",
              Y_truth_nom, scale_to_data));
  report(Form("bias  : mean(Y_toy - Y_truth) = %+.4f   (=%.2f%% of Y_truth)",
              mean_resid, 100.0 * mean_resid / std::max(1e-12, Y_truth_nom)));
  report(Form("scatter: RMS(Y_toy - Y_truth) = %.4f   (=%.2f%% of Y_truth)",
              rms_resid, 100.0 * rms_resid / std::max(1e-12, Y_truth_nom)));
  report(Form("pull  : mean = %+.3f   RMS = %.3f   (target: 0 +/- 1)",
              mean_pull, rms_pull));
  report(Form("  if RMS(pull) > 1 -> RooUnfold sigma under-covers in that bin"));

  TH1D *h_pull = new TH1D("h_pull_cent3_bin8", ";pull;toys", 60, -5, 5);
  for (double v: pulls) h_pull->Fill(v);

  // --------------------------------------------------------------------------
  // (4) Drop-the-bin (zero reco bin 7)
  // --------------------------------------------------------------------------
  hline(log, "(4) Drop the last reco bin (zero reco bin 7) and re-unfold");
  hline(std::cout, "(4) Drop the last reco bin (zero reco bin 7) and re-unfold");
  TH1D *h_data_dropped = clone_hist(h_data_input, "h_data_input_dropped");
  h_data_dropped->SetBinContent(kRecoBin, 0.0);
  h_data_dropped->SetBinError  (kRecoBin, 0.0);
  UnfoldResult r_drop = run_full_chain(response_nom, h_data_dropped,
                                       h_purity, h_efficiency, Nstar, "dropbin");

  const int nbT = unfold_nom.final->GetNbinsX();
  report("truth_bin  Y_unfold_nom   Y_unfold_drop   |Y_drop - Y_nom|/Y_nom");
  for (int ib = 3; ib <= nbT; ++ib) {
    const double yn = unfold_nom.final->GetBinContent(ib);
    const double yd = r_drop.final  ->GetBinContent(ib);
    const double frac = (std::abs(yn) > 1e-12) ? std::abs(yd-yn)/std::abs(yn) : -1.0;
    report(Form("  bin%-2d   %12.4f   %12.4f   %.4f",
                ib, yn, yd, frac));
  }
  delete r_drop.final;
  delete h_data_dropped;

  // --------------------------------------------------------------------------
  // Persist outputs
  // --------------------------------------------------------------------------
  // Build a TH1D version of the drop-the-bin comparison for plotting
  TH1D *h_drop = clone_hist(unfold_nom.final, "h_unfold_dropbin_cent3");
  {
    // re-run drop unfold once more to populate (cheap)
    TH1D *h_data_dropped = clone_hist(h_data_input, "h_data_input_dropped2");
    h_data_dropped->SetBinContent(kRecoBin, 0.0);
    h_data_dropped->SetBinError  (kRecoBin, 0.0);
    UnfoldResult r_drop2 = run_full_chain(response_nom, h_data_dropped,
                                          h_purity, h_efficiency, Nstar, "dropbin2");
    for (int ib = 1; ib <= h_drop->GetNbinsX(); ++ib) {
      h_drop->SetBinContent(ib, r_drop2.final->GetBinContent(ib));
      h_drop->SetBinError  (ib, r_drop2.final->GetBinError(ib));
    }
    delete r_drop2.final;
    delete h_data_dropped;
  }

  TFile *fout = TFile::Open(Form("%s/assess_cent3_bin8.root", kOutDir), "RECREATE");
  h_ytoys->Write();
  h_pull ->Write();
  unfold_nom.final->Write("h_unfold_nominal_cent3");
  h_drop ->Write();
  fout->Close();

  // Compute consistent fractional uncertainties from THIS run (data: 2000 toys),
  // while iter and MC come from the existing itertotal file (1000 toys; iter is
  // deterministic, MC is negligible).
  const double frac_data_new = rms / std::max(1e-12, med);
  const double frac_mc       = h_mc_bin  ->GetBinContent(Nstar, kTruthBin);
  const double frac_iter     = h_iter_bin->GetBinContent(Nstar, kTruthBin);
  const double frac_tot      = std::sqrt(frac_data_new*frac_data_new
                                       + frac_mc*frac_mc
                                       + frac_iter*frac_iter);

  // ==========================================================================
  // 3 separate PDFs, sPHENIX standard style (760x620 each).
  //   - header block: upper right (sPHENIX / O+O / Cent. / pT range / dijet0)
  //   - legend:       upper left
  //   - solid bands (no alpha), no decorative dashed lines
  // ==========================================================================
  const int    kCW = 760, kCH = 620;
  const double xhdr = 0.70, yhdr = 0.88, ydhdr = 0.06;
  auto draw_header = [&]() {
    drawText("#bf{#it{sPHENIX}} Internal", xhdr, yhdr,            1, 18);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",
                                            xhdr, yhdr - 1*ydhdr, 1, 18);
    drawText("Cent. 60-80%",                xhdr, yhdr - 2*ydhdr, 1, 14);
    drawText("p_{T}^{truth} 51-60 GeV",     xhdr, yhdr - 3*ydhdr, 1, 14);
    drawText("|#eta^{jet}| < 0.7",          xhdr, yhdr - 4*ydhdr, 1, 14);
  };
  (void)Nstar;

  // ---------- Plot 1: toy band of Y_unfold[bin8] -----------------------------
  {
    TCanvas c1("c_assess_cent3_bin8_toyband", "", kCW, kCH);
    c1.SetTicks(1, 1);
    c1.SetLeftMargin(0.13); c1.SetRightMargin(0.05);
    c1.SetTopMargin(0.06);  c1.SetBottomMargin(0.13);

    const double pad_ymax = h_ytoys->GetMaximum() * 1.40;
    TH1D *frame = new TH1D("h_toyband_frame", "", 1,
                           h_ytoys->GetXaxis()->GetXmin(),
                           h_ytoys->GetXaxis()->GetXmax());
    frame->SetDirectory(nullptr); frame->SetStats(0);
    frame->GetXaxis()->SetTitle("Unfolded yield");
    frame->GetYaxis()->SetTitle("Counts");
    frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleOffset(1.2);
    frame->GetYaxis()->SetRangeUser(0.0, pad_ymax);
    frame->Draw();

    // 68% band (transparent pale orange, drawn first)
    TBox *box68 = new TBox(q16, 0.0, q84, pad_ymax*0.95);
    box68->SetFillColorAlpha(kOrange - 3, 0.45);
    box68->SetLineColor(0);
    box68->Draw();

    // histogram outline on top
    h_ytoys->SetLineColor(kAzure + 2);
    h_ytoys->SetFillStyle(0);
    h_ytoys->SetLineWidth(2);
    h_ytoys->Draw("hist same");

    TLine *lmean = new TLine(mean,  0.0, mean,  pad_ymax*0.95);
    lmean->SetLineColor(kBlack);  lmean->SetLineWidth(3); lmean->Draw();
    TLine *lnom  = new TLine(Y_nom, 0.0, Y_nom, pad_ymax*0.95);
    lnom ->SetLineColor(kRed + 1); lnom ->SetLineWidth(3); lnom ->Draw();
    gPad->RedrawAxis();

    TLegend leg(0.16, 0.66, 0.46, 0.88);
    leg.SetBorderSize(0); leg.SetFillStyle(0); leg.SetTextSize(0.030);
    leg.AddEntry(h_ytoys, "Toy", "l");
    leg.AddEntry(lnom,    Form("Nominal = %.4g",  Y_nom), "l");
    leg.AddEntry(lmean,   Form("Toy mean = %.4g", mean),  "l");
    leg.AddEntry(box68,   Form("68%% band [%.3g, %.3g]", q16, q84), "f");
    leg.Draw();

    drawText(Form("Std. dev. = %.2f%%", 100.0 * rms / std::max(1e-12, mean)),
             0.16, 0.62, 1, 14);
    drawText(Form("Skewness #kern[-0.3]{#gamma}_{1} = %.2f", skew),
             0.16, 0.58, 1, 14);
    const double N_bin = h_data_input->GetBinContent(kRecoBin);
    const double gamma1_expected = (N_bin > 0) ? 1.0/std::sqrt(N_bin) : 0.0;
    drawText(Form("Expected #kern[-0.3]{#gamma}_{1}^{stat.} = 1/#kern[-0.2]{#sqrt{N}} = %.2f",
                  gamma1_expected),
             0.16, 0.54, 1, 14);
    drawText(Form("#kern[-0.3]{#sigma}_{iter} = %.2f%%", 100.0 * frac_iter),
             0.16, 0.50, 1, 14);
    drawText(Form("#kern[-0.3]{#sigma}_{MC} = %.2f%%",   100.0 * frac_mc),
             0.16, 0.46, 1, 14);
    draw_header();

    c1.SaveAs(Form("%s/c_assess_cent3_bin8_toyband.pdf", kOutDir));
    delete frame;
  }

  // ---------- Plot 2: pull distribution --------------------------------------
  {
    TCanvas c2("c_assess_cent3_bin8_pull", "", kCW, kCH);
    c2.SetTicks(1, 1);
    c2.SetLeftMargin(0.13); c2.SetRightMargin(0.05);
    c2.SetTopMargin(0.06);  c2.SetBottomMargin(0.13);

    const double pad_ymax = h_pull->GetMaximum() * 1.40;
    TH1D *frame = new TH1D("h_pull_frame", "", 1, -5, 5);
    frame->SetDirectory(nullptr); frame->SetStats(0);
    frame->GetXaxis()->SetTitle("pull = (Y_{toy}#kern[-0.5]{#minus}Y_{truth})"
                                " / #kern[-0.5]{#sigma}_{unfold}");
    frame->GetYaxis()->SetTitle("Counts");
    frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleOffset(1.2);
    frame->GetYaxis()->SetRangeUser(0.0, pad_ymax);
    frame->Draw();

    h_pull->SetLineColor(kGreen + 3);
    h_pull->SetFillColorAlpha(kGreen - 7, 0.40);
    h_pull->SetLineWidth(2);
    h_pull->Draw("hist same");
    gPad->RedrawAxis();

    TF1 *gauss = new TF1("g_unit", "[0]*TMath::Gaus(x, 0, 1, true)", -5, 5);
    gauss->SetParameter(0, h_pull->Integral("width"));
    gauss->SetLineColor(kBlack); gauss->SetLineWidth(3);
    gauss->Draw("same");

    // dashed reference at x=0, drawn AFTER the histogram so it sits on top
    TLine *l0 = new TLine(0.0, 0.0, 0.0, h_pull->GetMaximum() * 1.10);
    l0->SetLineColor(kBlack);
    l0->SetLineStyle(2);
    l0->SetLineWidth(2);
    l0->Draw();

    TLegend leg(0.16, 0.74, 0.50, 0.88);
    leg.SetBorderSize(0); leg.SetFillStyle(0); leg.SetTextSize(0.030);
    leg.AddEntry(h_pull, "Toy", "f");
    leg.AddEntry(gauss, "Unit Gaussian (#mu = 0, #kern[-0.3]{#sigma} = 1)", "l");
    leg.Draw();

    drawText(Form("toy #kern[-0.3]{#mu} = %+.2f", mean_pull), 0.16, 0.70, 1, 14);
    drawText(Form("toy #kern[-0.3]{#sigma} = %.2f", rms_pull), 0.16, 0.66, 1, 14);
    draw_header();

    c2.SaveAs(Form("%s/c_assess_cent3_bin8_pull.pdf", kOutDir));
    delete frame;
  }

  // ---------- Plot 3: drop-the-bin -------------------------------------------
  TH1D *h_nom_plot = clone_hist(unfold_nom.final, "h_nom_plot");
  {
    TCanvas c3("c_assess_cent3_bin8_dropbin", "", kCW, kCH);
    c3.SetTicks(1, 1);
    c3.SetLeftMargin(0.14); c3.SetRightMargin(0.05);
    c3.SetTopMargin(0.06);  c3.SetBottomMargin(0.13);
    c3.SetLogy();

    const int nb = unfold_nom.final->GetNbinsX();
    for (int ib = 1; ib <= nb; ++ib) {
      if (ib < 3) { h_nom_plot->SetBinContent(ib, 0); h_drop->SetBinContent(ib, 0); }
    }
    const double xlo = h_nom_plot->GetBinLowEdge(3);
    const double xhi = 60.0;

    TH1D *frame = new TH1D("h_drop_frame", "", 1, xlo, xhi);
    frame->SetDirectory(nullptr); frame->SetStats(0);
    frame->GetXaxis()->SetTitle("truth p_{T}^{jet} (GeV)");
    frame->GetYaxis()->SetTitle("Unfolded counts");
    frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleOffset(1.2);
    frame->GetYaxis()->SetRangeUser(2e-2, 5e5);
    frame->Draw();

    h_nom_plot->SetLineColor(kBlack); h_nom_plot->SetMarkerColor(kBlack);
    h_nom_plot->SetMarkerStyle(20);   h_nom_plot->SetMarkerSize(1.2);
    h_nom_plot->SetLineWidth(2);
    h_drop    ->SetLineColor(kRed+1); h_drop    ->SetMarkerColor(kRed+1);
    h_drop    ->SetMarkerStyle(21);   h_drop    ->SetMarkerSize(1.2);
    h_drop    ->SetLineWidth(2);
    h_nom_plot->Draw("p same");
    h_drop    ->Draw("p same");

    TLegend leg(0.18, 0.22, 0.55, 0.38);
    leg.SetBorderSize(0); leg.SetFillStyle(0); leg.SetTextSize(0.030);
    leg.AddEntry(h_nom_plot, "nominal", "lp");
    leg.AddEntry(h_drop,     "reco p_{T} [51,60] GeV zeroed", "lp");
    leg.Draw();

    const double Yn = unfold_nom.final->GetBinContent(kTruthBin);
    const double Yd = h_drop->GetBinContent(kTruthBin);
    drawText(Form("p_{T} 51#minus60 GeV : %.2f #kern[-0.3]{#rightarrow} %.2f  (#minus%.0f%%)",
                  Yn, Yd, 100.0 * (Yn - Yd) / std::max(1e-12, Yn)),
             0.18, 0.42, 1, 14);
    draw_header();

    c3.SaveAs(Form("%s/c_assess_cent3_bin8_dropbin.pdf", kOutDir));
    delete frame;
  }
  delete h_nom_plot;
  delete h_drop;

  (void)frac_tot;  // computed above; reported in the log only

  delete unfold_nom.final;
  delete h_data_input;
  delete h_ytoys;
  delete h_pull;
  fnom->Close(); fiter->Close(); fdata->Close();
  log.close();
  std::cout << "\nWrote " << kOutDir << "/assess_cent3_bin8.{log,root}" << std::endl;
}
