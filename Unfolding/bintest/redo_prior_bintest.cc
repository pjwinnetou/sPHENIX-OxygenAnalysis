// bintest — Phase A: re-derive the Bayesian-unfold prior from a baseline
// unfolding done with the reco range truncated at 60 GeV.
//
// Mirrors the nominal chain (makeunfolding_baseline → create_unfold_baseline_hists
// → draw_unfold_baseline) but on the truncated reco binning. Output:
//   baseline_prior_weights_bintest_dijet0_ptrecoweight0.root
// Plot of bintest vs nominal prior weights:
//   bintest_priors_vs_nominal.pdf

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"
#include "../../Headers/analysiscuts.h"

namespace
{
  const char* sel_label(const int isel) { return (isel == 0) ? "all" : Form("cent%d", isel - 1); }
  std::string sel_suffix(const int isel) { return (isel == 0) ? "" : Form("_cent%d", isel - 1); }

  TH1D* trunc_1d(const char* name, TH1D* src, const int n_keep)
  {
    std::vector<double> edges;
    for (int i = 1; i <= n_keep + 1; ++i) edges.push_back(src->GetBinLowEdge(i));
    TH1D* h = new TH1D(name, src->GetTitle(), n_keep, edges.data());
    h->Sumw2();
    for (int i = 1; i <= n_keep; ++i) {
      h->SetBinContent(i, src->GetBinContent(i));
      h->SetBinError(i, src->GetBinError(i));
    }
    return h;
  }
  TH2D* trunc_2d(const char* name, TH2D* src, const int n_keep_reco)
  {
    const int nY = src->GetNbinsY();
    std::vector<double> xe, ye;
    for (int i = 1; i <= n_keep_reco + 1; ++i) xe.push_back(src->GetXaxis()->GetBinLowEdge(i));
    for (int j = 1; j <= nY + 1; ++j) ye.push_back(src->GetYaxis()->GetBinLowEdge(j));
    TH2D* h = new TH2D(name, src->GetTitle(), n_keep_reco, xe.data(), nY, ye.data());
    h->Sumw2();
    for (int i = 1; i <= n_keep_reco; ++i)
      for (int j = 1; j <= nY; ++j) {
        h->SetBinContent(i, j, src->GetBinContent(i, j));
        h->SetBinError(i, j, src->GetBinError(i, j));
      }
    return h;
  }
  TH1D* normalize_copy(TH1D* h, const char* name)
  {
    TH1D* o = static_cast<TH1D*>(h->Clone(name));
    o->SetDirectory(nullptr);
    const double integ = o->Integral();
    if (integ > 0.0) o->Scale(1.0 / integ);
    return o;
  }
  bool find_fit_range(TH1D* h, double& xmin, double& xmax)
  {
    int first = -1, last = -1;
    for (int b = 1; b <= h->GetNbinsX(); ++b) {
      const double v = h->GetBinContent(b);
      if (!std::isfinite(v) || v <= 0.0) continue;
      if (first < 0) first = b;
      last = b;
    }
    if (first < 0 || first >= last) return false;
    xmin = h->GetXaxis()->GetBinLowEdge(first);
    xmax = h->GetXaxis()->GetBinUpEdge(last);
    return xmax > xmin;
  }
}

void redo_prior_bintest()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const char* fbaseline_path = "../unfolding_baseline_dijet0_ptrecoweight0.root";
  const char* fnominal_prior_path = "../baseline_prior_weights_dijet0_ptrecoweight0.root";
  const char* fout_path = "baseline_prior_weights_bintest_dijet0_ptrecoweight0.root";

  TFile* fb = TFile::Open(fbaseline_path, "READ");
  TFile* fn = TFile::Open(fnominal_prior_path, "READ");
  if (!fb || fb->IsZombie() || !fn || fn->IsZombie()) {
    std::cerr << "Failed to open inputs" << std::endl;
    return;
  }
  TFile* fout = TFile::Open(fout_path, "RECREATE");
  TParameter<int>("baseline_prior_iter", 1).Write();

  const int nSelections = nCentBins + 1;
  TH1D* h_prior_bintest[nSelections] = {nullptr};
  TH1D* h_prior_nominal[nSelections] = {nullptr};
  TF1*  f_prior_bintest[nSelections] = {nullptr};
  TF1*  f_prior_nominal[nSelections] = {nullptr};

  int n_keep_reco = -1;

  for (int isel = 0; isel < nSelections; ++isel) {
    const std::string s = sel_suffix(isel);
    const char* lab = sel_label(isel);

    TH2D* h_resp_b = dynamic_cast<TH2D*>(fb->Get(Form("h_response%s_baseline", s.c_str())));
    TH1D* h_truth_total = dynamic_cast<TH1D*>(fb->Get(Form("h_truth_total%s_baseline", s.c_str())));
    TH1D* h_reco_total = dynamic_cast<TH1D*>(fb->Get(Form("h_reco_total%s_baseline", s.c_str())));
    TH1D* h_data = dynamic_cast<TH1D*>(fb->Get(Form("h_data_reco_%s", lab)));
    if (!h_resp_b || !h_truth_total || !h_reco_total || !h_data) {
      std::cerr << "Missing baseline inputs for " << lab << std::endl;
      continue;
    }

    if (n_keep_reco < 0) {
      n_keep_reco = h_reco_total->GetNbinsX() - 1;
      std::cout << "Drop reco bin " << (n_keep_reco + 1)
                << ", keep " << n_keep_reco << " reco bins" << std::endl;
    }

    TH2D* h_resp_t = trunc_2d(Form("h_response%s_baseline_trunc", s.c_str()), h_resp_b, n_keep_reco);
    TH1D* h_reco_total_t = trunc_1d(Form("h_reco_total%s_baseline_trunc", s.c_str()), h_reco_total, n_keep_reco);
    TH1D* h_data_t = trunc_1d(Form("h_data_reco_%s_baseline_trunc", lab), h_data, n_keep_reco);

    TH1D* h_reco_matched_t = static_cast<TH1D*>(h_resp_t->ProjectionX(Form("h_reco_matched%s_baseline_trunc", s.c_str())));
    TH1D* h_truth_matched_t = static_cast<TH1D*>(h_resp_t->ProjectionY(Form("h_truth_matched%s_baseline_trunc", s.c_str())));
    h_reco_matched_t->SetDirectory(nullptr);
    h_truth_matched_t->SetDirectory(nullptr);

    TH1D* h_purity_t = static_cast<TH1D*>(h_reco_matched_t->Clone(Form("h_purity%s_baseline_trunc", s.c_str())));
    h_purity_t->SetDirectory(nullptr);
    h_purity_t->Divide(h_reco_total_t);
    for (int b = 1; b <= h_purity_t->GetNbinsX(); ++b) h_purity_t->SetBinError(b, 0.0);

    TH1D* h_eff_t = static_cast<TH1D*>(h_truth_matched_t->Clone(Form("h_efficiency%s_baseline_trunc", s.c_str())));
    h_eff_t->SetDirectory(nullptr);
    h_eff_t->Divide(h_truth_total);
    for (int b = 1; b <= h_eff_t->GetNbinsX(); ++b) h_eff_t->SetBinError(b, 0.0);

    RooUnfoldResponse response(h_reco_matched_t, h_truth_matched_t, h_resp_t);
    TH1D* hpur_corr = static_cast<TH1D*>(h_data_t->Clone(Form("h_data_reco_%s_baseline_trunc_purcor", lab)));
    hpur_corr->SetDirectory(nullptr);
    hpur_corr->Multiply(h_purity_t);

    RooUnfoldBayes unfold(&response, hpur_corr, 1);
    TH1D* h_stage = static_cast<TH1D*>(unfold.Hunfold());
    TH1D* h_final = static_cast<TH1D*>(h_stage->Clone(Form("h_data_unfold_final_%s_baseline_trunc_iter1", lab)));
    h_final->SetDirectory(nullptr);
    h_final->Divide(h_eff_t);

    TH1D* h_truth_norm = normalize_copy(h_truth_total, Form("h_truth_norm_%s_baseline_trunc", lab));
    TH1D* h_unfold_norm = normalize_copy(h_final, Form("h_unfold_norm_%s_baseline_trunc", lab));
    TH1D* h_pw = static_cast<TH1D*>(h_unfold_norm->Clone(Form("h_prior_weight_%s", lab)));
    h_pw->SetDirectory(nullptr);
    h_pw->Divide(h_truth_norm);

    fout->cd();
    h_pw->Write();
    h_prior_bintest[isel] = h_pw;

    // Fit choice for bintest:
    //   - all/cent0/cent1/cent2: sigmoid (same as nominal — chi2/ndf ~ 1)
    //   - cent3: pol4. The cent3 data shape is plateau→dip→slight-recovery,
    //     which sigmoid (monotone) flattens at the dip and poly2_gaus pushes
    //     its Gaussian to the boundary. pol4 captures the U-shape cleanly
    //     (chi2/ndf=1.4) without unphysical extrapolation inside the fit
    //     range [10, 80].
    const bool use_sigmoid = (isel >= 0 && isel <= 3);
    const bool use_pol4 = (isel == 4);
    const char* fname = use_sigmoid ? "sigmoid" : "pol4";
    const char* form = use_sigmoid
        ? "[0] + [1] / TMath::Power(1.0 + TMath::Exp([3] * (x - [2])), [4])"
        : "pol4";

    double xmin = 0.0, xmax = 0.0;
    TF1* f = nullptr;
    if (find_fit_range(h_pw, xmin, xmax)) {
      f = new TF1(Form("f_prior_weight_%s_%s", lab, fname), form, xmin, xmax);
      if (use_sigmoid) {
        double first_v = 1.0, last_v = 0.5;
        for (int b = 1; b <= h_pw->GetNbinsX(); ++b) { double v = h_pw->GetBinContent(b); if (std::isfinite(v) && v > 0.0) { first_v = v; break; } }
        for (int b = h_pw->GetNbinsX(); b >= 1; --b) { double v = h_pw->GetBinContent(b); if (std::isfinite(v) && v > 0.0) { last_v = v; break; } }
        const double amp = std::max(0.05, first_v - last_v);
        f->SetParameters(last_v, amp, 30.0, 0.12, 1.0);
        f->SetParLimits(0, 0.0, 2.0);
        f->SetParLimits(1, 0.0, 2.0);
        f->SetParLimits(2, xmin, xmax);
        f->SetParLimits(3, 1e-3, 1.0);
        f->SetParLimits(4, 0.25, 5.0);
      }
      h_pw->Fit(f, "QR0");
    } else {
      f = new TF1(Form("f_prior_weight_%s_%s", lab, fname), "1.0", ptbinjet_truth[0], ptbinjet_truth[n_ptbinjet_truth]);
    }
    fout->cd();
    f->Write();
    f_prior_bintest[isel] = f;

    // Pull nominal counterpart for the plot
    const char* nom_candidates[] = {
        Form("f_prior_weight_%s_sigmoid", lab),
        Form("f_prior_weight_%s_poly2_gaus", lab),
        Form("f_prior_weight_%s_pol3", lab)};
    for (auto cn : nom_candidates) {
      TF1* fc = dynamic_cast<TF1*>(fn->Get(cn));
      if (fc) { f_prior_nominal[isel] = fc; break; }
    }
    TH1D* hpw_nom = dynamic_cast<TH1D*>(fn->Get(Form("h_prior_weight_%s", lab)));
    if (hpw_nom) {
      h_prior_nominal[isel] = static_cast<TH1D*>(hpw_nom->Clone(Form("h_prior_weight_%s_nominal_clone", lab)));
      h_prior_nominal[isel]->SetDirectory(nullptr);
    }
  }

  // Make a comparison plot — one pad per centrality selection
  TCanvas* c = new TCanvas("c_priors", "bintest vs nominal prior weights", 1500, 900);
  c->Divide(3, 2);
  for (int isel = 0; isel < nSelections; ++isel) {
    c->cd(isel + 1);
    gPad->SetTicks(1, 1);
    TH1D* frame = new TH1D(Form("frame_pw_%s", sel_label(isel)),
                           Form(";p_{T}^{truth} [GeV];prior weight (%s)", sel_label(isel)),
                           1, ptbinjet_truth[0], ptbinjet_truth[n_ptbinjet_truth]);
    frame->SetMinimum(0.0);
    frame->SetMaximum(2.0);
    frame->Draw();
    TLine* lref = new TLine(ptbinjet_truth[0], 1.0, ptbinjet_truth[n_ptbinjet_truth], 1.0);
    lref->SetLineStyle(2); lref->SetLineColor(kGray + 2);
    lref->Draw();
    if (h_prior_nominal[isel]) {
      h_prior_nominal[isel]->SetMarkerColor(kBlack);
      h_prior_nominal[isel]->SetMarkerStyle(kFullSquare);
      h_prior_nominal[isel]->SetLineColor(kBlack);
      h_prior_nominal[isel]->Draw("PE SAME");
    }
    if (h_prior_bintest[isel]) {
      h_prior_bintest[isel]->SetMarkerColor(kRed + 1);
      h_prior_bintest[isel]->SetMarkerStyle(kFullCircle);
      h_prior_bintest[isel]->SetLineColor(kRed + 1);
      h_prior_bintest[isel]->Draw("PE SAME");
    }
    if (f_prior_nominal[isel]) { f_prior_nominal[isel]->SetLineColor(kBlack); f_prior_nominal[isel]->SetLineStyle(2); f_prior_nominal[isel]->Draw("L SAME"); }
    if (f_prior_bintest[isel]) { f_prior_bintest[isel]->SetLineColor(kRed + 1); f_prior_bintest[isel]->SetLineStyle(1); f_prior_bintest[isel]->Draw("L SAME"); }
    TLegend* leg = new TLegend(0.40, 0.72, 0.88, 0.88);
    leg->SetBorderSize(0); leg->SetFillStyle(0);
    if (h_prior_nominal[isel]) leg->AddEntry(h_prior_nominal[isel], "Nominal", "lp");
    if (h_prior_bintest[isel]) leg->AddEntry(h_prior_bintest[isel], "bintest", "lp");
    leg->Draw();
  }
  c->SaveAs("bintest_priors_vs_nominal.pdf");

  // Print numerical comparison of the FIT values at truth bin centers in the
  // truth range we actually quote: [19,24]..[60,70] (bins 3..9).
  std::cout << "\n=== Prior-weight fit values at truth bin centers ===\n";
  std::cout << "  centrality | truth-bin     nominal     bintest    bintest/nominal\n";
  TH1D* ref = new TH1D("ref_truth_bins", "", n_ptbinjet_truth, ptbinjet_truth);
  for (int isel = 0; isel < nSelections; ++isel) {
    if (!f_prior_nominal[isel] || !f_prior_bintest[isel]) continue;
    for (int b = 3; b <= 9; ++b) {
      const double xc = ref->GetBinCenter(b);
      const double fn_val = f_prior_nominal[isel]->Eval(xc);
      const double fb_val = f_prior_bintest[isel]->Eval(xc);
      const double r = (fn_val > 0.0) ? fb_val / fn_val : 0.0;
      std::cout << Form("  %-9s | [%4.0f,%4.0f]    %7.4f     %7.4f       %6.3f\n",
                        sel_label(isel), ref->GetBinLowEdge(b), ref->GetBinLowEdge(b + 1),
                        fn_val, fb_val, r);
    }
  }

  fout->Close();
  fb->Close();
  fn->Close();
  std::cout << "\nWrote " << fout_path << " and bintest_priors_vs_nominal.pdf\n";
}
