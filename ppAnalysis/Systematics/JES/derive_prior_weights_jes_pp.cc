// Derives the JES-specific prior weight TF1 for the pp analysis.
//
// Mirrors Systematics/JES/derive_prior_weights_jes.cc (OO) but for the
// single-inclusive pp selection. Uses the same sigmoid+gauss form and
// seeds as the nominal pp prior fit (draw_unfold_baseline_pp.cc) — since
// the pp JES variation is small, a single fit recipe is sufficient for
// both jes_up and jes_down.
//
// Input : unfolding_baseline_{jes_tag}_pp.root      (for h_truth_total)
//         unfold_iter_baseline_{jes_tag}_pp.root    (for h_data_unfold_final_pp_baseline_iter1)
// Output: baseline_prior_weights_{jes_tag}_pp.root
//   - h_truth_norm, h_unfold_norm, h_prior_weight
//   - f_prior_weight_pp_sigmoid                     (same name as nominal; per-tag file)
//   - baseline_prior_iter (=1) TParameter
//   PDF: plots_prior_weights_{jes_tag}_pp/c_prior_weight_pp_baseline.pdf

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TFitResultPtr.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TPad.h"
#include "TParameter.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "../../Headers/basicplotutils.h"

namespace
{
TH1D* make_normalized_copy(TH1D* h, const char* newname)
{
  TH1D* out = static_cast<TH1D*>(h->Clone(newname));
  out->SetDirectory(nullptr);
  const double integral = out->Integral();
  if (integral > 0.0) out->Scale(1.0 / integral);
  return out;
}

bool find_valid_fit_range(TH1D* h, double& xmin, double& xmax)
{
  if (!h) return false;
  int first = -1;
  int last = -1;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
    const double value = h->GetBinContent(ib);
    if (!std::isfinite(value) || value <= 0.0) continue;
    if (first < 0) first = ib;
    last = ib;
  }
  if (first < 0 || last < 0 || first >= last) return false;
  xmin = h->GetXaxis()->GetBinLowEdge(first);
  xmax = h->GetXaxis()->GetBinUpEdge(last);
  return xmax > xmin;
}

void find_hist_range(TH1D* h, double& ymin, double& ymax)
{
  ymin = std::numeric_limits<double>::infinity();
  ymax = -std::numeric_limits<double>::infinity();
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
    const double v = h->GetBinContent(ib);
    if (!std::isfinite(v)) continue;
    if (v < ymin) ymin = v;
    if (v > ymax) ymax = v;
  }
  if (!std::isfinite(ymin) || !std::isfinite(ymax) || ymin > ymax) {
    ymin = 0.0;
    ymax = 1.0;
  }
}
}

void derive_prior_weights_jes_pp(const char* jes_tag)
{
  if (std::string(jes_tag) != "jes_up" && std::string(jes_tag) != "jes_down") {
    std::cerr << "derive_prior_weights_jes_pp: invalid jes_tag '" << jes_tag << "'" << std::endl;
    return;
  }

  const std::string baseline_path = Form("unfolding_baseline_%s_pp.root",   jes_tag);
  const std::string iter_path     = Form("unfold_iter_baseline_%s_pp.root", jes_tag);
  const std::string out_path      = Form("baseline_prior_weights_%s_pp.root", jes_tag);
  const std::string plot_dir      = Form("plots_prior_weights_%s_pp", jes_tag);
  gSystem->mkdir(plot_dir.c_str(), true);

  TFile* funfold = TFile::Open(baseline_path.c_str(), "READ");
  TFile* finit   = TFile::Open(iter_path.c_str(),     "READ");
  if (!funfold || funfold->IsZombie() || !finit || finit->IsZombie()) {
    std::cerr << "derive_prior_weights_jes_pp: failed to open inputs for " << jes_tag << std::endl;
    return;
  }

  TH1D* h_truth_total = static_cast<TH1D*>(funfold->Get("h_truth_total"));
  TH1D* h_unfold_iter1 = static_cast<TH1D*>(finit->Get("h_data_unfold_final_pp_baseline_iter1"));
  if (!h_truth_total || !h_unfold_iter1) {
    std::cerr << "derive_prior_weights_jes_pp: missing required histograms for " << jes_tag << std::endl;
    funfold->Close();
    finit->Close();
    return;
  }

  TH1D* h_truth_norm  = make_normalized_copy(h_truth_total,   "h_truth_total_norm");
  TH1D* h_unfold_norm = make_normalized_copy(h_unfold_iter1, "h_unfold_iter1_effcorr_norm");
  TH1D* h_prior_weight = static_cast<TH1D*>(h_unfold_norm->Clone("h_prior_weight"));
  h_prior_weight->SetDirectory(nullptr);
  h_prior_weight->Divide(h_truth_norm);

  double fit_xmin = 0.0, fit_xmax = 0.0;
  TF1* f_prior_weight = nullptr;
  TFitResultPtr fit_result;
  if (find_valid_fit_range(h_prior_weight, fit_xmin, fit_xmax)) {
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
    f_prior_weight = new TF1("f_prior_weight_pp_sigmoid", "1.0",
                             ptbinjet_truth[0], ptbinjet_truth[n_ptbinjet_truth]);
  }

  TFile* fout = TFile::Open(out_path.c_str(), "RECREATE");
  TParameter<int>("baseline_prior_iter", 1).Write();
  h_truth_norm->Write();
  h_unfold_norm->Write();
  h_prior_weight->Write();
  f_prior_weight->Write();
  if (fit_result.Get()) fit_result->Write(Form("fitresult_prior_weight_%s_pp_sigmoid", jes_tag));
  fout->Close();

  gStyle->SetOptStat(0);
  TCanvas* c = new TCanvas(Form("c_prior_%s_pp", jes_tag), "", 800, 800);
  TPad* pad1 = new TPad("pad1", "", 0.0, 0.32, 1.0, 1.0);
  TPad* pad2 = new TPad("pad2", "", 0.0, 0.0, 1.0, 0.32);
  pad1->SetTopMargin(0.08);    pad1->SetBottomMargin(0.0);
  pad1->SetLeftMargin(0.14);   pad1->SetRightMargin(0.04);
  pad1->SetTicks(1, 1);        pad1->SetLogy();
  pad2->SetTopMargin(0.0);     pad2->SetBottomMargin(0.32);
  pad2->SetLeftMargin(0.14);   pad2->SetRightMargin(0.04);
  pad2->SetTicks(1, 1);        pad2->SetGridy();
  c->cd(); pad1->Draw(); pad2->Draw();

  pad1->cd();
  h_truth_norm->SetLineColor(kBlack);
  h_truth_norm->SetMarkerColor(kBlack);
  h_truth_norm->SetMarkerStyle(20);
  h_truth_norm->SetLineWidth(2);
  h_unfold_norm->SetLineColor(kRed + 1);
  h_unfold_norm->SetMarkerColor(kRed + 1);
  h_unfold_norm->SetMarkerStyle(24);
  h_unfold_norm->SetLineWidth(2);
  h_truth_norm->SetTitle("");
  h_truth_norm->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
  h_truth_norm->GetYaxis()->SetTitle("Normalized counts");
  h_truth_norm->GetXaxis()->CenterTitle();
  h_truth_norm->GetYaxis()->CenterTitle();
  h_truth_norm->GetXaxis()->SetLabelSize(0.0);
  h_truth_norm->GetYaxis()->SetTitleSize(0.05);
  h_truth_norm->GetYaxis()->SetLabelSize(0.045);
  h_truth_norm->GetYaxis()->SetTitleOffset(1.20);
  h_truth_norm->Draw("EP");
  h_unfold_norm->Draw("EP SAME");

  TLegend* leg = new TLegend(0.18, 0.16, 0.48, 0.32);
  SetLegendStyle(leg);
  leg->SetTextSize(0.035);
  leg->AddEntry(h_truth_norm,  "Baseline truth", "lep");
  leg->AddEntry(h_unfold_norm, "Baseline data unfold", "lep");
  leg->Draw();
  drawText("#bf{#it{sPHENIX}} Internal",     0.60, 0.87, 1, 22);
  drawText("p+p #sqrt{s} = 200 GeV",         0.60, 0.81, 1, 20);
  drawText(Form("JES %s", jes_tag),          0.60, 0.75, 1, 18);

  pad2->cd();
  double prior_ymin = 0.0, prior_ymax = 0.0;
  find_hist_range(h_prior_weight, prior_ymin, prior_ymax);
  const double prior_span = std::max(prior_ymax - prior_ymin, 1.0);
  prior_ymin = std::min(0.0, prior_ymin - 0.25 * prior_span);
  prior_ymax += 0.50 * prior_span;
  h_prior_weight->SetTitle("");
  h_prior_weight->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
  h_prior_weight->GetYaxis()->SetTitle("Unfold/Truth");
  h_prior_weight->GetXaxis()->CenterTitle();
  h_prior_weight->GetYaxis()->CenterTitle();
  h_prior_weight->GetXaxis()->SetTitleSize(0.10);
  h_prior_weight->GetXaxis()->SetLabelSize(0.085);
  h_prior_weight->GetYaxis()->SetTitleSize(0.10);
  h_prior_weight->GetYaxis()->SetLabelSize(0.085);
  h_prior_weight->GetYaxis()->SetTitleOffset(0.6);
  h_prior_weight->GetYaxis()->SetRangeUser(prior_ymin, prior_ymax);
  h_prior_weight->SetLineColor(kRed + 1);
  h_prior_weight->SetMarkerColor(kRed + 1);
  h_prior_weight->SetMarkerStyle(24);
  h_prior_weight->SetLineWidth(2);
  h_prior_weight->Draw("EP");
  f_prior_weight->SetLineColor(kBlue + 1);
  f_prior_weight->SetLineWidth(2);
  f_prior_weight->Draw("SAME");

  c->SaveAs(Form("%s/c_prior_weight_pp_baseline.pdf", plot_dir.c_str()));
  delete leg;
  delete pad1;
  delete pad2;
  delete c;
  delete h_truth_norm;
  delete h_unfold_norm;
  delete h_prior_weight;
  delete f_prior_weight;

  finit->Close();
  funfold->Close();
  std::cout << "Wrote " << out_path << std::endl;
}
