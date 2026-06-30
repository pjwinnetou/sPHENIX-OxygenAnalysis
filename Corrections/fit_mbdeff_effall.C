#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "../Headers/basicplotutils.h"
#include "eff_kbjeffrey_helper.h"

namespace
{
  constexpr const char* kInputFile =
      "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/mbdeff.root";
  constexpr const char* kOutputDir =
      "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/mbdeff_effall_plots";
  constexpr const char* kOutputFile =
      "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/mbdeff_effall_fits.root";
  constexpr const char* kBaseDir =
      "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections";
  constexpr double kFitMin = 10.0;
  constexpr double kFitMax = 70.0;
  constexpr double kDrawMin = 10.0;
  constexpr double kDrawMax = 75.0;
  constexpr int    kRebin  = 1;     // 1 = no rebin (1 GeV binning)

  double reduced_chi2(const TF1* fit)
  {
    if (!fit || fit->GetNDF() <= 0) return std::numeric_limits<double>::infinity();
    return fit->GetChisquare() / fit->GetNDF();
  }

  TGraphErrors* make_graph(TH1D* hist, TH1D* hden = nullptr)
  {
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> ey;

    for (int ib = 1; ib <= hist->GetNbinsX(); ++ib) {
      const double x_center = hist->GetBinCenter(ib);
      const double value = hist->GetBinContent(ib);
      double error = hist->GetBinError(ib);
      const double den = hden ? hden->GetBinContent(ib) : 1.0;
      if (x_center < kFitMin || x_center > kFitMax) continue;
      if (!std::isfinite(value) || !std::isfinite(error)) continue;
      if (den <= 0.0) continue;
      // Binomial "B" error collapses to 0 when num==den (eff exactly 1).
      // Replace with a Wilson-style placeholder so the chi2 fit still has weight
      // and the point is drawn.
      if (error <= 0.0) error = 1.0 / std::sqrt(den);

      x.push_back(x_center);
      y.push_back(value);
      ey.push_back(error);
    }

    TGraphErrors* graph = new TGraphErrors(x.size());
    graph->SetName(Form("g_%s", hist->GetName()));
    for (int i = 0; i < static_cast<int>(x.size()); ++i) {
      graph->SetPoint(i, x[i], y[i]);
      graph->SetPointError(i, 0.0, ey[i]);
    }

    SetGraphStyle2(graph, 8, 0);
    graph->SetMarkerSize(1.3);
    graph->SetLineWidth(2);
    graph->SetTitle(";jet energy [GeV];MBD efficiency");
    return graph;
  }

  TF1* fit_linear(TGraph* graph, double xmin, double xmax, const char* name)
  {
    if (!graph || graph->GetN() < 2) return nullptr;

    TF1* fit = new TF1(name, "[0] + [1]*x", xmin, xmax);
    fit->SetParameters(0.9, 0.0);
    // Physical prior: MBD efficiency cannot rise with jet energy after the
    // trigger plateau, so constrain slope <= 0. Allows flat or slight decline.
    fit->SetParLimits(1, -0.01, 0.0);
    fit->SetLineColor(kBlue + 1);
    fit->SetLineWidth(2);
    graph->Fit(fit, "QRSN0");
    return fit;
  }

  TF1* fit_exponential(TGraph* graph, double xmin, double xmax, const char* name)
  {
    if (!graph || graph->GetN() < 3) return nullptr;

    double x_first = 0.0, y_first = 0.0;
    double x_last = 0.0, y_last = 0.0;
    graph->GetPoint(0, x_first, y_first);
    graph->GetPoint(graph->GetN() - 1, x_last, y_last);

    TF1* fit = new TF1(name, "[0] + [1]*TMath::Exp([2]*x)", xmin, xmax);
    fit->SetParameters(y_last, y_first - y_last, -0.05);
    fit->SetParLimits(0, -0.5, 1.5);
    fit->SetParLimits(1, -2.0, 2.0);
    fit->SetParLimits(2, -2.0, 2.0);
    fit->SetLineColor(kRed + 1);
    fit->SetLineWidth(2);
    graph->Fit(fit, "QRSN0");
    return fit;
  }

  void draw_plot(TH1D* hist, TGraph* graph, TF1* linear, TF1* expo, TF1* best, const std::string& label,
                 const std::string& output_dir = kOutputDir)
  {
    TCanvas* c = new TCanvas(Form("c_%s", hist->GetName()), "", 800, 700);
    SetBasicCanvas(c);
    c->SetLeftMargin(0.14);
    c->SetBottomMargin(0.13);
    c->SetTopMargin(0.08);
    c->SetRightMargin(0.04);
    c->SetTicks(1, 1);

    TH1D* frame = static_cast<TH1D*>(hist->Clone(Form("hframe_%s", hist->GetName())));
    frame->SetDirectory(nullptr);
    frame->Reset();
    frame->SetTitle("");
    frame->GetXaxis()->SetTitle("jet energy [GeV]");
    frame->GetYaxis()->SetTitle("MBD efficiency");
    frame->GetXaxis()->SetRangeUser(kDrawMin, kDrawMax);
    frame->GetYaxis()->SetRangeUser(0.0, 1.35);
    frame->GetXaxis()->CenterTitle();
    frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleSize(0.045);
    frame->GetYaxis()->SetTitleSize(0.045);
    frame->GetXaxis()->SetLabelSize(0.040);
    frame->GetYaxis()->SetLabelSize(0.040);
    frame->GetYaxis()->SetTitleOffset(1.45);
    frame->GetXaxis()->SetNdivisions(505);
    frame->GetYaxis()->SetNdivisions(505);
    frame->Draw();

    graph->Draw("P SAME");
    frame->Draw("AXIS SAME");

    if (linear) {
      linear->SetLineColor(kBlue + 1);
      linear->SetLineWidth(best == linear ? 3 : 2);
      linear->SetLineStyle(best == linear ? 1 : 2);
      // Do not SetRange here: keep the TF1's own fit range so downstream
      // readers (compare_mc_vs_data_dijet1) don't see misleading extrapolation
      // in cent3, where the fit range is restricted to [10, 30].
      linear->Draw("same");
    }
    if (expo) {
      expo->SetLineColor(kRed + 1);
      expo->SetLineWidth(best == expo ? 3 : 2);
      expo->SetLineStyle(best == expo ? 1 : 2);
      expo->Draw("same");
    }

    TLegend* leg = new TLegend(0.38, 0.51, 0.62, 0.62);
    SetLegendStyle(leg);
    leg->SetTextSize(0.032);
    leg->AddEntry(graph, "Data", "lep");
    if (best) leg->AddEntry(best, "Fit", "l");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.58, 0.84, 1, 24);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", 0.58, 0.78, 1, 22);
    drawText(label.c_str(), 0.58, 0.72, 1, 20);

    const std::string stem = output_dir + "/" + hist->GetName();
    c->SaveAs((stem + ".pdf").c_str());

    delete frame;
    delete leg;
    delete c;
  }
}

// applyDijetCut switches the dijet-specific inputs/outputs.
// applyDijetCut=false  → reads mbdeff_dijet0.root (with mbdeff.root as legacy fallback),
//                        writes mbdeff_effall_fits_dijet0.root + mbdeff_effall_plots_dijet0/
//                        (and also keeps legacy mbdeff_effall_fits.root + mbdeff_effall_plots/).
// applyDijetCut=true   → reads mbdeff_dijet1.root, writes mbdeff_effall_fits_dijet1.root +
//                        mbdeff_effall_plots_dijet1/.
void fit_mbdeff_effall(const bool applyDijetCut = false)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string dijet_tag = applyDijetCut ? "_dijet1" : "_dijet0";
  const std::string output_dir = std::string(kBaseDir) + "/mbdeff_effall_plots" + dijet_tag;
  const std::string output_file = std::string(kBaseDir) + "/mbdeff_effall_fits" + dijet_tag + ".root";
  std::string input_file = std::string(kBaseDir) + "/mbdeff" + dijet_tag + ".root";

  gSystem->mkdir(output_dir.c_str(), true);
  if (!applyDijetCut) gSystem->mkdir(kOutputDir, true);  // legacy plot dir

  TFile* fin = TFile::Open(input_file.c_str(), "READ");
  if (!fin || fin->IsZombie()) {
    // fallback to the legacy mbdeff.root for the dijet0 case
    if (!applyDijetCut) {
      std::cerr << "Falling back to legacy mbdeff.root" << std::endl;
      if (fin) fin->Close();
      input_file = kInputFile;
      fin = TFile::Open(input_file.c_str(), "READ");
    }
    if (!fin || fin->IsZombie()) {
      std::cerr << "Failed to open " << input_file << std::endl;
      return;
    }
  }

  TFile* fout = TFile::Open(output_file.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create " << output_file << std::endl;
    fin->Close();
    return;
  }
  TFile* fout_legacy = (!applyDijetCut) ? TFile::Open(kOutputFile, "RECREATE") : nullptr;

  std::vector<std::string> names = {
      "heffall_cent0",
      "heffall_cent1",
      "heffall_cent2",
      "heffall_cent3",
      "heffall_all"};

  for (const std::string& name : names) {
    // Load num and den, rebin both, redivide with binomial errors so the
    // fit operates on the rebinned efficiency rather than the per-1-GeV hist.
    const std::string heff_prefix = "heffall_";
    std::string num_name = name;
    std::string den_name = name;
    if (num_name.rfind(heff_prefix, 0) == 0)
      num_name = "hnumall_" + num_name.substr(heff_prefix.size());
    if (den_name.rfind(heff_prefix, 0) == 0)
      den_name = "hdenall_" + den_name.substr(heff_prefix.size());

    TH1D* hnum_in = static_cast<TH1D*>(fin->Get(num_name.c_str()));
    TH1D* hden_in = static_cast<TH1D*>(fin->Get(den_name.c_str()));
    if (!hnum_in || !hden_in) {
      std::cerr << "Missing num/den for " << name << std::endl;
      continue;
    }

    TH1D* hnum = static_cast<TH1D*>(hnum_in->Clone(Form("%s_num_rebin", name.c_str())));
    TH1D* hden = static_cast<TH1D*>(hden_in->Clone(Form("%s_den_rebin", name.c_str())));
    hnum->SetDirectory(nullptr);
    hden->SetDirectory(nullptr);
    if (kRebin > 1) {
      hnum->Rebin(kRebin);
      hden->Rebin(kRebin);
    }

    // Build the eff hist + asymmetric-error graph using the Jeffreys-prior
    // credible interval (bounded to [0,1]). Avoids unphysical error bars
    // running above 1 at eff=1 points.
    auto ep = mbdeff::compute_eff_pair(hnum, hden, name);
    TH1D* hist = ep.h;
    TGraphAsymmErrors* graph = ep.g;
    hist->SetDirectory(nullptr);
    SetGraphStyle2(graph, 8, 0);
    graph->SetMarkerSize(1.3);
    graph->SetLineWidth(2);
    graph->SetTitle(";jet energy [GeV];MBD efficiency");
    if (!graph || graph->GetN() < 2) {
      std::cerr << "Not enough valid points to fit " << name << std::endl;
      delete graph;
      delete hist;
      continue;
    }

    TF1* linear = fit_linear(graph, kFitMin, kFitMax, Form("f_linear_%s", name.c_str()));
    TF1* expo = nullptr;  // exponential disabled; pol1 only.
    TF1* best = linear;
    const double chi2_linear = reduced_chi2(linear);

    std::string label = name;
    if (name == "heffall_all") label = "0-100%";
    else if (name.rfind("heffall_cent", 0) == 0) {
      const int icent = std::stoi(name.substr(std::string("heffall_cent").size()));
      label = cent_str[icent];
    }

    draw_plot(hist, graph, linear, expo, best, label, output_dir);
    if (!applyDijetCut) draw_plot(hist, graph, linear, expo, best, label, kOutputDir);

    fout->cd();
    hist->Write();
    graph->Write();
    if (linear) linear->Write();
    if (expo) expo->Write();
    if (fout_legacy) {
      fout_legacy->cd();
      hist->Write();
      graph->Write();
      if (linear) linear->Write();
      if (expo) expo->Write();
    }

    std::cout << name << ": ";
    if (best == linear) std::cout << "best=linear";
    else std::cout << "best=none";
    std::cout << ", chi2/ndf(linear)=" << chi2_linear << std::endl;

    delete expo;
    delete linear;
    delete graph;
    delete hist;
    delete hnum;
    delete hden;
  }

  fout->Close();
  if (fout_legacy) fout_legacy->Close();
  fin->Close();
  std::cout << "fit_mbdeff_effall: wrote " << output_file
            << (applyDijetCut ? "" : " (+ legacy mbdeff_effall_fits.root)") << std::endl;
}
