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

// pT-binned twin of fit_mbdeff_effall.C. Reads heffall_pt_* + hdenall_pt_* hists
// (which dombdeff fills using jet_sub_calib_pt) and produces fits + per-cent PDFs
// vs calibrated subjet pT. Same pol1-only fit, same plotting style.

namespace
{
  constexpr const char* kInputFile =
      "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/mbdeff.root";
  constexpr const char* kOutputDir =
      "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/mbdeff_effall_plots";
  constexpr const char* kOutputFile =
      "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/mbdeff_effall_pt_fits.root";
  constexpr const char* kBaseDir =
      "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections";
  constexpr double kFitMin = 8.0;
  constexpr double kFitMax = 60.0;
  constexpr int    kRebin  = 1;     // 1 = no rebin (1 GeV binning)
  constexpr double kDrawMin = 8.0;
  constexpr double kDrawMax = 65.0;

  double reduced_chi2(const TF1* fit)
  {
    if (!fit || fit->GetNDF() <= 0) return std::numeric_limits<double>::infinity();
    return fit->GetChisquare() / fit->GetNDF();
  }

  TGraphErrors* make_graph(TH1D* hist, TH1D* hden = nullptr)
  {
    std::vector<double> x, y, ey;

    for (int ib = 1; ib <= hist->GetNbinsX(); ++ib) {
      const double x_center = hist->GetBinCenter(ib);
      const double value = hist->GetBinContent(ib);
      double error = hist->GetBinError(ib);
      const double den = hden ? hden->GetBinContent(ib) : 1.0;
      if (x_center < kFitMin || x_center > kFitMax) continue;
      if (!std::isfinite(value) || !std::isfinite(error)) continue;
      if (den <= 0.0) continue;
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
    graph->SetTitle(";jet p_{T}^{calib} [GeV];MBD efficiency");
    return graph;
  }

  TF1* fit_linear(TGraph* graph, double xmin, double xmax, const char* name)
  {
    if (!graph || graph->GetN() < 2) return nullptr;
    // Peripheral (cent3): pol0; all other centrality bins keep pol1.
    const bool use_pol0 = std::string(name).find("cent3") != std::string::npos;
    TF1* fit = use_pol0 ? new TF1(name, "[0]", xmin, xmax)
                        : new TF1(name, "[0] + [1]*x", xmin, xmax);
    if (use_pol0) fit->SetParameter(0, 0.97);
    else          fit->SetParameters(0.9, 0.0);
    fit->SetLineColor(kBlue + 1);
    fit->SetLineWidth(2);
    graph->Fit(fit, "QRSN0");
    return fit;
  }

  void draw_plot(TH1D* hist, TGraph* graph, TF1* linear, TF1* best, const std::string& label,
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
    frame->GetXaxis()->SetTitle("jet p_{T}^{calib} [GeV]");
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
      // Keep the TF1's fit range (no SetRange override) so the line stops at
      // the actual fit boundary instead of extrapolating in cent3.
      linear->Draw("same");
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

void fit_mbdeff_effall_pt(const bool applyDijetCut = false)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string dijet_tag = applyDijetCut ? "_dijet1" : "_dijet0";
  const std::string output_dir = std::string(kBaseDir) + "/mbdeff_effall_plots" + dijet_tag;
  const std::string output_file = std::string(kBaseDir) + "/mbdeff_effall_pt_fits" + dijet_tag + ".root";
  std::string input_file = std::string(kBaseDir) + "/mbdeff" + dijet_tag + ".root";

  gSystem->mkdir(output_dir.c_str(), true);
  if (!applyDijetCut) gSystem->mkdir(kOutputDir, true);

  TFile* fin = TFile::Open(input_file.c_str(), "READ");
  if (!fin || fin->IsZombie()) {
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
      "heffall_pt_cent0",
      "heffall_pt_cent1",
      "heffall_pt_cent2",
      "heffall_pt_cent3",
      "heffall_pt_all"};

  for (const std::string& name : names) {
    const std::string heff_prefix = "heffall_pt_";
    std::string num_name = name;
    std::string den_name = name;
    if (num_name.rfind(heff_prefix, 0) == 0)
      num_name = "hnumall_pt_" + num_name.substr(heff_prefix.size());
    if (den_name.rfind(heff_prefix, 0) == 0)
      den_name = "hdenall_pt_" + den_name.substr(heff_prefix.size());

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

    auto ep = mbdeff::compute_eff_pair(hnum, hden, name);
    TH1D* hist = ep.h;
    TGraphAsymmErrors* graph = ep.g;
    hist->SetDirectory(nullptr);
    SetGraphStyle2(graph, 8, 0);
    graph->SetMarkerSize(1.3);
    graph->SetLineWidth(2);
    graph->SetTitle(";jet p_{T}^{calib} [GeV];MBD efficiency");
    if (!graph || graph->GetN() < 2) {
      std::cerr << "Not enough valid points to fit " << name << std::endl;
      delete graph;
      delete hist;
      continue;
    }

    TF1* linear = fit_linear(graph, kFitMin, kFitMax, Form("f_linear_%s", name.c_str()));
    TF1* best = linear;
    const double chi2_linear = reduced_chi2(linear);

    std::string label = name;
    if (name == "heffall_pt_all") label = "0-100%";
    else if (name.rfind("heffall_pt_cent", 0) == 0) {
      const int icent = std::stoi(name.substr(std::string("heffall_pt_cent").size()));
      label = cent_str[icent];
    }

    draw_plot(hist, graph, linear, best, label, output_dir);
    if (!applyDijetCut) draw_plot(hist, graph, linear, best, label, kOutputDir);

    fout->cd();
    hist->Write();
    graph->Write();
    if (linear) linear->Write();
    if (fout_legacy) {
      fout_legacy->cd();
      hist->Write();
      graph->Write();
      if (linear) linear->Write();
    }

    std::cout << name << ": best=linear, chi2/ndf(linear)=" << chi2_linear << std::endl;

    delete linear;
    delete graph;
    delete hist;
    delete hnum;
    delete hden;
  }

  fout->Close();
  if (fout_legacy) fout_legacy->Close();
  fin->Close();
  std::cout << "fit_mbdeff_effall_pt: wrote " << output_file
            << (applyDijetCut ? "" : " (+ legacy mbdeff_effall_pt_fits.root)") << std::endl;
}
