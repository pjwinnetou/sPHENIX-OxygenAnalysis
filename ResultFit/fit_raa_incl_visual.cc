// fit_raa_incl_visual.cc
//
// "Original-intention" view of the pol0 / pol1 comparison:
//
//   * Data drawn with stat error bars only, plus a gray total-systematics
//     band (h_sys_total_{up,down}_raa_incl from the combined sys file).
//   * pol0 and pol1 fits use the BIN-DIAGONAL error sqrt(stat^2 + sys^2),
//     so the fitted lines pass through the data points (no Peelle-puzzle
//     bias, no nuisance pulls displacing the bare model from the picture).
//   * The Delta chi^2 quoted in the legend is the diagonal one -- it is
//     NOT the correct hypothesis test when sys are correlated; the formal
//     "is the slope significant?" number must come from the covariance /
//     nuisance fit (see fit_raa_incl_covmat.cc / fit_raa_incl.cc).
//
// This file is the picture; the covmat / NP file is the statistic.

#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace
{
  const std::string kFinalSpectra =
      "../FinalSpectra/final_spectra_OO_dijet0_ptrecoweight0.root";
  const std::string kSysFile =
      "../Systematics/systematics_combined_dijet0_ptrecoweight0.root";
  const double kPtMin = 19.0;
  const double kPtMax = 60.0;
}

void fit_raa_incl_visual()
{
  gStyle->SetOptStat(0);

  TFile* fd = TFile::Open(kFinalSpectra.c_str(), "READ");
  TH1D* h_data = static_cast<TH1D*>(fd->Get("h_raa"));
  if (!h_data) {
    std::cerr << "Cannot find h_raa" << std::endl;
    return;
  }
  h_data->SetDirectory(nullptr);

  TFile* fs = TFile::Open(kSysFile.c_str(), "READ");
  TH1D* h_sys_up = static_cast<TH1D*>(fs->Get("h_sys_total_up_raa_incl"));
  TH1D* h_sys_dn = static_cast<TH1D*>(fs->Get("h_sys_total_down_raa_incl"));
  if (!h_sys_up || !h_sys_dn) {
    std::cerr << "Cannot find total sys hists" << std::endl;
    return;
  }
  h_sys_up->SetDirectory(nullptr);
  h_sys_dn->SetDirectory(nullptr);

  // Build data clone with bin errors = sqrt(stat^2 + sys^2_sym) so that
  // a standard TH1::Fit reproduces the bin-diagonal LSQ that draws a line
  // through the points.
  TH1D* h_fit = static_cast<TH1D*>(h_data->Clone("h_fit_diag"));
  h_fit->SetDirectory(nullptr);

  TGraphAsymmErrors* g_sys = new TGraphAsymmErrors();
  int n_pt = 0;
  for (int ib = 1; ib <= h_data->GetNbinsX(); ++ib) {
    const double pt = h_data->GetBinCenter(ib);
    if (pt < kPtMin || pt > kPtMax) continue;
    const double y   = h_data->GetBinContent(ib);
    const double est = h_data->GetBinError(ib);
    const double up  = std::abs(h_sys_up->GetBinContent(ib)) * y;
    const double dn  = std::abs(h_sys_dn->GetBinContent(ib)) * y;
    const double sym = 0.5 * (up + dn);
    h_fit->SetBinError(ib, std::sqrt(est * est + sym * sym));

    const double w = 0.5 * h_data->GetBinWidth(ib);
    g_sys->SetPoint(n_pt, pt, y);
    g_sys->SetPointError(n_pt, w, w, dn, up);
    ++n_pt;
  }

  // Bin-diagonal LSQ fits, range-restricted.
  TF1* f_pol0 = new TF1("f_pol0", "[0]", kPtMin, kPtMax);
  f_pol0->SetParameter(0, 0.8);
  f_pol0->SetLineColor(kBlue + 1);
  f_pol0->SetLineWidth(2);
  h_fit->Fit(f_pol0, "RQN0");

  TF1* f_pol1 = new TF1("f_pol1", "[0]+[1]*x", kPtMin, kPtMax);
  f_pol1->SetParameter(0, 0.8);
  f_pol1->SetParameter(1, 0.0);
  f_pol1->SetLineColor(kRed + 1);
  f_pol1->SetLineWidth(2);
  h_fit->Fit(f_pol1, "RQN0");

  const double chi2_pol0 = f_pol0->GetChisquare();
  const int    ndf_pol0  = f_pol0->GetNDF();
  const double a0        = f_pol0->GetParameter(0);
  const double a0_err    = f_pol0->GetParError(0);

  const double chi2_pol1 = f_pol1->GetChisquare();
  const int    ndf_pol1  = f_pol1->GetNDF();
  const double a1        = f_pol1->GetParameter(0);
  const double a1_err    = f_pol1->GetParError(0);
  const double b1        = f_pol1->GetParameter(1);
  const double b1_err    = f_pol1->GetParError(1);

  const double dchi2  = chi2_pol0 - chi2_pol1;
  const double sigma  = (dchi2 > 0.0) ? std::sqrt(dchi2) : 0.0;

  std::cout << "\n=== bin-diagonal LSQ (stat (+) sys quadrature) ===" << std::endl;
  std::cout << "  pol0:  a = " << a0 << " +/- " << a0_err
            << "   chi2/ndf = " << chi2_pol0 << "/" << ndf_pol0 << std::endl;
  std::cout << "  pol1:  a = " << a1 << " +/- " << a1_err
            << "   b = " << b1 << " +/- " << b1_err
            << "   chi2/ndf = " << chi2_pol1 << "/" << ndf_pol1 << std::endl;
  std::cout << "  Delta chi^2 = " << dchi2
            << "   (sqrt = " << sigma << " sigma, diagonal only)" << std::endl;

  // ---- drawing
  TCanvas* c = new TCanvas("c_fit_raa_incl_visual",
                          "c_fit_raa_incl_visual", 750, 650);
  c->SetTicks(1, 1);
  c->SetLeftMargin(0.13);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.06);
  c->SetBottomMargin(0.12);

  h_data->SetMarkerStyle(20);
  h_data->SetMarkerColor(kBlack);
  h_data->SetLineColor(kBlack);
  h_data->SetMarkerSize(1.1);
  h_data->GetXaxis()->SetRangeUser(kPtMin, kPtMax);
  h_data->SetMinimum(0.0);
  h_data->SetMaximum(1.4);
  h_data->SetTitle("");
  h_data->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  h_data->GetYaxis()->SetTitle("R_{AA}");
  h_data->GetXaxis()->CenterTitle();
  h_data->GetYaxis()->CenterTitle();
  h_data->Draw("AXIS");

  g_sys->SetFillColorAlpha(kGray + 1, 0.35);
  g_sys->SetLineColor(kGray + 1);
  g_sys->Draw("2 SAME");

  TLine* l1 = new TLine(kPtMin, 1.0, kPtMax, 1.0);
  l1->SetLineStyle(2);
  l1->SetLineColor(kGray + 2);
  l1->Draw();

  f_pol0->Draw("SAME");
  f_pol1->Draw("SAME");
  h_data->Draw("E SAME");

  TLegend* leg = new TLegend(0.42, 0.62, 0.93, 0.88);
  SetLegendStyle(leg);
  leg->SetTextSize(0.028);
  leg->AddEntry(h_data, "R_{AA} inclusive (0-100%), stat", "PE");
  leg->AddEntry(g_sys,  "total sys (source quadrature)", "F");
  leg->AddEntry(f_pol0,
                Form("pol0: a = %.3f #pm %.3f,  #chi^{2}/ndf = %.2f/%d",
                     a0, a0_err, chi2_pol0, ndf_pol0),
                "L");
  leg->AddEntry(f_pol1,
                Form("pol1: b = (%.2f #pm %.2f)#times10^{-3} GeV^{#minus1},  #chi^{2}/ndf = %.2f/%d",
                     b1 * 1e3, b1_err * 1e3, chi2_pol1, ndf_pol1),
                "L");
  leg->AddEntry((TObject*)nullptr,
                Form("#Delta#chi^{2}_{diag} = %.2f  (%.2f #sigma, diag-only)",
                     dchi2, sigma),
                "");
  leg->Draw();

  TLatex tx;
  tx.SetNDC();
  tx.SetTextFont(42);
  tx.SetTextSize(0.034);
  tx.DrawLatex(0.16, 0.90, "#bf{#it{sPHENIX}} Internal");
  tx.DrawLatex(0.16, 0.85, "O+O #sqrt{s_{NN}} = 200 GeV");
  tx.DrawLatex(0.16, 0.80, "anti-k_{t} #it{R}=0.4");
  tx.SetTextSize(0.024);
  tx.DrawLatex(0.16, 0.74,
               "fit err = #sqrt{stat^{2} + sys^{2}}, diagonal only");
  tx.DrawLatex(0.16, 0.71,
               "(use covmat / NP fit for hypothesis test)");

  gSystem->mkdir("plots", true);
  c->SaveAs("plots/c_fit_raa_incl_visual.pdf");

  fd->Close();
  fs->Close();

  std::cout << "\nDone -> plots/c_fit_raa_incl_visual.pdf" << std::endl;
}
