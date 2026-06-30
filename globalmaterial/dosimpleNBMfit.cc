#include <TFile.h>
#include <TH1.h>
#include <TF1.h>
#include <TMath.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TLine.h>
#include <TPad.h>
#include <TParameter.h>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"

using namespace std;

TH1* hglauber;


double NBD_getValue(int n, double mu, double k)
{
  double F;
  double f;

  if (n + k > 100.0)
  {
    F  = TMath::LnGamma(n + k) - TMath::LnGamma(n + 1.) - TMath::LnGamma(k);
    f  = n * TMath::Log(mu / k) - (n + k) * TMath::Log(1.0 + mu / k);
    F  = TMath::Exp(F + f);
  }
  else
  {
    F  = TMath::Gamma(n + k) / (TMath::Gamma(n + 1.) * TMath::Gamma(k));
    f  = TMath::Exp(n * TMath::Log(mu / k) - (n + k) * TMath::Log(1.0 + mu / k));
    F *= f;
  }

  return F;
}

double NBDGlauberConv(double *x, double *par)
{
  double ihit  = x[0];
  double mu    = par[0];
  double k     = par[1];
  double alpha = par[2];
  double result = 0;

  for (int ib = 2; ib <= hglauber->GetNbinsX(); ib++)
  {
    int npart = hglauber->GetBinCenter(ib);
    double weight = hglauber->GetBinContent(ib);
    if (weight <= 0) continue;

    double nbd = NBD_getValue(
        (int)ihit,
        mu * pow(npart, alpha),
        k  * pow(npart, alpha)
    );

    result += nbd * weight;
  }

  return par[3] * result;
}


void dosimpleNBMfit()
{
  gStyle->SetOptStat(0);

  const double sphenixposx = 0.61, sphenixposy = 0.87, sphenix_ydiff = 0.07;
  const double xpos = 0.61, ypos = 0.73, ydiff = 0.06;

  TFile *fglauber= new TFile("lemon_oo_hists.root","read");
  hglauber= (TH1D*) fglauber->Get("hNpart");
  if (!fglauber || fglauber->IsZombie() || !hglauber) {
    std::cerr << "Failed to open lemon_oo_hists.root or load hNpart" << std::endl;
    return;
  }

  double mu    = 3.5;
  double k     = 1.5;
  double alpha = 1.0;
  double N     = 1000.0;

  // Read the MC MBD charge sum at the best scale factor from mb_mbd_scale_fit.root
  // (which is also what GetMbdChargeSumScaleMC() returns), via best_scale_index.
  double lowfit  = 20;
  double highfunc = 450;

  TFile *fscale = TFile::Open("../Corrections/mb_mbd_scale_fit.root","read");
  TParameter<int> *p_idx = (fscale && !fscale->IsZombie()) ? (TParameter<int>*) fscale->Get("best_scale_index") : nullptr;
  if (!p_idx) {
    std::cerr << "Failed to read best_scale_index from mb_mbd_scale_fit.root" << std::endl;
    return;
  }
  const int best_idx = p_idx->GetVal();
  if (fscale) fscale->Close();
  std::cout << "Using h_mbd_charge_sum_scale_" << best_idx
            << " (scale = " << GetMbdChargeSumScaleMC() << ")" << std::endl;

  TFile *fin = TFile::Open("../HistMaker/histmb_isMC1.root","read");
  TH1D* hMBD = (TH1D*) fin->Get(Form("h_mbd_charge_sum_scale_%d", best_idx));
  if (!fin || fin->IsZombie() || !hMBD) {
    std::cerr << "Failed to open ../HistMaker/histmb_isMC1.root or load h_mbd_charge_sum_scale_" << best_idx << std::endl;
    return;
  }

  const double fullRangeMax = hMBD->GetXaxis()->GetXmax();

  TF1 *fNBD = new TF1("nbd", NBDGlauberConv, 0, fullRangeMax, 4);
  fNBD->SetParameters(mu, k, alpha, N);
  fNBD->SetParNames("mu","k","alpha","N");

  fNBD->SetParLimits(0, 0.5, 20);
  fNBD->SetParLimits(1, 0.2, 10);
  fNBD->FixParameter(2,1);
  fNBD->SetParLimits(3, 1, 5000);

  hMBD->Fit("nbd", "RL0", "", lowfit, highfunc);
  TH1D *hFitBinned = (TH1D*) hMBD->Clone("h_fit_binned");
  hFitBinned->Reset();
  hFitBinned->SetDirectory(nullptr);
  for (int ib = 1; ib <= hFitBinned->GetNbinsX(); ++ib)
  {
    hFitBinned->SetBinContent(ib, fNBD->Eval(hFitBinned->GetBinCenter(ib)));
    hFitBinned->SetBinError(ib, 0.);
  }
  TCanvas *c1 = new TCanvas("c_mbdnbmfit","Fit",800,600);
  TPad *pad1 = new TPad("pad1", "", 0., 0.30, 1., 1.);
  TPad *pad2 = new TPad("pad2", "", 0., 0.,   1., 0.30);
  pad1->SetBottomMargin(0.02);
  pad1->SetTopMargin(0.05);
  pad1->SetLeftMargin(0.13);
  pad1->SetRightMargin(0.05);
  pad2->SetTopMargin(0.02);
  pad2->SetBottomMargin(0.28);
  pad2->SetLeftMargin(0.13);
  pad2->SetRightMargin(0.05);
  pad1->SetTicks(1,1);
  pad2->SetTicks(1,1);
  pad1->SetLogy();
  pad1->Draw();
  pad2->Draw();

  pad1->cd();
  hMBD->SetTitle("");
  hMBD->SetMarkerStyle(kFullCircle);
  hMBD->SetMarkerColor(kBlack);
  hMBD->SetLineColor(kBlack);
  hMBD->SetLineWidth(2);
  hMBD->GetXaxis()->SetRangeUser(0, highfunc);
  hMBD->GetXaxis()->SetLabelSize(0);
  hMBD->GetXaxis()->SetTitleSize(0);
  hMBD->GetYaxis()->SetTitle("Events");
  hMBD->GetYaxis()->CenterTitle();
  hMBD->GetYaxis()->SetTitleFont(43);  hMBD->GetYaxis()->SetTitleSize(19);
  hMBD->GetYaxis()->SetLabelFont(43);  hMBD->GetYaxis()->SetLabelSize(17);
  hMBD->GetYaxis()->SetTitleOffset(1.5);
  hMBD->SetMinimum(0.5);
  hMBD->SetMaximum(hMBD->GetMaximum() * 2.2);
  hMBD->Draw("E");

  fNBD->SetLineColor(kRed+1);
  fNBD->SetLineWidth(3);
  fNBD->SetNpx(2000);
  fNBD->Draw("same");

  TLine *fitStart = new TLine(lowfit, hMBD->GetMinimum(), lowfit, hMBD->GetMaximum()/2.0);
  fitStart->SetLineStyle(2);
  fitStart->SetLineColor(kGray+2);
  fitStart->Draw();

  TLegend *leg = new TLegend(0.22, 0.62, 0.40, 0.78);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.035);
  leg->AddEntry(hMBD, "Hijing", "lep");
  leg->AddEntry(fNBD, "NBD #kern[-0.4]{#otimes} Glauber fit", "l");
  leg->Draw();

  drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
  drawText("O+O #kern[-0.37]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
  drawText("|v_{z}| < 60 cm", xpos, ypos, 1, 16);
  drawText("MBD N_{hit}^{N&S} #kern[-0.38]{#geq} 1", xpos, ypos - ydiff, 1, 16);
  drawText(Form("k = %.3f, #kern[-0.36]{#mu} = %.3f", fNBD->GetParameter(1), fNBD->GetParameter(0)), xpos, ypos - 2 * ydiff, 1, 16);
  //drawText("Best MB scale: x1.24", xpos, ypos - 2*ydiff, 1, 16);
  //drawText(Form("Fit range: %.0f < Q_{MBD} < %.0f", lowfit, highfunc), xpos, ypos - 3*ydiff, 1, 16);

  pad2->cd();
  TH1D *hratio = (TH1D*) hMBD->Clone("h_data_fit_ratio");
  hratio->Reset();
  for (int ib = 1; ib <= hratio->GetNbinsX(); ++ib)
  {
    const double data = hMBD->GetBinContent(ib);
    const double fit = hFitBinned->GetBinContent(ib);
    hratio->SetBinContent(ib, (fit > 0) ? data / fit : 0.);
    hratio->SetBinError(ib, 0.);
  }
  hratio->SetMarkerStyle(kOpenSquare);
  hratio->SetMarkerColor(kRed+1);
  hratio->SetLineColor(kRed+1);
  hratio->SetLineWidth(2);
  hratio->GetXaxis()->SetRangeUser(0, highfunc);
  hratio->GetXaxis()->SetTitle("MBD charge sum");
  hratio->GetYaxis()->SetTitle("Data/Fit");
  hratio->GetXaxis()->CenterTitle();
  hratio->GetYaxis()->CenterTitle();
  hratio->GetXaxis()->SetTitleFont(43);  hratio->GetXaxis()->SetTitleSize(19);
  hratio->GetXaxis()->SetLabelFont(43);  hratio->GetXaxis()->SetLabelSize(17);
  hratio->GetXaxis()->SetTitleOffset(1.2);
  hratio->GetYaxis()->SetTitleFont(43);  hratio->GetYaxis()->SetTitleSize(19);
  hratio->GetYaxis()->SetLabelFont(43);  hratio->GetYaxis()->SetLabelSize(17);
  hratio->GetYaxis()->SetTitleOffset(1.5);
  hratio->GetYaxis()->SetNdivisions(504);
  hratio->GetYaxis()->SetRangeUser(0.41, 1.49);
  hratio->Draw("hist");

  TLine *unity = new TLine(0, 1., highfunc, 1.);
  unity->SetLineStyle(2);
  unity->SetLineColor(kGray+2);
  unity->Draw();

  // ---------- Build one deterministic CDF from the fitted TF1 ----------
  const int nCdfSteps = 200000;
  const double dxCdf = fullRangeMax / nCdfSteps;
  std::vector<double> xCdf(nCdfSteps + 1, 0.);
  std::vector<double> cdf(nCdfSteps + 1, 0.);
  double prevY = fNBD->Eval(0.);
  for (int i = 1; i <= nCdfSteps; ++i)
  {
    const double x = i * dxCdf;
    const double y = fNBD->Eval(x);
    xCdf[i] = x;
    cdf[i] = cdf[i - 1] + 0.5 * (prevY + y) * dxCdf;
    prevY = y;
  }

  auto integralFromCdf = [&](double xlo, double xhi) -> double
  {
    if (xhi < xlo) std::swap(xlo, xhi);
    xlo = std::max(0.0, std::min(fullRangeMax, xlo));
    xhi = std::max(0.0, std::min(fullRangeMax, xhi));

    auto cdfAt = [&](double x) -> double
    {
      if (x <= 0.) return 0.;
      if (x >= fullRangeMax) return cdf.back();
      const int idx = std::min((int)(x / dxCdf), nCdfSteps - 1);
      const double frac = (x - xCdf[idx]) / dxCdf;
      return cdf[idx] + frac * (cdf[idx + 1] - cdf[idx]);
    };

    return cdfAt(xhi) - cdfAt(xlo);
  };

  const double fitTotalForCent = integralFromCdf(0., fullRangeMax);
  const double binWidth = hMBD->GetBinWidth(1);
  // TF1::Integral returns area in x, while TH1::Integral returns counts summed over bins.
  // Convert the TF1 area back to expected counts by dividing by the histogram bin width.
  const double fitTotalTF1  = fNBD->Integral(0., fullRangeMax) / binWidth;
  const double dataTotalAll = hMBD->Integral(1, hMBD->GetNbinsX());
  const double event_selection_eff = (fitTotalTF1 > 0) ? 100.0 * dataTotalAll / fitTotalTF1 : 0.0;

  pad2->cd();
  drawText(Form("Event sel. eff. = %.2f%%", event_selection_eff), 0.15, 0.84, 1, 16);

  c1->SaveAs("mbdnbmfit.pdf");

  // ---------- CENTRALITY BOUNDARIES FROM TF1 ----------
  // Use the same precomputed CDF for both boundary-finding and the cross-check.
  // That makes the 1% fractions numerically identical by construction.
  auto findCentBounds = [&](int nDiv) -> std::vector<double>
  {
    // xbounds[0] = upper edge (0% = most central), xbounds[nDiv] = lower edge
    std::vector<double> xb(nDiv + 1, 0.);
    xb[0] = fullRangeMax;
    for (int ip = 1; ip <= nDiv; ip++)
    {
      const double targetCdf = (1.0 - ip / (double)nDiv) * fitTotalForCent;
      auto it = std::lower_bound(cdf.begin(), cdf.end(), targetCdf);
      if (it == cdf.begin()) xb[ip] = 0.;
      else if (it == cdf.end()) xb[ip] = fullRangeMax;
      else
      {
        const int idx = it - cdf.begin();
        const double c1 = cdf[idx - 1];
        const double c2 = cdf[idx];
        const double x1 = xCdf[idx - 1];
        const double x2 = xCdf[idx];
        const double frac = (c2 > c1) ? (targetCdf - c1) / (c2 - c1) : 0.;
        xb[ip] = x1 + frac * (x2 - x1);
      }
    }
    return xb;
  };

  // 5% boundaries
  {
    auto xb = findCentBounds(20);
    std::ofstream out("centrality_bounds_5pct.txt");
    out << "# percent_low percent_high x_cut\n";
    out << std::setprecision(17);
    for (int ip = 1; ip <= 20; ip++)
      out << (ip - 1) * 5 << " " << ip * 5 << " " << xb[ip] << "\n";
    out.close();
    std::cout << "Done. Output: centrality_bounds_5pct.txt\n";
  }

  // 1% boundaries
  auto xb1 = findCentBounds(100);
  {
    std::ofstream out1("centrality_bounds_1pct.txt");
    out1 << "# percent_low percent_high x_cut\n";
    out1 << std::setprecision(17);
    for (int ip = 1; ip <= 100; ip++)
      out1 << (ip - 1) << " " << ip << " " << xb1[ip] << "\n";
    out1.close();
    std::cout << "Done. Output: centrality_bounds_1pct.txt\n";
  }

  std::cout << "\n===== Wide centrality bin boundaries (MBD charge sum) =====\n";
  std::cout << std::fixed << std::setprecision(4);
  std::cout << "0-20%:   " << xb1[20] << " <  Q_MBD < " << xb1[0]  << "\n";
  std::cout << "20-40%:  " << xb1[40] << " <  Q_MBD < " << xb1[20] << "\n";
  std::cout << "40-60%:  " << xb1[60] << " <  Q_MBD < " << xb1[40] << "\n";
  std::cout << "60-80%:  " << xb1[80] << " <  Q_MBD < " << xb1[60] << "\n";
  std::cout << "===========================================================\n";

  // ---------- CENTRALITY UNIFORMITY CHECK (read back from saved txt) ----------
  std::vector<double> xb1_from_file(101, 0.);
  xb1_from_file[0] = fullRangeMax;
  {
    std::ifstream in1("centrality_bounds_1pct.txt");
    std::string line;
    while (std::getline(in1, line))
    {
      if (line.empty() || line[0] == '#') continue;
      int percent_low = -1;
      int percent_high = -1;
      double x_cut = 0.;
      std::istringstream iss(line);
      if (!(iss >> percent_low >> percent_high >> x_cut)) continue;
      if (percent_low >= 0 && percent_low < 100 && percent_high == percent_low + 1)
      {
        xb1_from_file[percent_high] = x_cut;
      }
    }
  }

  TH1D *hCentUnif = new TH1D("hCentUnif", "", 100, 0, 100);
  double minBinFraction = 1e9;
  double maxBinFraction = -1e9;
  for (int ic = 0; ic < 100; ic++)
  {
    const double integral = integralFromCdf(xb1_from_file[ic + 1], xb1_from_file[ic]);
    const double binFractionPct = (fitTotalForCent > 0) ? integral / fitTotalForCent * 100. : 0.;
    hCentUnif->SetBinContent(ic + 1, binFractionPct);
    minBinFraction = std::min(minBinFraction, binFractionPct);
    maxBinFraction = std::max(maxBinFraction, binFractionPct);
  }
  const double debug_min_pct_of_expected = minBinFraction / 1.0 * 100.0;
  const double debug_max_pct_of_expected = maxBinFraction / 1.0 * 100.0;
  std::cout << Form("Debug centrality check: min/max 1%%-bin fraction = %.15f%% / %.15f%%", minBinFraction, maxBinFraction) << std::endl;
  std::cout << Form("Debug centrality check: min/max relative to expected 1%% = %.15f%% / %.15f%%", debug_min_pct_of_expected, debug_max_pct_of_expected) << std::endl;

  TCanvas *c2 = new TCanvas("c_centunif", "Centrality Uniformity", 600, 500);
  c2->SetLeftMargin(0.13);
  c2->SetRightMargin(0.05);
  c2->SetBottomMargin(0.13);
  c2->SetTopMargin(0.05);
  c2->SetTicks(1, 1);

  hCentUnif->SetMarkerStyle(kFullCircle);
  hCentUnif->SetMarkerSize(0.7);
  hCentUnif->SetMarkerColor(kBlack);
  hCentUnif->SetLineColor(kBlack);
  hCentUnif->GetXaxis()->SetTitle("Centrality (%)");
  hCentUnif->GetYaxis()->SetTitle("TF1 fraction per 1% bin (%)");
  hCentUnif->GetXaxis()->CenterTitle();
  hCentUnif->GetYaxis()->CenterTitle();
  hCentUnif->GetXaxis()->SetTitleFont(43); hCentUnif->GetXaxis()->SetTitleSize(19);
  hCentUnif->GetXaxis()->SetLabelFont(43); hCentUnif->GetXaxis()->SetLabelSize(17);
  hCentUnif->GetYaxis()->SetTitleFont(43); hCentUnif->GetYaxis()->SetTitleSize(19);
  hCentUnif->GetYaxis()->SetLabelFont(43); hCentUnif->GetYaxis()->SetLabelSize(17);
  hCentUnif->GetYaxis()->SetTitleOffset(1.6);
  hCentUnif->GetYaxis()->SetRangeUser(0., 2.);
  hCentUnif->Draw("hist P");

  TLine *lflat = new TLine(0., 1., 100., 1.);
  lflat->SetLineStyle(2);
  lflat->SetLineColor(kRed + 1);
  lflat->SetLineWidth(2);
  lflat->Draw();

  drawText("#bf{#it{sPHENIX}} Internal", 0.55, 0.87, 1, 17);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.55, 0.80, 1, 17);

  c2->SaveAs("centrality_uniformity_check.pdf");
  std::cout << "Done. Output: centrality_uniformity_check.pdf\n";
}
