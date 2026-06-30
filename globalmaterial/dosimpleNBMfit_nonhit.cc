#include <TFile.h>
#include <TH1.h>
#include <TF1.h>
#include <TTree.h>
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
#include "../Headers/analysiscuts.h"
#include "../Headers/truth_sumet_weight.h"

using namespace std;

TH1* hglauber_nonhit;


double NBD_getValue_nonhit(int n, double mu, double k)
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

double NBDGlauberConv_nonhit(double *x, double *par)
{
  double ihit  = x[0];
  double mu    = par[0];
  double k     = par[1];
  double alpha = par[2];
  double result = 0;

  for (int ib = 2; ib <= hglauber_nonhit->GetNbinsX(); ib++)
  {
    int npart = hglauber_nonhit->GetBinCenter(ib);
    double weight = hglauber_nonhit->GetBinContent(ib);
    if (weight <= 0) continue;

    double nbd = NBD_getValue_nonhit(
        (int)ihit,
        mu * pow(npart, alpha),
        k  * pow(npart, alpha)
    );

    result += nbd * weight;
  }

  return par[3] * result;
}


void dosimpleNBMfit_nonhit()
{
  gStyle->SetOptStat(0);

  const double sphenixposx = 0.61, sphenixposy = 0.87, sphenix_ydiff = 0.07;
  const double xpos = 0.61, ypos = 0.73, ydiff = 0.06;

  // ────────────────────────────────────────────────────────────────────
  // Build the MC MBD charge sum histogram WITHOUT the N_hit requirement,
  // at the best MC scale factor stored in mb_mbd_scale_fit.root.
  // ────────────────────────────────────────────────────────────────────
  const double mbd_scale = GetMbdChargeSumScaleMC();
  std::cout << "Using MC MBD charge sum scale = " << mbd_scale << std::endl;

  TFile *fglauber = new TFile("lemon_oo_hists.root", "read");
  hglauber_nonhit = (TH1D*) fglauber->Get("hNpart");
  if (!fglauber || fglauber->IsZombie() || !hglauber_nonhit) {
    std::cerr << "Failed to open lemon_oo_hists.root or load hNpart" << std::endl;
    return;
  }

  // MC tree (matches MakeBasicHistsMB) — NO weights applied here
  TFile *ftree = TFile::Open("../TTrees/MC/outtree_MB_merged.root", "READ");
  if (!ftree || ftree->IsZombie()) {
    std::cerr << "Failed to open MC TTree" << std::endl;
    return;
  }
  TTree *t = (TTree*) ftree->Get("towerntup");
  if (!t) {
    std::cerr << "Failed to load TTree towerntup" << std::endl;
    return;
  }

  Float_t vz = 0;
  Float_t mbd_charge_south = 0, mbd_charge_north = 0;
  t->SetBranchStatus("*", 0);
  for (const char *br : {"vz", "mbd_charge_south", "mbd_charge_north"})
    t->SetBranchStatus(br, 1);
  t->SetBranchAddress("vz", &vz);
  t->SetBranchAddress("mbd_charge_south", &mbd_charge_south);
  t->SetBranchAddress("mbd_charge_north", &mbd_charge_north);

  TH1D *hMBD = new TH1D("h_mbd_charge_sum_scale_12_nonhit",
                        ";MBD charge sum;Events;scale=1.24, no nhit cut",
                        200, 0, 650);
  hMBD->SetDirectory(nullptr);
  hMBD->Sumw2();

  const Long64_t nentries = t->GetEntries();
  std::cout << "Looping " << nentries << " MC entries (no nhit cut)..." << std::endl;
  for (Long64_t i = 0; i < nentries; ++i) {
    t->GetEntry(i);
    if (i % 1000000 == 0) std::cout << "  entry " << i << " / " << nentries << std::endl;

    const double mbd_charge_sum = mbd_charge_south + mbd_charge_north;
    // Match h_mbd_charge_sum_scale_12 cuts EXCEPT no nhit requirement
    if (!PassAnalysisVzCut(vz)) continue;
    if (!PassAnalysisMbdChargeSumCut(mbd_charge_sum)) continue;

    hMBD->Fill(mbd_charge_sum * mbd_scale);
  }
  ftree->Close();

  // Reset errors to sqrt(N) before fitting for consistency with MakeBasicHistsMB output
  // (the existing dosimpleNBMfit.cc uses default histogram errors from the unweighted-like fill).

  double mu    = 3.5;
  double k     = 1.5;
  double alpha = 1.0;
  double N     = 1000.0;

  double lowfit  = 20;
  double highfunc = 450;
  const double fullRangeMax = hMBD->GetXaxis()->GetXmax();

  TF1 *fNBD = new TF1("nbd_nonhit", NBDGlauberConv_nonhit, 0, fullRangeMax, 4);
  fNBD->SetParameters(mu, k, alpha, N);
  fNBD->SetParNames("mu","k","alpha","N");
  fNBD->SetParLimits(0, 0.5, 20);
  fNBD->SetParLimits(1, 0.2, 10);
  fNBD->FixParameter(2,1);
  fNBD->SetParLimits(3, 1, 5000);

  hMBD->Fit("nbd_nonhit", "RL0", "", lowfit, highfunc);

  TH1D *hFitBinned = (TH1D*) hMBD->Clone("h_fit_binned_nonhit");
  hFitBinned->Reset();
  hFitBinned->SetDirectory(nullptr);
  for (int ib = 1; ib <= hFitBinned->GetNbinsX(); ++ib)
  {
    hFitBinned->SetBinContent(ib, fNBD->Eval(hFitBinned->GetBinCenter(ib)));
    hFitBinned->SetBinError(ib, 0.);
  }

  TCanvas *c1 = new TCanvas("c_mbdnbmfit_nonhit","Fit",800,600);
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
  drawText("no MBD N_{hit} cut", xpos, ypos - ydiff, 1, 16);
  drawText(Form("k = %.3f, #kern[-0.36]{#mu} = %.3f", fNBD->GetParameter(1), fNBD->GetParameter(0)), xpos, ypos - 2 * ydiff, 1, 16);

  pad2->cd();
  TH1D *hratio = (TH1D*) hMBD->Clone("h_data_fit_ratio_nonhit");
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
  hratio->GetYaxis()->SetTitle("MC/Fit");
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

  // event-selection efficiency: same definition as dosimpleNBMfit.cc
  const double binWidth = hMBD->GetBinWidth(1);
  const double fitTotalTF1  = fNBD->Integral(0., fullRangeMax) / binWidth;
  const double dataTotalAll = hMBD->Integral(1, hMBD->GetNbinsX());
  const double event_selection_eff = (fitTotalTF1 > 0) ? 100.0 * dataTotalAll / fitTotalTF1 : 0.0;

  pad2->cd();
  drawText(Form("Event sel. eff. = %.2f%%", event_selection_eff), 0.15, 0.84, 1, 16);

  c1->SaveAs("mbdnbmfit_nonhit.pdf");

  // also dump the histogram + fit for later inspection
  TFile *fout = new TFile("mbdnbmfit_nonhit.root", "recreate");
  hMBD->Write();
  fNBD->Write();
  hratio->Write();
  fout->Close();
}
