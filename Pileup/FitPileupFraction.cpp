#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TMinuit.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

using namespace std;

// globals for TMinuit fcn
TH1D *gdata, *gh1, *gh2, *gh3;
Double_t gN;
Double_t gQmin = 100.;  // only fit bins with center >= gQmin

void chi2fcn(Int_t &, Double_t *, Double_t &f, Double_t *par, Int_t)
{
    // Free yields rather than fractions: lets total normalization breathe
    // instead of forcing f0+f1+f2=1 which absorbs bulk-shape mismatch into f1,f2.
    Double_t N0 = par[0];
    Double_t N1 = par[1];
    Double_t N2 = par[2];
    Double_t I1 = gh1->Integral();
    Double_t I2 = gh2->Integral();
    Double_t I3 = gh3->Integral();

    Double_t chi2 = 0;
    for (Int_t i = 1; i <= gdata->GetNbinsX(); ++i) {
        if (gdata->GetBinCenter(i) < gQmin) continue;
        Double_t d = gdata->GetBinContent(i);
        if (d == 0) continue;
        Double_t model = N0 * gh1->GetBinContent(i) / I1
                       + N1 * gh2->GetBinContent(i) / I2
                       + N2 * gh3->GetBinContent(i) / I3;
        if (model <= 0) continue;
        // Pearson form: variance from model, behaves better in low-count tail.
        chi2 += (d - model) * (d - model) / model;
    }
    f = chi2;
}

void FitPileupFraction()
{
  gStyle->SetOptStat(0);
  double sphenixposx = 0.63;
  double sphenixposy = 0.87;
  double sphenixposx2d = 0.14;
  double sphenixposy2d = 0.93;

  double sphenix_xdiff = 0.3;
  double sphenix_ydiff = 0.07;
  double xpos = 0.66;
  double xposbkgrm = 0.61;
  double ypos = 0.71;
  double ydiff =0.06;
  double xpos2d = 0.63;
  double ypos2d = 0.83;
  double ydiff2d =0.06;

  double vzcut = 60;
  double etacut = 0.7;
  double etacutbkgrm = 0.7;
  double ptcut = 10;

  // --- load data ---
  TFile *fdata = TFile::Open("data_mbd_charge_sum_nocut.root");
  if (!fdata || fdata->IsZombie()) { cerr << "Failed to open data_mbd_charge_sum_nocut.root" << endl; return; }
  TH1D *hdata = (TH1D*)fdata->Get("h_mbd_charge_sum");
  if (!hdata) { cerr << "h_mbd_charge_sum not found" << endl; return; }
  hdata->SetDirectory(nullptr);
  fdata->Close();

  // --- load templates ---
  TFile *ftmpl = TFile::Open("out_mbdchargesum_pileup.root");
  if (!ftmpl || ftmpl->IsZombie()) { cerr << "Failed to open out_mbdchargesum_pileup.root" << endl; return; }
  TH1D *h1 = (TH1D*)ftmpl->Get("h_nopileup");
  TH1D *h2 = (TH1D*)ftmpl->Get("h_pileup");
  TH1D *h3 = (TH1D*)ftmpl->Get("h_triplepileup");
  if (!h1 || !h2 || !h3) { cerr << "One or more templates not found" << endl; return; }
  h1->SetDirectory(nullptr);
  h2->SetDirectory(nullptr);
  h3->SetDirectory(nullptr);
  ftmpl->Close();

  // set globals
  gdata = hdata;
  gh1   = h1;
  gh2   = h2;
  gh3   = h3;
  gN    = hdata->Integral();

  // --- chi2 minimization via TMinuit: free yields (N0, N1, N2) ---
  TMinuit minuit(3);
  minuit.SetFCN(chi2fcn);
  minuit.SetPrintLevel(-1);

  // Yields initialized at (0.99, 0.005, 5e-4) * gN
  minuit.DefineParameter(0, "N0", 0.99   * gN, 0.01  * gN, 0.0, 2.0 * gN);
  minuit.DefineParameter(1, "N1", 0.005  * gN, 1e-4  * gN, 0.0, 0.5 * gN);
  minuit.DefineParameter(2, "N2", 0.0005 * gN, 1e-5  * gN, 0.0, 0.5 * gN);

  minuit.Migrad();

  Double_t N0, N0err, N1, N1err, N2, N2err;
  minuit.GetParameter(0, N0, N0err);
  minuit.GetParameter(1, N1, N1err);
  minuit.GetParameter(2, N2, N2err);
  Double_t Ntot = N0 + N1 + N2;
  Double_t f0 = N0 / Ntot;
  Double_t f1 = N1 / Ntot;
  Double_t f2 = N2 / Ntot;
  Double_t f0err = N0err / Ntot;
  Double_t f1err = N1err / Ntot;
  Double_t f2err = N2err / Ntot;

  Double_t chi2min;
  Int_t    ndf = 0, npar = 3, ierr;
  minuit.mnstat(chi2min, N0err /*ignored*/, N1err /*ignored*/, npar, npar, ierr);
  for (Int_t i = 1; i <= hdata->GetNbinsX(); ++i)
    if (hdata->GetBinCenter(i) >= gQmin && hdata->GetBinContent(i) > 0) ndf++;
  ndf -= 3;

  std::cout << "Fit range: Q >= " << gQmin << "  Sum of yields = " << Ntot
            << "  Data integral = " << gN << "  (ratio = " << Ntot / gN << ")" << std::endl;

  cout << "=== Chi2 fit result ===" << endl;
  cout << "No-pileup fraction     f0 = " << f0 << " +/- " << f0err << endl;
  cout << "Double-pileup fraction f1 = " << f1 << " +/- " << f1err << endl;
  cout << "Triple-pileup fraction f2 = " << f2 << " +/- " << f2err << endl;
  cout << "Chi2 / NDF = " << chi2min << " / " << ndf << endl;

  // --- build model histogram for plotting (use fitted yields) ---
  TH1D *hmodel = (TH1D*)hdata->Clone("hmodel");
  hmodel->Reset();
  for (Int_t i = 1; i <= hdata->GetNbinsX(); ++i) {
    Double_t val = N0 * h1->GetBinContent(i) / h1->Integral()
                 + N1 * h2->GetBinContent(i) / h2->Integral()
                 + N2 * h3->GetBinContent(i) / h3->Integral();
    hmodel->SetBinContent(i, val);
  }
  hmodel->SetLineColor(kRed);
  hmodel->SetLineWidth(2);

  TH1D *hcomp0 = (TH1D*)h1->Clone("hcomp0");
  hcomp0->Scale(N0 / h1->Integral());
  hcomp0->SetLineColor(kGray+3); hcomp0->SetLineWidth(2);
  hcomp0->SetFillColorAlpha(kGray+2, 0.5); hcomp0->SetFillStyle(1001);

  TH1D *hcomp1 = (TH1D*)h2->Clone("hcomp1");
  hcomp1->Scale(N1 / h2->Integral());
  hcomp1->SetLineColor(kBlue); hcomp1->SetLineWidth(2);
  hcomp1->SetFillColorAlpha(kBlue, 0.3); hcomp1->SetFillStyle(1001);

  TH1D *hcomp2 = (TH1D*)h3->Clone("hcomp2");
  hcomp2->Scale(N2 / h3->Integral());
  hcomp2->SetLineColor(kGreen+2); hcomp2->SetLineWidth(2);
  hcomp2->SetFillColorAlpha(kGreen+2, 0.3); hcomp2->SetFillStyle(1001);

  hdata->SetMarkerStyle(20);
  hdata->SetMarkerSize(0.7);

  TCanvas *c = new TCanvas("c_pileup_fit", "Pileup fraction fit", 800, 750);
  TPad *pad1 = new TPad("pad1", "", 0., 0.30, 1., 1.);
  TPad *pad2 = new TPad("pad2", "", 0., 0.00, 1., 0.30);
  pad1->SetBottomMargin(0.02);
  pad1->SetTopMargin(0.05);
  pad1->SetRightMargin(0.05);
  pad1->SetLeftMargin(0.13);
  pad1->SetTicks(1,1);
  pad1->SetLogy();
  pad2->SetTopMargin(0.02);
  pad2->SetBottomMargin(0.28);
  pad2->SetRightMargin(0.05);
  pad2->SetLeftMargin(0.13);
  pad2->SetTicks(1,1);
  pad1->Draw();
  pad2->Draw();

  pad1->cd();
  hdata->GetXaxis()->SetLabelSize(0);
  hdata->GetXaxis()->SetTitleSize(0);
  hdata->GetYaxis()->CenterTitle();
  hdata->GetYaxis()->SetTitle("Counts");
  hdata->GetYaxis()->SetTitleFont(43); hdata->GetYaxis()->SetTitleSize(20);
  hdata->GetYaxis()->SetLabelFont(43); hdata->GetYaxis()->SetLabelSize(18);
  hdata->GetYaxis()->SetTitleOffset(1.4);
  hdata->Draw("E");
  hcomp0->Draw("hist same");
  hcomp1->Draw("hist same");
  hcomp2->Draw("hist same");
  hmodel->Draw("hist same");

  TLegend *leg = new TLegend(0.52, 0.40, 0.88, 0.68);
  SetLegendStyle(leg);
  leg->AddEntry(hdata,  "Data", "ep");
  leg->AddEntry(hmodel, "Total fit", "l");
  leg->AddEntry(hcomp0, Form("No-pileup      f=%.4f #pm %.4f", f0, f0err), "f");
  leg->AddEntry(hcomp1, Form("Double-pileup  f=%.4f #pm %.4f", f1, f1err), "f");
  leg->AddEntry(hcomp2, Form("Triple-pileup  f=%.4f #pm %.4f", f2, f2err), "f");
  leg->Draw("same");
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
  drawText("|v_{z}| < 60 cm",sphenixposx, sphenixposy-sphenix_ydiff*2,1,15);
  drawText("MBD N_{hit}^{N&S}>=1",sphenixposx, sphenixposy-sphenix_ydiff*3,1,15);

  pad2->cd();
  TH1D *hRatio = (TH1D*) hcomp0->Clone("h_nopileup_over_total");
  hRatio->Reset();
  for (Int_t i = 1; i <= hcomp0->GetNbinsX(); ++i) {
    Double_t mtot = hmodel->GetBinContent(i);
    Double_t m0   = hcomp0->GetBinContent(i);
    hRatio->SetBinContent(i, (mtot > 0) ? m0 / mtot : 0.);
    hRatio->SetBinError(i, 0.);
  }
  hRatio->SetMarkerStyle(20);
  hRatio->SetMarkerSize(0.6);
  hRatio->SetMarkerColor(kBlack);
  hRatio->SetLineColor(kBlack);
  hRatio->SetLineWidth(2);
  hRatio->SetFillStyle(0);
  hRatio->SetTitle("");
  hRatio->GetXaxis()->SetTitle("MBD charge sum");
  hRatio->GetYaxis()->SetTitle("No-pileup / Total");
  hRatio->GetXaxis()->CenterTitle();
  hRatio->GetYaxis()->CenterTitle();
  hRatio->GetXaxis()->SetTitleFont(43); hRatio->GetXaxis()->SetTitleSize(20);
  hRatio->GetXaxis()->SetLabelFont(43); hRatio->GetXaxis()->SetLabelSize(18);
  hRatio->GetXaxis()->SetTitleOffset(1.2);
  hRatio->GetYaxis()->SetTitleFont(43); hRatio->GetYaxis()->SetTitleSize(20);
  hRatio->GetYaxis()->SetLabelFont(43); hRatio->GetYaxis()->SetLabelSize(18);
  hRatio->GetYaxis()->SetTitleOffset(1.4);
  hRatio->GetYaxis()->SetNdivisions(505);
  hRatio->GetYaxis()->SetRangeUser(-0.05, 1.10);
  hRatio->Draw("hist L");

  TLine *lUnity = new TLine(hRatio->GetXaxis()->GetXmin(), 1., hRatio->GetXaxis()->GetXmax(), 1.);
  lUnity->SetLineStyle(2); lUnity->SetLineColor(kGray+2); lUnity->Draw();
  TLine *lZero  = new TLine(hRatio->GetXaxis()->GetXmin(), 0., hRatio->GetXaxis()->GetXmax(), 0.);
  lZero->SetLineStyle(2); lZero->SetLineColor(kGray+2); lZero->Draw();

  c->SaveAs("c_pileup_fit.pdf");
  cout << "Plot saved to c_pileup_fit.pdf" << endl;
}
