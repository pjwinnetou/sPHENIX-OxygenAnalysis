#include <cmath>
#include <iostream>

#include "TFile.h"
#include "TH1D.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"

#include "../Headers/basicplotutils.h"

void compare_raw_hist_pp()
{
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetEndErrorSize(0);

  TFile *f1 = new TFile("/sphenix/user/hanpuj/CaloDataAna24_ppg09/offline/analysis_unfold_test/output_data_r04.root","read");
  TFile *fmc_ref = new TFile("/sphenix/user/hanpuj/CaloDataAna24_ppg09/offline/analysis_unfold_test/output_sim_r04.root","read");
  TFile *f2 = new TFile("outhist_pp_jetpthist_r04.root","read");
  TFile *fmc_this = new TFile("out_weights_pp_jetpt.root","read");

  if (!f1 || f1->IsZombie() || !fmc_ref || fmc_ref->IsZombie() ||
      !f2 || f2->IsZombie() || !fmc_this || fmc_this->IsZombie()) {
    std::cerr << "Failed to open one or more input ROOT files." << std::endl;
    return;
  }

  TH1D* h1        = (TH1D*) f1->Get("h_calibjet_pt_record_all_noscale");
  TH1D* h1mc      = (TH1D*) fmc_ref->Get("h_recojet_pt_record_all");
  TH1D* h2raw     = (TH1D*) f2->Get("h_jet04_pt_calib_raw");
  TH1D* h2mcraw   = (TH1D*) fmc_this->Get("h_mc_ptraw");
  //TH1D* h2badeta  = (TH1D*) f2->Get("h_jet04_pt_calib_raw_badeta");

  if (!h1 || !h1mc || !h2raw || !h2mcraw) {
    std::cerr << "Failed to load one or more input histograms." << std::endl;
    return;
  }
  

  std::cout << "width h1=" << h1->GetBinWidth(2) << "  h2raw=" << h2raw->GetBinWidth(2) << std::endl;
  std::cout << "width h1mc=" << h1mc->GetBinWidth(2) << "  h2mcraw=" << h2mcraw->GetBinWidth(2) << std::endl;

  auto MakeCompare = [&](const char* cname,
                         TH1D* href, TH1D* hmine,
                         const char* refLabel, const char* mineLabel,
                         const char* outpdf,
                         double xmin = 19,
                         double xmax = 80)
  {
    TCanvas* c = new TCanvas(cname, cname, 700, 800);

    TPad* padTop = new TPad("padTop","", 0, 0.30, 1, 1);
    padTop->SetBottomMargin(0.02);
    padTop->SetLeftMargin(0.14);
    padTop->SetTopMargin(0.07);
    padTop->SetTicks(1,1);
    padTop->Draw();

    TPad* padBot = new TPad("padBot","", 0, 0, 1, 0.30);
    padBot->SetTopMargin(0.03);
    padBot->SetBottomMargin(0.38);
    padBot->SetLeftMargin(0.14);
    padBot->SetTicks(1,1);
    padBot->Draw();

    // ── Top pad ─────────────────────────────────────────────────────────────
    padTop->cd();
    padTop->SetLogy();

    TH1D* hrefDraw  = (TH1D*)href ->Clone(Form("%s_ref",  cname));
    TH1D* hmineDraw = (TH1D*)hmine->Clone(Form("%s_mine", cname));

    hrefDraw->SetLineColor(kBlack);
    hrefDraw->SetMarkerColor(kBlack);
    hrefDraw->SetMarkerStyle(20);
    hrefDraw->SetMarkerSize(0.7);
    hmineDraw->SetLineColor(kRed);
    hmineDraw->SetMarkerColor(kRed);
    hmineDraw->SetMarkerStyle(21);
    hmineDraw->SetMarkerSize(0.7);

    hrefDraw->GetXaxis()->SetRangeUser(xmin, xmax);
    hrefDraw->GetXaxis()->SetLabelSize(0);
    hrefDraw->GetXaxis()->SetTitleSize(0);
    hrefDraw->GetYaxis()->SetTitle("Counts");
    hrefDraw->GetYaxis()->SetTitleSize(0.055);
    hrefDraw->GetYaxis()->SetLabelSize(0.050);
    hrefDraw->GetYaxis()->SetTitleOffset(1.15);

    hrefDraw->Draw("EP");
    hmineDraw->Draw("EP same");

    TLegend* leg = new TLegend(0.55, 0.70, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.040);
    leg->AddEntry(hrefDraw,  refLabel,  "lep");
    leg->AddEntry(hmineDraw, mineLabel, "lep");
    leg->Draw();

    TLatex tex;
    tex.SetNDC();
    tex.SetTextSize(0.042);
    tex.DrawLatex(0.16, 0.88, "pp #sqrt{s}=200 GeV, R=0.4 jets");

    // ── Bottom pad ───────────────────────────────────────────────────────────
    padBot->cd();

    TH1D* hratio = (TH1D*)hmine->Clone(Form("%s_ratio", cname));
    hratio->Divide(href);
    for(int ib=1; ib<=hratio->GetNbinsX(); ib++){
      hratio->SetBinError(ib,0);
    }
    hratio->GetXaxis()->SetRangeUser(xmin, xmax);
    hratio->GetXaxis()->SetTitle("p_{T}^{calib} [GeV]");
    hratio->GetXaxis()->SetTitleSize(0.14);
    hratio->GetXaxis()->SetLabelSize(0.12);
    hratio->GetXaxis()->SetTitleOffset(1.0);
    hratio->GetYaxis()->SetTitle("Ratio");
    hratio->GetYaxis()->SetTitleSize(0.11);
    hratio->GetYaxis()->SetLabelSize(0.10);
    hratio->GetYaxis()->SetTitleOffset(0.55);
    hratio->GetYaxis()->SetNdivisions(504);
    hratio->GetYaxis()->SetRangeUser(0.9, 1.1);
    hratio->SetLineColor(kRed);
    hratio->SetMarkerColor(kRed);
    hratio->SetMarkerStyle(21);
    hratio->SetMarkerSize(0.7);
    hratio->Draw("EP");

    TLine* unity = new TLine(xmin, 1, xmax, 1);
    unity->SetLineStyle(2);
    unity->SetLineColor(kBlack);
    unity->SetLineWidth(1);
    unity->Draw();

    c->SaveAs(Form("%s.pdf", outpdf));
    delete c;
  };

  MakeCompare("c_raw",h1, h2raw,"ref", "raw (this)","c_compare_pp_raw");
  MakeCompare("c_raw_mc", h1mc, h2mcraw, "ref MC", "raw MC (this)", "c_compare_pp_raw_mc", 15, 80);

  //MakeCompare("c_rawbadeta",h1, h2badeta, "hanpuj ref", "rawbadeta (this work)","c_compare_pp_rawbadeta");
}
