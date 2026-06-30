#include <algorithm>
#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1F.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"

namespace
{
  const char* kSelName[3]  = {"eta", "etaDijet", "etaDijetTime"};
  const char* kSelLabel[3] = {"All", "Dijet cut", "Dijet + timing cut"};
  const char* kVzName[2]   = {"vzAll", "vz60"};
  const char* kVzLabel[2]  = {"no v_{z} cut", "|v_{z}| < 60 cm"};
  const char* kVarName[2]  = {"pt", "ptcalib"};
  const char* kVarLabel[2] = {"p_{T}^{raw}", "p_{T}^{calib}"};

  const Int_t kCol[3] = {kBlack,      kRed+1,     kAzure+2};
  const Int_t kMrk[3] = {kFullCircle, kFullSquare, kOpenCircle};

  void style_hist(TH1F* h, int color, int marker)
  {
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(0.95);
    h->SetLineWidth(2);
  }

  void draw_one_panel(TH1F* h[3], int v, int k, const char* save_base)
  {
    const double xlo = 20.0, xhi = 100.0;

    TCanvas* c = new TCanvas(Form("c_%s_%s", kVzName[v], kVarName[k]), "", 760, 700);
    c->SetLeftMargin(0.14);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.07);
    c->SetBottomMargin(0.13);
    c->SetTicks(1, 1);
    c->SetLogy();

    double ymax = 0.0, ymin = 1e30;
    for (int s = 0; s < 3; ++s) {
      const int b1 = h[s]->GetXaxis()->FindBin(xlo + 1e-6);
      const int b2 = h[s]->GetXaxis()->FindBin(xhi - 1e-6);
      for (int ib = b1; ib <= b2; ++ib) {
        const double y = h[s]->GetBinContent(ib);
        if (y > 0.0) {
          ymax = std::max(ymax, y);
          ymin = std::min(ymin, y);
        }
      }
    }
    if (ymax <= 0.0) ymax = 1.0;
    if (ymin > 1e20) ymin = 1e-1;

    for (int s = 0; s < 3; ++s) {
      style_hist(h[s], kCol[s], kMrk[s]);
      h[s]->SetTitle("");
      h[s]->GetXaxis()->SetTitle(Form("%s [GeV/c]", kVarLabel[k]));
      h[s]->GetYaxis()->SetTitle("Counts");
      h[s]->GetXaxis()->CenterTitle();
      h[s]->GetYaxis()->CenterTitle();
      h[s]->GetXaxis()->SetRangeUser(xlo, xhi);
      h[s]->GetYaxis()->SetRangeUser(std::max(0.3, 0.3 * ymin), 50.0 * ymax);
      h[s]->Draw(s == 0 ? "EP" : "EP SAME");
    }

    TLegend* leg = new TLegend(0.34, 0.68, 0.60, 0.86);
    SetLegendStyle(leg);
    leg->SetTextSize(0.032);
    for (int s = 0; s < 3; ++s) leg->AddEntry(h[s], kSelLabel[s], "EP");
    leg->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal",            0.66, 0.87, 1, 20);
    drawText("p+p #kern[-0.34]{#sqrt{s}} = 200 GeV", 0.66, 0.81, 1, 18);
    drawText("|#eta^{jet}| < 0.7, R=0.4",             0.66, 0.75, 1, 18);
    drawText(kVzLabel[v],                              0.66, 0.69, 1, 18);

    c->SaveAs(Form("%s.pdf", save_base));
    delete leg;
    delete c;
  }
}

void draw_controlled_hists()
{
  gStyle->SetOptStat(0);

  TFile* fin = TFile::Open("hist_ppYieldBkg_controlled_merged.root", "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "draw_controlled_hists: missing merged hist file" << std::endl;
    return;
  }

  TH1F* h[3][2][2];
  for (int s = 0; s < 3; ++s)
    for (int v = 0; v < 2; ++v)
      for (int k = 0; k < 2; ++k) {
        h[s][v][k] = static_cast<TH1F*>(
            fin->Get(Form("h_%s_%s_%s", kSelName[s], kVzName[v], kVarName[k])));
        if (!h[s][v][k]) {
          std::cerr << "missing h_" << kSelName[s] << "_" << kVzName[v]
                    << "_" << kVarName[k] << std::endl;
          return;
        }
        h[s][v][k]->SetDirectory(nullptr);
      }
  fin->Close();

  for (int v = 0; v < 2; ++v) {
    for (int k = 0; k < 2; ++k) {
      TH1F* arr[3] = {h[0][v][k], h[1][v][k], h[2][v][k]};
      draw_one_panel(arr, v, k,
                     Form("fig_ppYieldBkg_controlled_%s_%s", kVzName[v], kVarName[k]));
    }
  }

  std::cout << "Saved 4 PDFs: fig_ppYieldBkg_controlled_{vzAll,vz60}_{pt,ptcalib}.pdf"
            << std::endl;
}
