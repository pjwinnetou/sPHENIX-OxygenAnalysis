// draw_purity_vz_cuts.C
// Overlay 1D dphi-match purity vs reco pT for 5 MBD vz windows.
// Input: purity_vz_cuts.root (from make_purity_vz_cuts.C)

#include <iostream>
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

void draw_purity_vz_cuts()
{
  TFile* fin = TFile::Open("purity_vz_cuts.root", "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open purity_vz_cuts.root\n";
    return;
  }

  const int   kNVz   = 5;
  const float vzCuts[kNVz] = {10, 30, 60, 100, 150};
  const char* vzLabels[kNVz] = {
    "|v_{z}| < 10 cm",
    "|v_{z}| < 30 cm",
    "|v_{z}| < 60 cm",
    "|v_{z}| < 100 cm",
    "|v_{z}| < 150 cm"
  };

  // Colors cycling through a visible palette
  const int colors[kNVz] = {kBlack, kBlue+1, kGreen+2, kOrange+1, kRed+1};
  const int markers[kNVz] = {20, 21, 22, 23, 33};

  TH1D* h_pur[kNVz];
  for (int iv = 0; iv < kNVz; ++iv) {
    const int vzl = static_cast<int>(vzCuts[iv]);
    h_pur[iv] = static_cast<TH1D*>(fin->Get(Form("h_purity_vz%d", vzl)));
    if (!h_pur[iv]) {
      std::cerr << "Missing h_purity_vz" << vzl << "\n";
      fin->Close(); return;
    }
    h_pur[iv]->SetDirectory(nullptr);
  }
  fin->Close();

  gStyle->SetOptStat(0);

  TCanvas* c = new TCanvas("c_purity_vz_cuts", "", 800, 700);
  c->SetLeftMargin(0.13);
  c->SetRightMargin(0.05);
  c->SetTicks(1, 1);

  // Frame from the widest-vz histogram (most stats = smoothest)
  TH1D* hframe = static_cast<TH1D*>(h_pur[kNVz-1]->Clone("hframe"));
  hframe->SetDirectory(nullptr);
  hframe->Reset();
  hframe->SetTitle("");
  hframe->GetYaxis()->SetRangeUser(0.0, 1.2);
  hframe->GetYaxis()->SetTitle("Purity (#Delta#phi match, |#Delta#phi| < 0.3)");
  hframe->Draw("AXIS");

  for (int iv = 0; iv < kNVz; ++iv) {
    TH1D* h = static_cast<TH1D*>(h_pur[iv]->Clone(Form("hpur_draw_%d", iv)));
    h->SetDirectory(nullptr);
    h->SetLineColor(colors[iv]);
    h->SetMarkerColor(colors[iv]);
    h->SetLineWidth(2);
    h->SetMarkerStyle(markers[iv]);
    h->SetMarkerSize(1.1);
    h->Draw("E1 SAME");
  }

  TLegend* leg = new TLegend(0.18, 0.18, 0.55, 0.46);
  SetLegendStyle(leg);
  for (int iv = 0; iv < kNVz; ++iv) {
    TH1D* h = static_cast<TH1D*>(h_pur[iv]->Clone(Form("hleg_%d", iv)));
    h->SetDirectory(nullptr);
    h->SetLineColor(colors[iv]);
    h->SetMarkerColor(colors[iv]);
    h->SetLineWidth(2);
    h->SetMarkerStyle(markers[iv]);
    h->SetMarkerSize(1.1);
    leg->AddEntry(h, vzLabels[iv], "lp");
  }
  leg->Draw("same");

  double posx = 0.55, posy = 0.88, ydiff = 0.07;
  drawText("#it{#bf{sPHENIX}} Internal", posx, posy,           1, 20);
  drawText("p+p #sqrt{s} = 200 GeV",     posx, posy - ydiff,   1, 20);
  drawText("|#eta| < 0.7, dijet",         posx, posy - 2*ydiff, 1, 18);

  // Reference line at purity = 1
  TLine* line1 = new TLine(hframe->GetXaxis()->GetXmin(), 1.0,
                            hframe->GetXaxis()->GetXmax(), 1.0);
  line1->SetLineStyle(2);
  line1->SetLineColor(kGray+1);
  line1->Draw("same");

  gSystem->mkdir("plots_debug_match", true);
  c->SaveAs("plots_debug_match/purity_vz_cuts.pdf");

  std::cout << "draw_purity_vz_cuts: done -> plots_debug_match/purity_vz_cuts.pdf\n";
}
