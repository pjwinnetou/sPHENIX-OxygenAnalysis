#include <algorithm>
#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"

#include "../Headers/basicplotutils.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace
{
  // Multi-radius scope, local to this TU.
  constexpr int   kNR_local           = 6;
  const     char* kJetRSuffix_local[kNR_local] = { "r03","r04","r05","r06","r07","r08" };
  const     char* kJetRLabel_local  [kNR_local] = { "0.3","0.4","0.5","0.6","0.7","0.8" };

  TH1D* get_hist_clone(TFile* fin, const char* name, const char* clone_name)
  {
    if (!fin) return nullptr;
    TH1D* h = static_cast<TH1D*>(fin->Get(name));
    if (!h) return nullptr;
    TH1D* out = static_cast<TH1D*>(h->Clone(clone_name));
    out->SetDirectory(nullptr);
    return out;
  }

  void style_hist(TH1D* h, int color, int marker)
  {
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(0.95);
    h->SetLineWidth(2);
  }
}

void draw_dijet_raw_input_fine()
{
  gStyle->SetOptStat(0);

  TFile* f0 = TFile::Open("../HistMaker/inputdatarecohist_jet_isMB0_dijet0.root", "READ");
  TFile* f1 = TFile::Open("../HistMaker/inputdatarecohist_jet_isMB0_dijet1.root", "READ");
  if (!f0 || f0->IsZombie() || !f1 || f1->IsZombie()) {
    std::cerr << "draw_dijet_raw_input_fine: failed to open input raw histogram files" << std::endl;
    return;
  }

  TFile* fout = TFile::Open("dijet_raw_input_fine_all.root", "RECREATE");

  for (int ir = 0; ir < kNR_local; ++ir) {
    const char* rs = kJetRSuffix_local[ir];
    const char* rl = kJetRLabel_local[ir];

    TH1D* h0 = get_hist_clone(f0, Form("h_sub_jet_pt_calib_fine_cent_all_raw_%s", rs),
                              Form("h_raw_dijet0_fine_%s", rs));
    TH1D* h1 = get_hist_clone(f1, Form("h_sub_jet_pt_calib_fine_cent_all_raw_%s", rs),
                              Form("h_raw_dijet1_fine_%s", rs));

    if (!h0 || !h1) {
      std::cerr << "draw_dijet_raw_input_fine: missing fine raw histograms for " << rs << std::endl;
      continue;
    }

    style_hist(h0, kBlack, kFullCircle);
    style_hist(h1, kRed + 1, kFullSquare);

    TCanvas* c = new TCanvas(Form("c_dijet_raw_input_fine_%s", rs), "", 760, 820);
    TPad* pad1 = new TPad(Form("pad1_raw_fine_%s", rs), "", 0.0, 0.30, 1.0, 1.0);
    TPad* pad2 = new TPad(Form("pad2_raw_fine_%s", rs), "", 0.0, 0.0, 1.0, 0.30);
    pad1->SetLeftMargin(0.13);
    pad1->SetRightMargin(0.05);
    pad1->SetBottomMargin(0.02);
    pad1->SetTopMargin(0.08);
    pad1->SetTicks(1, 1);
    pad1->SetLogy();
    pad2->SetLeftMargin(0.13);
    pad2->SetRightMargin(0.05);
    pad2->SetBottomMargin(0.30);
    pad2->SetTopMargin(0.02);
    pad2->SetTicks(1, 1);
    pad2->SetGridy();
    pad1->Draw();
    pad2->Draw();

    pad1->cd();
    h0->SetTitle("");
    h0->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    h0->GetYaxis()->SetTitle("dN/dp_{T}");
    h0->GetXaxis()->CenterTitle();
    h0->GetYaxis()->CenterTitle();
    h0->GetXaxis()->SetLabelSize(0.0);
    h0->GetXaxis()->SetTitleSize(0.0);

    double ymax = std::max(h0->GetMaximum(), h1->GetMaximum());
    double ymin = 1e30;
    for (TH1D* h : {h0, h1}) {
      for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double y = h->GetBinContent(ib);
        if (y > 0.0) ymin = std::min(ymin, y);
      }
    }
    if (ymax <= 0.0) ymax = 1.0;
    if (ymin > 1e20) ymin = 1e-3;
    h0->GetYaxis()->SetRangeUser(std::max(1e-1, 0.5 * ymin), 30.0 * ymax);
    h0->GetXaxis()->SetRangeUser(19.0, 71.0);
    h0->Draw("EP");
    h1->Draw("EP SAME");

    TLegend* leg = new TLegend(0.33, 0.72, 0.69, 0.87);
    SetLegendStyle(leg);
    leg->AddEntry(h0, "No dijet cut", "EP");
    leg->AddEntry(h1, "Dijet selection", "EP");
    leg->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal", 0.62, 0.87, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.62, 0.80, 1, 21);
    drawText("0-100%", 0.62, 0.73, 1, 18);
    drawText(Form("|#eta^{jet}| < 0.7, R=%s", rl), 0.62, 0.66, 1, 18);

    pad2->cd();
    TH1D* ratio = static_cast<TH1D*>(h1->Clone(Form("h_ratio_dijet1_over_dijet0_raw_fine_%s", rs)));
    ratio->SetDirectory(nullptr);
    ratio->Divide(h0);
    style_hist(ratio, kBlack, kFullCircle);
    ratio->SetTitle("");
    ratio->GetXaxis()->SetTitle("Calib. reco p_{T}^{jet}");
    ratio->GetYaxis()->SetTitle("dijet1 / dijet0");
    ratio->GetXaxis()->CenterTitle();
    ratio->GetYaxis()->CenterTitle();
    ratio->GetXaxis()->SetTitleSize(0.11);
    ratio->GetXaxis()->SetLabelSize(0.10);
    ratio->GetYaxis()->SetTitleSize(0.09);
    ratio->GetYaxis()->SetLabelSize(0.08);
    ratio->GetYaxis()->SetTitleOffset(0.7);
    ratio->GetYaxis()->SetNdivisions(505);
    ratio->GetYaxis()->SetRangeUser(0.0, 1.2);
    ratio->GetXaxis()->SetRangeUser(19.0, 71.0);
    ratio->Draw("EP");

    TLine* line = new TLine(19.0, 1.0, 71.0, 1.0);
    line->SetLineStyle(2);
    line->Draw("same");

    c->SaveAs(Form("c_dijet_raw_input_fine_all_%s.pdf", rs));

    if (fout && !fout->IsZombie()) {
      fout->cd();
      h0->Write();
      h1->Write();
      ratio->Write();
      c->Write();
    }

    delete line;
    delete ratio;
    delete leg;
    delete pad1;
    delete pad2;
    delete c;
    delete h0;
    delete h1;
  }

  if (fout) fout->Close();
  f0->Close();
  f1->Close();
}
