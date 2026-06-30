// bintest: overlay RAA / RCP from the truncated-reco unfolding vs the nominal
// final-spectra output. Reads:
//   - ../../FinalSpectra/final_spectra_OO_dijet0_ptrecoweight0.root (nominal)
//   - ./final_spectra_OO_bintest_dijet0_ptrecoweight0.root (this dir)
// Writes a single PDF: bintest_vs_nominal.pdf

#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"
#include "../../Headers/analysiscuts.h"

void draw_bintest_vs_nominal()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  TFile* fnom = TFile::Open("../../FinalSpectra/final_spectra_OO_dijet0_ptrecoweight0.root", "READ");
  // bintest = MC re-fill with the bintest-derived prior (v2).
  TFile* ftrn = TFile::Open("final_spectra_OO_bintest_v2_dijet0_ptrecoweight0.root", "READ");
  if (!fnom || fnom->IsZombie() || !ftrn || ftrn->IsZombie()) {
    std::cerr << "missing input files" << std::endl;
    return;
  }

  constexpr double xrangemin = 18.0;
  constexpr double xrangemax = 72.0;

  auto style_pts = [&](TGraphAsymmErrors* g, int col, int marker) {
    if (!g) return;
    g->SetMarkerColor(col);
    g->SetMarkerStyle(marker);
    g->SetMarkerSize(1.2);
    g->SetLineColor(col);
    g->SetLineWidth(2);
  };

  auto style_h = [&](TH1D* h, int col, int marker) {
    if (!h) return;
    h->SetMarkerColor(col);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(1.2);
    h->SetLineColor(col);
    h->SetLineWidth(2);
  };

  // shift bintest x by +0.8 GeV so error bars don't overlap
  auto shift_x = [&](TGraphAsymmErrors* g, double dx) {
    if (!g) return;
    for (int i = 0; i < g->GetN(); ++i) g->SetPoint(i, g->GetPointX(i) + dx, g->GetPointY(i));
  };

  TCanvas* c = new TCanvas("c_bintest", "bintest vs nominal", 2000, 1000);
  c->Divide(4, 2);

  // ===== Pad 1: RAA cent_all =====
  c->cd(1);
  TGraphAsymmErrors* gnom_all = dynamic_cast<TGraphAsymmErrors*>(fnom->Get("graa"));
  TGraphAsymmErrors* gtrn_all = dynamic_cast<TGraphAsymmErrors*>(ftrn->Get("graa"));
  TH1D* frame_raa = new TH1D("frame_raa", ";p_{T}^{truth} [GeV];R_{AA}", 1, xrangemin, xrangemax);
  frame_raa->SetMinimum(0.0);
  frame_raa->SetMaximum(2.0);
  frame_raa->Draw();
  TLine* l1 = new TLine(xrangemin, 1.0, xrangemax, 1.0);
  l1->SetLineStyle(2);
  l1->SetLineColor(kGray + 2);
  l1->Draw();
  style_pts(gnom_all, kBlack, kFullSquare);
  style_pts(gtrn_all, kRed + 1, kFullCircle);
  shift_x(gtrn_all, 0.8);
  if (gnom_all) gnom_all->Draw("P SAME");
  if (gtrn_all) gtrn_all->Draw("P SAME");
  TLegend* leg = new TLegend(0.45, 0.72, 0.88, 0.88);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->AddEntry(gnom_all, "Nominal", "lp");
  leg->AddEntry(gtrn_all, "bintest (drop reco [60,70])", "lp");
  leg->Draw();
  TText* t1 = new TText(0.18, 0.84, "R_{AA} cent_all");
  t1->SetNDC();
  t1->SetTextSize(0.05);
  t1->Draw();

  // ===== Pads 2-5: RAA per centrality =====
  const char* cent_labels[4] = {"0-20% (cent0)", "20-40% (cent1)", "40-60% (cent2)", "60-80% (cent3)"};
  const int cent_marker[4] = {kFullCircle, kFullCircle, kFullCircle, kFullCircle};
  const int cent_color[4] = {color[0], color[1], color[2], color[3]};

  for (int ic = 0; ic < nCentBins; ++ic) {
    c->cd(2 + ic);
    TGraphAsymmErrors* gn = dynamic_cast<TGraphAsymmErrors*>(fnom->Get(Form("graa_cent%d", ic)));
    TGraphAsymmErrors* gt = dynamic_cast<TGraphAsymmErrors*>(ftrn->Get(Form("graa_cent%d", ic)));
    double ymax = (ic == 3) ? 8.0 : 2.5;
    TH1D* frame = new TH1D(Form("frame_cent%d", ic), Form(";p_{T}^{truth} [GeV];R_{AA} %s", cent_labels[ic]), 1, xrangemin, xrangemax);
    frame->SetMinimum(0.0);
    frame->SetMaximum(ymax);
    frame->Draw();
    TLine* lref = new TLine(xrangemin, 1.0, xrangemax, 1.0);
    lref->SetLineStyle(2);
    lref->SetLineColor(kGray + 2);
    lref->Draw();
    style_pts(gn, kBlack, kFullSquare);
    style_pts(gt, cent_color[ic], cent_marker[ic]);
    shift_x(gt, 0.8);
    if (gn) gn->Draw("P SAME");
    if (gt) gt->Draw("P SAME");
    TLegend* lg = new TLegend(0.4, 0.72, 0.88, 0.88);
    lg->SetBorderSize(0);
    lg->SetFillStyle(0);
    lg->AddEntry(gn, "Nominal", "lp");
    lg->AddEntry(gt, "bintest (drop reco [60,70])", "lp");
    lg->Draw();
    TText* tx = new TText(0.18, 0.84, cent_labels[ic]);
    tx->SetNDC();
    tx->SetTextSize(0.045);
    tx->Draw();
  }

  // ===== Pad 6: RCP (cent_i / cent3 — 60-80% reference) =====
  c->cd(6);
  TH1D* frame_rcp = new TH1D("frame_rcp", ";p_{T}^{truth} [GeV];R_{CP} (ref 60-80%)", 1, xrangemin, xrangemax);
  frame_rcp->SetMinimum(0.0);
  frame_rcp->SetMaximum(1.5);
  frame_rcp->Draw();
  TLine* l2 = new TLine(xrangemin, 1.0, xrangemax, 1.0);
  l2->SetLineStyle(2);
  l2->SetLineColor(kGray + 2);
  l2->Draw();
  TLegend* lg2 = new TLegend(0.4, 0.55, 0.88, 0.88);
  lg2->SetBorderSize(0);
  lg2->SetFillStyle(0);
  lg2->SetTextSize(0.030);
  TH1D* hcp_nom[3] = {nullptr};
  TH1D* hcp_trn[3] = {nullptr};
  const char* rcp_labels[3] = {"0-20%/60-80%", "20-40%/60-80%", "40-60%/60-80%"};
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    hcp_nom[ic] = dynamic_cast<TH1D*>(fnom->Get(Form("h_rcp_%d", ic)));
    hcp_trn[ic] = dynamic_cast<TH1D*>(ftrn->Get(Form("h_rcp_%d", ic)));
    style_h(hcp_nom[ic], cent_color[ic], kOpenSquare);
    style_h(hcp_trn[ic], cent_color[ic], kFullCircle);
    if (hcp_nom[ic]) hcp_nom[ic]->Draw("PE SAME");
    if (hcp_trn[ic]) hcp_trn[ic]->Draw("PE SAME");
    lg2->AddEntry(hcp_nom[ic], Form("%s nom", rcp_labels[ic]), "lp");
    lg2->AddEntry(hcp_trn[ic], Form("%s bintest", rcp_labels[ic]), "lp");
  }

  // ===== Pad 7: RCP_lowcent (cent0,1 / cent2 — 40-60% reference) =====
  c->cd(7);
  TH1D* frame_rcp_lc = new TH1D("frame_rcp_lc", ";p_{T}^{truth} [GeV];R_{CP} (ref 40-60%)", 1, xrangemin, xrangemax);
  frame_rcp_lc->SetMinimum(0.0);
  frame_rcp_lc->SetMaximum(1.5);
  frame_rcp_lc->Draw();
  TLine* l3 = new TLine(xrangemin, 1.0, xrangemax, 1.0);
  l3->SetLineStyle(2);
  l3->SetLineColor(kGray + 2);
  l3->Draw();
  TLegend* lg3 = new TLegend(0.4, 0.66, 0.88, 0.88);
  lg3->SetBorderSize(0);
  lg3->SetFillStyle(0);
  lg3->SetTextSize(0.030);
  const char* rcp_lc_labels[2] = {"0-20%/40-60%", "20-40%/40-60%"};
  for (int ic = 0; ic < nCentBins - 2; ++ic) {
    TH1D* hn = dynamic_cast<TH1D*>(fnom->Get(Form("h_rcp_lowcent_%d", ic)));
    TH1D* ht = dynamic_cast<TH1D*>(ftrn->Get(Form("h_rcp_lowcent_%d", ic)));
    style_h(hn, cent_color[ic], kOpenSquare);
    style_h(ht, cent_color[ic], kFullCircle);
    if (hn) hn->Draw("PE SAME");
    if (ht) ht->Draw("PE SAME");
    lg3->AddEntry(hn, Form("%s nom", rcp_lc_labels[ic]), "lp");
    lg3->AddEntry(ht, Form("%s bintest", rcp_lc_labels[ic]), "lp");
  }
  lg3->Draw();
  lg2->Draw();

  c->SaveAs("bintest_vs_nominal.pdf");
  std::cout << "Wrote bintest_vs_nominal.pdf" << std::endl;

  fnom->Close();
  ftrn->Close();
}
