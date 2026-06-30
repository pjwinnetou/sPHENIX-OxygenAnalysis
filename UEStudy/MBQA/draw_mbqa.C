#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TProfile.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace
{
  constexpr int kNUELayers = 4;

  const char* layer_name(const int il)
  {
    static const char* names[kNUELayers] = {"emcal", "ihcal", "ohcal", "total"};
    return names[il];
  }

  const char* layer_label(const int il)
  {
    static const char* labels[kNUELayers] = {"EMCal", "IHCal", "OHCal", "Total"};
    return labels[il];
  }

  void set_style()
  {
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetEndErrorSize(0);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);
  }

  void style_data(TH1D* h)
  {
    h->SetMarkerStyle(kFullCircle);
    h->SetMarkerSize(0.75);
    h->SetMarkerColor(kBlack);
    h->SetLineColor(kBlack);
    h->SetLineWidth(2);
  }

  void style_mc(TH1D* h, const int color, const int marker, const int linestyle = 1)
  {
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(0.75);
    h->SetMarkerColor(color);
    h->SetLineColor(color);
    h->SetLineWidth(2);
    h->SetLineStyle(linestyle);
  }

  TH1D* normalized_clone(TH1D* hin, const char* name)
  {
    if (!hin) return nullptr;
    TH1D* h = static_cast<TH1D*>(hin->Clone(name));
    h->SetDirectory(nullptr);
    if (h->Integral("width") > 0.0) h->Scale(1.0 / h->Integral("width"));
    return h;
  }

  void draw_compare_1d(TFile* f, const char* obs, const char* xtitle, const bool logy)
  {
    TH1D* hd      = normalized_clone(static_cast<TH1D*>(f->Get(Form("h_data_%s",      obs))), Form("hd_%s_draw",      obs));
    TH1D* hm      = normalized_clone(static_cast<TH1D*>(f->Get(Form("h_mc_%s",        obs))), Form("hm_%s_draw",      obs));
    TH1D* hmscale = normalized_clone(static_cast<TH1D*>(f->Get(Form("h_mc_%s_scaled", obs))), Form("hmscale_%s_draw", obs));
    TH1D* hmraw   = normalized_clone(static_cast<TH1D*>(f->Get(Form("h_mc_%s_raw",    obs))), Form("hmraw_%s_draw",   obs));
    if (!hd || !hm) {
      std::cerr << "Missing 1D histograms for " << obs << std::endl;
      return;
    }

    style_data(hd);
    style_mc(hm,                       kRed + 1,   kOpenSquare);
    if (hmscale) style_mc(hmscale,     kGreen + 2, kOpenDiamond);
    if (hmraw)   style_mc(hmraw,       kAzure + 2, kOpenCircle);

    TCanvas* c = new TCanvas(Form("c_%s_compare", obs), "", 700, 700);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetBottomMargin(0.12);
    c->SetTopMargin(0.06);
    c->SetTicks(1, 1);
    if (logy) c->SetLogy();

    double ymax = std::max(hd->GetMaximum(), hm->GetMaximum());
    if (hmscale) ymax = std::max(ymax, hmscale->GetMaximum());
    if (hmraw)   ymax = std::max(ymax, hmraw->GetMaximum());
    hd->GetXaxis()->SetTitle(xtitle);
    hd->GetYaxis()->SetTitle("Normalized Counts");
    hd->GetXaxis()->CenterTitle();
    hd->GetYaxis()->CenterTitle();
    hd->SetMinimum(logy ? 1e-9 : 0.0);
    hd->SetMaximum(ymax * (logy ? 20.0 : 1.35));
    hd->Draw("E1");
    hd->GetXaxis()->SetTitleOffset(1.1);
    if (hmraw)   hmraw->Draw("E1 SAME");
    if (hmscale) hmscale->Draw("E1 SAME");
    hm->Draw("E1 SAME");

    TLegend* leg = new TLegend(0.53, 0.45, 0.90, 0.64);
    SetLegendStyle(leg);
    leg->SetTextSize(0.028);
    leg->AddEntry(hd,                           "Data MB",         "lep");
    leg->AddEntry(hm,                           "HIJING weighted", "lep");
    if (hmscale) leg->AddEntry(hmscale,         "HIJING scaled",   "lep");
    if (hmraw)   leg->AddEntry(hmraw,           "HIJING raw",      "lep");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.58, 0.88, kBlack, 20);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.58, 0.82, kBlack, 17);
    drawText("|v_{z}| < 60 cm", 0.58, 0.76, kBlack, 16);
    drawText("MBD N_{hit}^{N&S} #geq 1", 0.58, 0.71, kBlack, 16);

    gSystem->mkdir("plots", true);
    c->SaveAs(Form("plots/mbqa_%s_compare.pdf", obs));
    delete c;
    delete hd;
    delete hm;
    delete hmscale;
    delete hmraw;
  }

  void style_profile(TProfile* p, const int color, const int marker = kFullCircle)
  {
    p->SetMarkerStyle(marker);
    p->SetMarkerSize(0.7);
    p->SetMarkerColor(color);
    p->SetLineColor(color);
    p->SetLineWidth(2);
  }

  const char* sample_label(const char* sample)
  {
    return TString(sample).EqualTo("data") ? "Data MB" : "HIJING MB weighted";
  }

  void find_profile_y_range(const std::vector<TProfile*>& profiles, double& ymin, double& ymax)
  {
    ymin = 1e30;
    ymax = -1e30;
    for (TProfile* p : profiles) {
      if (!p) continue;
      for (int b = 1; b <= p->GetNbinsX(); ++b) {
        if (p->GetBinEntries(b) <= 0.0) continue;
        const double y = p->GetBinContent(b);
        const double ey = p->GetBinError(b);
        if (!std::isfinite(y)) continue;
        ymin = std::min(ymin, y - ey);
        ymax = std::max(ymax, y + ey);
      }
    }
    if (!(ymax > ymin) || !std::isfinite(ymin) || !std::isfinite(ymax)) {
      ymin = 0.0;
      ymax = 1.0;
      return;
    }
    const double pad = std::max(0.15 * (ymax - ymin), 0.10);
    ymin = std::max(0.0, ymin - pad);
    ymax += pad;
  }

  void set_profile_y_range(TProfile* p, const std::vector<TProfile*>& profiles)
  {
    double ymin = 0.0;
    double ymax = 1.0;
    find_profile_y_range(profiles, ymin, ymax);
    p->SetMinimum(ymin);
    p->SetMaximum(ymax*1.35);
  }

  void draw_profile_single(TFile* f, const char* sample, const int il, const bool vs_calo)
  {
    const char* xname = vs_calo ? "totalcalo_et" : "mbd_charge_sum";
    const char* xtitle = vs_calo ? "#Sigma E_{T}^{calo} [GeV]" : "MBD charge sum";
    TProfile* p = static_cast<TProfile*>(f->Get(Form("p_%s_ue_%s_vs_%s", sample, layer_name(il), xname)));
    if (!p) {
      std::cerr << "Missing " << sample << " profile for " << layer_name(il) << " vs " << xname << std::endl;
      return;
    }

    TCanvas* c = new TCanvas(Form("c_%s_ue_%s_vs_%s", sample, layer_name(il), xname), "", 700, 650);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetBottomMargin(0.12);
    c->SetTopMargin(0.06);
    c->SetTicks(1, 1);

    style_profile(p, TString(sample).EqualTo("data") ? kBlack : kRed + 1, TString(sample).EqualTo("data") ? kFullCircle : kOpenSquare);
    p->GetXaxis()->SetTitle(xtitle);
    p->GetYaxis()->SetTitle(Form("<UE_{%s}> [GeV]", layer_label(il)));
    p->GetXaxis()->CenterTitle();
    p->GetYaxis()->CenterTitle();
    set_profile_y_range(p, {p});
    p->Draw("E1");

    TLegend* leg = new TLegend(0.20, 0.75, 0.50, 0.82);
    SetLegendStyle(leg);
    leg->SetTextSize(0.033);
    leg->AddEntry(p, sample_label(sample), "lep");
    leg->Draw();

    double xpos = 0.69;
    double ypos = 0.88;

    drawText("#bf{#it{sPHENIX}} Internal", xpos, 0.88, kBlack, 20);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV",xpos, 0.82, kBlack, 17);
    drawText("|v_{z}| < 60 cm", xpos, 0.76, kBlack, 16);
    drawText("MBD N_{hit}^{N&S} #geq 1", xpos, 0.71, kBlack, 16);
    drawText("p_{T}^{calib} > 4 GeV", xpos, 0.66, kBlack, 16);
    drawText("|#eta_{subjet}| < 0.7", xpos, 0.61, kBlack, 16);


    gSystem->mkdir("plots", true);
    if (TString(sample).EqualTo("mc")) {
      c->SaveAs(Form("plots/mbqa_ue_%s_vs_%s.pdf", layer_name(il), xname));
    } else {
      c->SaveAs(Form("plots/mbqa_%s_ue_%s_vs_%s.pdf", sample, layer_name(il), xname));
    }
    delete c;
  }

  void draw_profile_overlay(TFile* f, const int il, const bool vs_calo)
  {
    const char* xname = vs_calo ? "totalcalo_et" : "mbd_charge_sum";
    const char* xtitle = vs_calo ? "#Sigma E_{T}^{calo} [GeV]" : "MBD charge sum";
    TProfile* pd = static_cast<TProfile*>(f->Get(Form("p_data_ue_%s_vs_%s", layer_name(il), xname)));
    TProfile* pm = static_cast<TProfile*>(f->Get(Form("p_mc_ue_%s_vs_%s", layer_name(il), xname)));
    if (!pd || !pm) {
      std::cerr << "Missing overlay profiles for " << layer_name(il) << " vs " << xname << std::endl;
      return;
    }

    // build ratio histogram (data/MC)
    TH1D* hratio = static_cast<TH1D*>(pd->ProjectionX(
        Form("hratio_ue_%s_%s", layer_name(il), xname)));
    hratio->SetDirectory(nullptr);
    hratio->Reset();
    for (int b = 1; b <= pd->GetNbinsX(); ++b) {
      if (pd->GetBinEntries(b) <= 0 || pm->GetBinEntries(b) <= 0) continue;
      const double dv = pd->GetBinContent(b), de = pd->GetBinError(b);
      const double mv = pm->GetBinContent(b), me = pm->GetBinError(b);
      if (mv <= 0) continue;
      hratio->SetBinContent(b, dv / mv);
      hratio->SetBinError(b, (dv / mv) * std::sqrt((de/dv)*(de/dv) + (me/mv)*(me/mv)));
    }

    TCanvas* c = new TCanvas(Form("c_overlay_ue_%s_vs_%s", layer_name(il), xname), "", 700, 800);
    TPad* pad1 = new TPad("pad1", "", 0., 0.30, 1., 1.0);
    TPad* pad2 = new TPad("pad2", "", 0., 0.00, 1., 0.30);
    pad1->SetLeftMargin(0.13); pad1->SetRightMargin(0.05);
    pad1->SetTopMargin(0.08);  pad1->SetBottomMargin(0.02);
    pad1->SetTicks(1, 1);
    pad2->SetLeftMargin(0.13); pad2->SetRightMargin(0.05);
    pad2->SetTopMargin(0.02);  pad2->SetBottomMargin(0.35);
    pad2->SetTicks(1, 1);
    pad1->Draw(); pad2->Draw();

    style_profile(pd, kBlack, kFullCircle);
    style_profile(pm, kRed + 1, kOpenSquare);

    pad1->cd();
    pd->GetXaxis()->SetLabelSize(0);
    pd->GetYaxis()->SetTitle(Form("<UE_{%s}> [GeV]", layer_label(il)));
    pd->GetYaxis()->CenterTitle();
    set_profile_y_range(pd, {pd, pm});
    pd->GetXaxis()->SetRangeUser(0,400);
    pd->Draw("E1");
    pm->Draw("E1 SAME");

    TLegend* leg = new TLegend(0.20, 0.72, 0.52, 0.85);
    SetLegendStyle(leg);
    leg->SetTextSize(0.038);
    leg->AddEntry(pd, "Data MB", "lep");
    leg->AddEntry(pm, "HIJING MB weighted", "lep");
    leg->Draw();

    const double xpos = 0.68;
    drawText("#bf{#it{sPHENIX}} Internal", xpos, 0.88, kBlack, 20);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV", xpos, 0.81, kBlack, 17);
    drawText("|v_{z}| < 60 cm",             xpos, 0.74, kBlack, 16);
    drawText("MBD N_{hit}^{N&S} #geq 1",   xpos, 0.67, kBlack, 16);
    drawText("p_{T}^{calib} > 4 GeV",       xpos, 0.60, kBlack, 16);
    drawText("|#eta_{subjet}| < 0.7",       xpos, 0.53, kBlack, 16);

    pad2->cd();
    hratio->SetMarkerStyle(kFullCircle);
    hratio->SetMarkerSize(0.75);
    hratio->SetMarkerColor(kBlack);
    hratio->SetLineColor(kBlack);
    hratio->SetLineWidth(2);
    hratio->GetXaxis()->SetRangeUser(0,400);
    hratio->GetXaxis()->SetTitle(xtitle);
    hratio->GetYaxis()->SetTitle("Data/MC");
    hratio->GetXaxis()->CenterTitle();
    hratio->GetYaxis()->CenterTitle();
    hratio->GetXaxis()->SetTitleSize(0.12); hratio->GetXaxis()->SetLabelSize(0.10);
    hratio->GetYaxis()->SetTitleSize(0.11); hratio->GetYaxis()->SetLabelSize(0.09);
    hratio->GetYaxis()->SetTitleOffset(0.50); hratio->GetYaxis()->SetNdivisions(504);
    hratio->SetMinimum(0.5); hratio->SetMaximum(1.5);
    hratio->Draw("E1");
    TLine* line = new TLine(hratio->GetXaxis()->GetXmin(), 1.,
                            hratio->GetXaxis()->GetXmax(), 1.);
    line->SetLineStyle(2); line->SetLineColor(kGray + 1); line->Draw();

    gSystem->mkdir("plots", true);
    c->SaveAs(Form("plots/mbqa_ue_overlay_%s_vs_%s.pdf", layer_name(il), xname));
    delete hratio;
    delete line;
    delete c;
  }
}

void draw_mbqa()
{
  set_style();
  TFile* f = TFile::Open("mbqa_hists.root", "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "ERROR: cannot open mbqa_hists.root" << std::endl;
    return;
  }

  draw_compare_1d(f, "totalcalo_et", "#Sigma E_{T}^{calo} [GeV]", true);
  draw_compare_1d(f, "mbd_charge_sum", "MBD charge sum", true);

  for (int il = 0; il < kNUELayers; ++il) {
    draw_profile_single(f, "data", il, true);
    draw_profile_single(f, "data", il, false);
    draw_profile_single(f, "mc", il, true);
    draw_profile_single(f, "mc", il, false);
    draw_profile_overlay(f, il, true);
    draw_profile_overlay(f, il, false);
  }

  f->Close();
}
