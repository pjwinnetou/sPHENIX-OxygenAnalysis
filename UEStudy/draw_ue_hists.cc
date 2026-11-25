#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TAxis.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TProfile.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"


#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/jettreesetup.h"

namespace
{
  constexpr int kDrawNCentSel = nCentBins + 1;
  constexpr int kDrawCentAll = nCentBins;
  constexpr int kDrawNUELayers = 4;

  const char* draw_cent_name(int ic)
  {
    return (ic == kDrawCentAll) ? "all" : Form("cent%d", ic);
  }

  const char* draw_cent_label(int ic)
  {
    return (ic == kDrawCentAll) ? "0-100%" : cent_str[ic].c_str();
  }

  const char* draw_layer_name(int il)
  {
    static const char* names[kDrawNUELayers] = {"emcal", "ihcal", "ohcal", "total"};
    return names[il];
  }

  const char* draw_layer_label(int il)
  {
    static const char* labels[kDrawNUELayers] = {"EMCal", "IHCal", "OHCal", "Total"};
    return labels[il];
  }

  const char* draw_x_name(int ix)
  {
    return ix == 0 ? "caloet" : "mbdcharge";
  }

  const char* draw_x_label(int ix)
  {
    return ix == 0 ? "#Sigma E_{T}^{calo} [GeV]" : "MBD charge sum";
  }

  const char* draw_sample_label(const char* sample)
  {
    return TString(sample).BeginsWith("data") ? "Data" : "Pythia+Hijing";
  }

  const char* draw_dijet_tag(int idijet)
  {
    return idijet == 0 ? "dijet0" : "dijet1";
  }

  const char* draw_output_tag(int idijet, bool apply_emcal_frac_cut)
  {
    return apply_emcal_frac_cut ? Form("%s_emfraccut", draw_dijet_tag(idijet)) : draw_dijet_tag(idijet);
  }

  const char* draw_dijet_label(int idijet, bool apply_emcal_frac_cut = false)
  {
    const char* base = idijet == 0 ? "No dijet cut" : "Dijet cut";
    if (!apply_emcal_frac_cut) return base;
    return Form("%s + %.2f < f_{EM} < %.2f", base,
                kJetEmcalMinFractionCut, kJetEmcalMaxFractionCut);
  }

  std::string draw_timing_label()
  {
    return CorrTimingCutLabel();
  }

  TString draw_pt_bin_label(const TAxis* axis, int bin)
  {
    return Form("%.0f-%.0f", axis->GetBinLowEdge(bin), axis->GetBinUpEdge(bin));
  }

  std::vector<int> draw_selected_pt_bins(const TAxis* axis)
  {
    std::vector<int> bins;
    for (int ibin = 1; ibin <= axis->GetNbins(); ++ibin) {
      if (axis->GetBinLowEdge(ibin) >= 19.0) bins.push_back(ibin);
    }
    return bins;
  }

  double draw_ue_ymax(int il)
  {
    static const double ymax[kDrawNUELayers] = {20.0, 20.0, 20.0, 2.0};
    return ymax[il];
  }

  void draw_setup_style()
  {
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetEndErrorSize(0);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);
    gStyle->SetPalette(kBird);
  }

  TCanvas* draw_make_canvas(const char* name)
  {
    TCanvas* c = new TCanvas(name, name, 700, 600);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.15);
    c->SetBottomMargin(0.13);
    c->SetTopMargin(0.06);
    c->SetTicks(1, 1);
    c->SetLogz();
    return c;
  }

  void draw_style_profile(TProfile* p)
  {
    p->SetLineColor(kRed + 1);
    p->SetMarkerColor(kRed + 1);
    p->SetMarkerStyle(20);
    p->SetMarkerSize(0.65);
    p->SetLineWidth(2);
  }

  double sphenix_posx = 0.69;
  double sphenix_posy = 0.87;
  double sphenix_posx2d = 0.6;
  double sphenix_posy2d = 0.87;
  double sphenix_dy = 0.05;

  void draw_ue_1d_per_ptbin(TFile* fin, int idijet, const char* rSuffix, bool apply_emcal_frac_cut = false)
  {
    const TString out_tag = draw_output_tag(idijet, apply_emcal_frac_cut);
    const char* dtag = draw_dijet_tag(idijet);

    const int nsel = nCentBins + 1;
    const char* cent_keys[nsel]   = {"all", "cent0", "cent1", "cent2", "cent3"};
    const char* cent_labels[nsel] = {"0-100%", "0-20%", "20-40%", "40-60%", "60-80%"};

    for (int ic = 0; ic < nsel; ++ic) {
      TH2D* h2d = static_cast<TH2D*>(fin->Get(Form("h2_data_%s_total_vs_pt_%s_%s", dtag, cent_keys[ic], rSuffix)));
      TH2D* h2m = static_cast<TH2D*>(fin->Get(Form("h2_mc_%s_total_vs_pt_%s_%s",   dtag, cent_keys[ic], rSuffix)));
      if (!h2d || !h2m) {
        std::cerr << "Missing h2_pt histograms for " << dtag << " " << cent_keys[ic] << " " << rSuffix
                  << " -- rerun make_ue_hists to regenerate." << std::endl;
        continue;
      }

      const std::vector<int> pt_bins = draw_selected_pt_bins(h2d->GetXaxis());
      for (size_t islot = 0; islot < pt_bins.size(); ++islot) {
        const int ipt = pt_bins[islot];
        const int iptlabel = static_cast<int>(islot) + 1;
        const TString ptlabel = draw_pt_bin_label(h2d->GetXaxis(), ipt);

        TH1D* hd = h2d->ProjectionY(Form("hd_pt%d_%s_%s_%s", ipt, dtag, cent_keys[ic], rSuffix), ipt, ipt);
        TH1D* hm = h2m->ProjectionY(Form("hm_pt%d_%s_%s_%s", ipt, dtag, cent_keys[ic], rSuffix), ipt, ipt);
        hd->SetDirectory(nullptr);
        hm->SetDirectory(nullptr);

        if (hd->Integral() > 0.) hd->Scale(1. / hd->Integral());
        if (hm->Integral() > 0.) hm->Scale(1. / hm->Integral());

        hd->SetMarkerStyle(20); hd->SetMarkerSize(0.7);
        hd->SetMarkerColor(kBlack); hd->SetLineColor(kBlack); hd->SetLineWidth(2);

        hm->SetMarkerStyle(24); hm->SetMarkerSize(0.7);
        hm->SetMarkerColor(kRed + 1); hm->SetLineColor(kRed + 1); hm->SetLineWidth(2);

        TCanvas* c = new TCanvas(Form("c_ue1d_pt%d_%s_%s_%s", ipt, dtag, cent_keys[ic], rSuffix), "", 700, 600);
        c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
        c->SetTopMargin(0.09);  c->SetBottomMargin(0.13);
        c->SetTicks(1, 1);

        const double ymax_draw = std::max(hd->GetMaximum(), hm->GetMaximum()) * 1.75;
        hd->GetXaxis()->SetTitle("UE_{total} [GeV]");
        hd->GetYaxis()->SetTitle("Normalized entries");
        hd->GetXaxis()->CenterTitle(); hd->GetYaxis()->CenterTitle();
        hd->GetXaxis()->SetRangeUser(-5., 12.);
        hd->SetMinimum(0.);
        hd->SetMaximum(ymax_draw > 0. ? ymax_draw : 1.);
        hd->Draw("E1");
        hm->Draw("E1 SAME");

        drawText(Form("p_{T}^{jet} = %s GeV", ptlabel.Data()), 0.58, 0.84, kBlack, 17);
        drawText(draw_dijet_label(idijet, apply_emcal_frac_cut), 0.58, 0.79, kBlack, 16);

        TLegend* leg = new TLegend(0.55, 0.63, 0.85, 0.75);
        SetLegendStyle(leg);
        leg->SetTextSize(0.036);
        leg->AddEntry(hd, "Data", "lep");
        leg->AddEntry(hm, "Pythia+Hijing", "lep");
        leg->Draw();

        drawText("#bf{#it{sPHENIX}} Internal",       sphenix_posx - 0.37, sphenix_posy,              kBlack, 20);
        drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", sphenix_posx - 0.37, sphenix_posy-sphenix_dy,   kBlack, 17);
        drawText(cent_labels[ic],                     sphenix_posx - 0.37, sphenix_posy-sphenix_dy*2, kBlack, 16);
        drawText("|v_{z}| < 60 cm",                   sphenix_posx - 0.37, sphenix_posy-sphenix_dy*3, kBlack, 16);
        drawText("|#eta_{jet}| < 0.7",                sphenix_posx - 0.37, sphenix_posy-sphenix_dy*4, kBlack, 16);
        drawText(draw_timing_label().c_str(),          sphenix_posx - 0.37, sphenix_posy-sphenix_dy*5, kBlack, 16);

        gSystem->mkdir(Form("plots_ue/%s/%s/ue_1d_per_ptbin", out_tag.Data(), rSuffix), true);
        c->SaveAs(Form("plots_ue/%s/%s/ue_1d_per_ptbin/ue_total_1d_pt%d_%s.pdf",
                       out_tag.Data(), rSuffix, iptlabel, cent_keys[ic]));
        delete hd; delete hm; delete c;
      }
    }
  }

  void draw_ue_one(TFile* fin, const char* sample, int idijet, int il, int ix, int ic,
                   const char* rSuffix,
                   bool apply_emcal_frac_cut = false)
  {
    const TString skey = Form("%s_%s", sample, draw_dijet_tag(idijet));
    const TString out_tag = draw_output_tag(idijet, apply_emcal_frac_cut);
    const TString hname = Form("h2_%s_%s_vs_%s_%s_%s", skey.Data(), draw_layer_name(il), draw_x_name(ix), draw_cent_name(ic), rSuffix);
    const TString pname = Form("p_%s_%s_vs_%s_%s_%s", skey.Data(), draw_layer_name(il), draw_x_name(ix), draw_cent_name(ic), rSuffix);

    TH2D* h = static_cast<TH2D*>(fin->Get(hname));
    TProfile* p = static_cast<TProfile*>(fin->Get(pname));
    if (!h || !p) {
      std::cerr << "Missing " << hname << " or " << pname << std::endl;
      return;
    }

    TCanvas* c = draw_make_canvas(Form("c_%s_%s_%s_%s_%s", skey.Data(), draw_layer_name(il), draw_x_name(ix), draw_cent_name(ic), rSuffix));
    h->GetXaxis()->SetTitle(draw_x_label(ix));
    h->GetYaxis()->SetTitle(Form("UE_{%s} [GeV]", draw_layer_label(il)));
    h->GetZaxis()->SetTitle("");
    h->GetXaxis()->CenterTitle();
    h->GetYaxis()->CenterTitle();
     h->SetMinimum(1e-6);
    h->Draw("COLZ");

    draw_style_profile(p);
    p->Draw("E1 SAME");

    drawText(draw_dijet_label(idijet, apply_emcal_frac_cut), 0.20, 0.84, kBlack, 17);

    TLegend* leg = new TLegend(0.20, 0.72, 0.44, 0.80);
    SetLegendStyle(leg);
    leg->SetTextSize(0.032);
    leg->AddEntry(p, "Profile", "lep");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", sphenix_posx2d, sphenix_posy2d, kBlack, 20);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", sphenix_posx2d, sphenix_posy2d- sphenix_dy, kBlack, 17);
    drawText(draw_sample_label(sample), sphenix_posx2d, sphenix_posy2d - sphenix_dy*2, kBlack, 17);
    drawText(draw_cent_label(ic), sphenix_posx2d, sphenix_posy2d - sphenix_dy*3, kBlack, 16);
    drawText("|#eta_{jet}| < 0.7", sphenix_posx2d, sphenix_posy2d-sphenix_dy*4, kBlack, 16);
    drawText("p_{T}^{jet,calib} > 19 GeV", sphenix_posx2d, sphenix_posy2d-sphenix_dy*5, kBlack, 16);
    drawText(draw_timing_label().c_str(), sphenix_posx2d, sphenix_posy2d-sphenix_dy*6, kBlack, 16);

    gSystem->mkdir(Form("plots_ue/%s/%s", out_tag.Data(), rSuffix), true);
    c->SaveAs(Form("plots_ue/%s/%s/ue_%s_%s_vs_%s_%s.pdf",
                   out_tag.Data(), rSuffix, sample, draw_layer_name(il), draw_x_name(ix), draw_cent_name(ic)));
    delete c;
  }

  void draw_totalcalo_qa(TFile* fin, int idijet, bool apply_emcal_frac_cut = false)
  {
    const TString out_tag = draw_output_tag(idijet, apply_emcal_frac_cut);
    TH1D* hd_in = static_cast<TH1D*>(fin->Get(Form("h_data_%s_totalcaloet_qa", draw_dijet_tag(idijet))));
    TH1D* hm_in = static_cast<TH1D*>(fin->Get(Form("h_mc_%s_totalcaloet_qa", draw_dijet_tag(idijet))));
    if (!hd_in || !hm_in) {
      std::cerr << "Missing total calo ET QA histograms for " << draw_dijet_tag(idijet) << std::endl;
      return;
    }

    TH1D* hd = static_cast<TH1D*>(hd_in->Clone(Form("h_data_%s_totalcaloet_qa_draw", draw_dijet_tag(idijet))));
    TH1D* hm = static_cast<TH1D*>(hm_in->Clone(Form("h_mc_%s_totalcaloet_qa_draw", draw_dijet_tag(idijet))));
    hd->SetDirectory(nullptr);
    hm->SetDirectory(nullptr);

    if (hd->Integral() > 0.) hd->Scale(1. / hd->Integral());
    if (hm->Integral() > 0.) hm->Scale(1. / hm->Integral());

    hd->SetMarkerStyle(20);
    hd->SetMarkerSize(0.7);
    hd->SetMarkerColor(kBlack);
    hd->SetLineColor(kBlack);
    hd->SetLineWidth(2);

    hm->SetMarkerStyle(24);
    hm->SetMarkerSize(0.7);
    hm->SetMarkerColor(kRed + 1);
    hm->SetLineColor(kRed + 1);
    hm->SetLineWidth(2);

    TCanvas* c = new TCanvas(Form("c_totalcaloet_qa_%s", out_tag.Data()),
                             Form("c_totalcaloet_qa_%s", out_tag.Data()), 700, 600);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetBottomMargin(0.13);
    c->SetTopMargin(0.06);
    c->SetTicks(1, 1);

    const double ymax = std::max(hd->GetMaximum(), hm->GetMaximum()) * 1.35;
    hd->GetXaxis()->SetTitle("#Sigma E_{T}^{calo} [GeV]");
    hd->GetYaxis()->SetTitle("Normalized events");
    hd->GetXaxis()->CenterTitle();
    hd->GetYaxis()->CenterTitle();
    hd->SetMinimum(0.);
    hd->SetMaximum(ymax > 0. ? ymax : 1.);
    hd->Draw("E1");
    hm->Draw("E1 SAME");

    drawText(draw_dijet_label(idijet, apply_emcal_frac_cut), 0.25, 0.79, kBlack, 17);

    TLegend* leg = new TLegend(0.25, 0.64, 0.55, 0.74);
    SetLegendStyle(leg);
    leg->SetTextSize(0.032);
    leg->AddEntry(hd, "Data", "lep");
    leg->AddEntry(hm, "Pythia+Hijing", "lep");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal",        sphenix_posx, sphenix_posy,              kBlack, 20);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV",  sphenix_posx, sphenix_posy-sphenix_dy,   kBlack, 17);
    drawText("0-100%", sphenix_posx, sphenix_posy-sphenix_dy*2, kBlack, 16);
    drawText("|v_{z}| < 60 cm", sphenix_posx, sphenix_posy-sphenix_dy*3, kBlack, 16);
    drawText("|#eta_{jet}| < 0.7", sphenix_posx, sphenix_posy-sphenix_dy*4, kBlack, 16);
    drawText("p_{T}^{jet,calib} > 19 GeV", sphenix_posx, sphenix_posy-sphenix_dy*5, kBlack, 16);
    drawText("N_{jet}^{sel} #geq 1", sphenix_posx, sphenix_posy-sphenix_dy*6, kBlack, 16);
    drawText(draw_timing_label().c_str(), sphenix_posx, sphenix_posy-sphenix_dy*7, kBlack, 16);

    gSystem->mkdir(Form("plots_ue/%s", out_tag.Data()), true);
    c->SaveAs(Form("plots_ue/%s/qa_totalcaloet_data_mc.pdf", out_tag.Data()));
    delete hd;
    delete hm;
    delete c;
  }
}

void draw_ue_hists(const char* infile = "ue_hists.root",
                   bool applyEmcalFracCut = false,
                   int emcalFracDijetMode = 0)
{
  draw_setup_style();

  if (applyEmcalFracCut && emcalFracDijetMode != 0 && emcalFracDijetMode != 1) {
    std::cerr << "emcalFracDijetMode must be 0 or 1" << std::endl;
    return;
  }

  TFile* fin = TFile::Open(infile, "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open " << infile << std::endl;
    return;
  }

  const char* samples[2] = {"data", "mc"};
  const int first_dijet = applyEmcalFracCut ? emcalFracDijetMode : 0;
  const int last_dijet = applyEmcalFracCut ? emcalFracDijetMode : 1;

  for (int idijet = first_dijet; idijet <= last_dijet; ++idijet) {
    for (int r = 0; r < kNR; ++r) {
      const char* rs = kJetRSuffix[r];
      for (const char* sample : samples) {
        for (int il = 0; il < kDrawNUELayers; ++il) {
          for (int ix = 0; ix < 2; ++ix) {
            draw_ue_one(fin, sample, idijet, il, ix, kDrawCentAll, rs, applyEmcalFracCut);
          }
        }
      }
      draw_ue_1d_per_ptbin(fin, idijet, rs, applyEmcalFracCut);
    }
    draw_totalcalo_qa(fin, idijet, applyEmcalFracCut);
  }

  auto profile_to_graph = [](TProfile* p) -> TGraphErrors* {
    std::vector<double> vx, vy, vex, vey;
    for (int b = 1; b <= p->GetNbinsX(); ++b) {
      if (p->GetBinEntries(b) <= 0.0) continue;
      vx.push_back(p->GetBinCenter(b));
      vy.push_back(p->GetBinContent(b));
      vex.push_back(0.0);
      vey.push_back(p->GetBinError(b));
    }
    return new TGraphErrors(vx.size(), vx.data(), vy.data(), vex.data(), vey.data());
  };

  auto move_graph_points = [](TGraphErrors* g, double dx) {
    for (int i = 0; i < g->GetN(); ++i) {
      double x, y;
      g->GetPoint(i, x, y);
      g->SetPoint(i, x + dx, y);
    }
  };

  const char* xvars[2]   = {"caloet",        "mbdcharge"};
  const char* xlabels[2] = {"#Sigma E_{T}^{calo} [GeV]", "MBD charge sum"};
  double       xmax[2]   = {400.,             kAnalysisMbdChargeSumMax};

  auto profile_ratio_graph = [](TProfile* pd, TProfile* pm) -> TGraphErrors* {
    std::vector<double> vx, vy, vex, vey;
    for (int b = 1; b <= pd->GetNbinsX(); ++b) {
      if (pd->GetBinEntries(b) <= 0 || pm->GetBinEntries(b) <= 0) continue;
      const double dv = pd->GetBinContent(b), de = pd->GetBinError(b);
      const double mv = pm->GetBinContent(b), me = pm->GetBinError(b);
      if (mv <= 0) continue;
      const double ratio = dv / mv;
      vx.push_back(pd->GetBinCenter(b));
      vy.push_back(ratio);
      vex.push_back(0.);
      vey.push_back(ratio * std::sqrt((de/dv)*(de/dv) + (me/mv)*(me/mv)));
    }
    return new TGraphErrors(vx.size(), vx.data(), vy.data(), vex.data(), vey.data());
  };

  for (int idijet = first_dijet; idijet <= last_dijet; ++idijet) {
    const TString out_tag = draw_output_tag(idijet, applyEmcalFracCut);
    for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int ix = 0; ix < 2; ++ix) {
    TProfile* pd = static_cast<TProfile*>(fin->Get(Form("p_data_%s_total_vs_%s_all_%s", draw_dijet_tag(idijet), xvars[ix], rs)));
    TProfile* pm = static_cast<TProfile*>(fin->Get(Form("p_mc_%s_total_vs_%s_all_%s",  draw_dijet_tag(idijet), xvars[ix], rs)));
    if (!pd || !pm) { std::cerr << "Missing profiles for " << draw_dijet_tag(idijet) << " " << xvars[ix] << " " << rs << std::endl; continue; }

    TGraphErrors* gd    = profile_to_graph(pd);
    TGraphErrors* gm    = profile_to_graph(pm);
    TGraphErrors* gratio = profile_ratio_graph(pd, pm);

    gd->SetMarkerStyle(20); gd->SetMarkerSize(0.7);
    gd->SetMarkerColor(kBlack); gd->SetLineColor(kBlack);

    gm->SetMarkerStyle(24); gm->SetMarkerSize(0.7);
    gm->SetMarkerColor(kRed+1); gm->SetLineColor(kRed+1);

    gratio->SetMarkerStyle(20); gratio->SetMarkerSize(0.7);
    gratio->SetMarkerColor(kBlack); gratio->SetLineColor(kBlack);

    TCanvas* c = new TCanvas(Form("c_ue_total_vs_%s_%s_%s_overlay", out_tag.Data(), xvars[ix], rs),
                             Form("c_ue_total_vs_%s_%s_%s_overlay", out_tag.Data(), xvars[ix], rs), 700, 800);
    TPad* pad1 = new TPad("pad1", "", 0., 0.30, 1., 1.0);
    TPad* pad2 = new TPad("pad2", "", 0., 0.00, 1., 0.30);
    pad1->SetLeftMargin(0.13); pad1->SetRightMargin(0.05);
    pad1->SetTopMargin(0.08);  pad1->SetBottomMargin(0.02);
    pad1->SetTicks(1, 1);
    pad2->SetLeftMargin(0.13); pad2->SetRightMargin(0.05);
    pad2->SetTopMargin(0.02);  pad2->SetBottomMargin(0.35);
    pad2->SetTicks(1, 1);
    pad1->Draw(); pad2->Draw();

    pad1->cd();
    TH1D* hframe = new TH1D(Form("hframe_%s_%s_%s", xvars[ix], out_tag.Data(), rs), "", 1, 0., xmax[ix]);
    hframe->GetXaxis()->SetLabelSize(0);
    hframe->GetYaxis()->SetTitle("<UE_{total}> [GeV]");
    hframe->GetYaxis()->CenterTitle();
    hframe->SetMinimum(0.);
    hframe->SetMaximum(17.);
    hframe->SetLineColor(0); hframe->SetFillColor(0);
    hframe->Draw("AXIS");

    gm->Draw("P SAME");
    gd->Draw("P SAME");

    drawText(draw_dijet_label(idijet, applyEmcalFracCut), 0.25, 0.84, kBlack, 17);

    TLegend* leg = new TLegend(0.25, 0.68, 0.55, 0.80);
    SetLegendStyle(leg);
    leg->SetTextSize(0.038);
    leg->AddEntry(gd, "Data", "lep");
    leg->AddEntry(gm, "Pythia+Hijing", "lep");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal",        sphenix_posx, sphenix_posy,              kBlack, 20);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV",  sphenix_posx, sphenix_posy-sphenix_dy,   kBlack, 17);
    drawText("0-100%",                             sphenix_posx, sphenix_posy-sphenix_dy*2, kBlack, 16);
    drawText("|v_{z}| < 60 cm",                   sphenix_posx, sphenix_posy-sphenix_dy*3, kBlack, 16);
    drawText("|#eta_{jet}| < 0.7",                sphenix_posx, sphenix_posy-sphenix_dy*4, kBlack, 16);
    drawText("p_{T}^{jet,calib} > 19 GeV",        sphenix_posx, sphenix_posy-sphenix_dy*5, kBlack, 16);
    drawText(draw_timing_label().c_str(),        sphenix_posx, sphenix_posy-sphenix_dy*6, kBlack, 16);

    pad2->cd();
    TH1D* hframe2 = new TH1D(Form("hframe2_%s_%s_%s", xvars[ix], out_tag.Data(), rs), "", 1, 0., xmax[ix]);
    hframe2->GetXaxis()->SetTitle(xlabels[ix]);
    hframe2->GetYaxis()->SetTitle("Data/MC");
    hframe2->GetXaxis()->CenterTitle(); hframe2->GetYaxis()->CenterTitle();
    hframe2->GetXaxis()->SetTitleSize(0.12); hframe2->GetXaxis()->SetLabelSize(0.10);
    hframe2->GetYaxis()->SetTitleSize(0.11); hframe2->GetYaxis()->SetLabelSize(0.09);
    hframe2->GetYaxis()->SetTitleOffset(0.50); hframe2->GetYaxis()->SetNdivisions(504);
    hframe2->SetMinimum(0.5); hframe2->SetMaximum(1.5);
    hframe2->SetLineColor(0); hframe2->SetFillColor(0);
    hframe2->Draw("AXIS");
    gratio->Draw("P SAME");
    TLine* line = new TLine(0., 1., xmax[ix], 1.);
    line->SetLineStyle(2); line->SetLineColor(kGray + 1); line->Draw();

    gSystem->mkdir(Form("plots_ue/%s/%s", out_tag.Data(), rs), true);
    c->SaveAs(Form("plots_ue/%s/%s/ue_total_overlay_vs_%s_all.pdf", out_tag.Data(), rs, xvars[ix]));
    delete hframe; delete hframe2; delete gd; delete gm; delete gratio; delete line; delete c;
    }
    }
  }

  {
    auto profile_to_bins_graph = [](TProfile* p, const std::vector<int>& pt_bins) -> TGraphErrors* {
      std::vector<double> vx, vy, vex, vey;
      for (size_t islot = 0; islot < pt_bins.size(); ++islot) {
        const int b = pt_bins[islot];
        if (p->GetBinEntries(b) <= 0.0) continue;
        vx.push_back(static_cast<double>(islot) + 0.5);
        vy.push_back(p->GetBinContent(b));
        vex.push_back(0.0);
        vey.push_back(p->GetBinError(b));
      }
      return new TGraphErrors(vx.size(), vx.data(), vy.data(), vex.data(), vey.data());
    };

    const int nsel = nCentBins + 1;
    const char* cent_keys[nsel]   = {"all", "cent0", "cent1", "cent2", "cent3"};
    const char* cent_labels[nsel] = {"0-100%", "0-20%", "20-40%", "40-60%", "60-80%"};
    int cent_colors[nsel] = {kBlack, kRed+1, kBlue+1, kGreen+2, kMagenta+1};

  for (int idijet = first_dijet; idijet <= last_dijet; ++idijet) {
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    const TString out_tag = draw_output_tag(idijet, applyEmcalFracCut);
    TProfile* pref = static_cast<TProfile*>(fin->Get(Form("p_data_%s_total_vs_pt_all_%s", draw_dijet_tag(idijet), rs)));
    if (!pref) {
      std::cerr << "Missing reference pt profile for " << draw_dijet_tag(idijet) << " " << rs << std::endl;
      continue;
    }
    const std::vector<int> pt_bins = draw_selected_pt_bins(pref->GetXaxis());
    const int npt_slots = static_cast<int>(pt_bins.size());
    if (npt_slots == 0) {
      std::cerr << "No selected pt bins for " << draw_dijet_tag(idijet) << " " << rs << std::endl;
      continue;
    }

    TCanvas* c = new TCanvas(Form("c_ue_total_vs_pt_allcent_%s_%s", out_tag.Data(), rs),
                             Form("c_ue_total_vs_pt_allcent_%s_%s", out_tag.Data(), rs), 800, 600);
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
    c->SetBottomMargin(0.15); c->SetTopMargin(0.06);
    c->SetTicks(0, 1);

    TH1D* hframe = new TH1D(Form("hframe_pt_%s_%s", out_tag.Data(), rs), "", npt_slots, 0., npt_slots);
    for (int islot = 0; islot < npt_slots; ++islot) {
      hframe->GetXaxis()->SetBinLabel(islot + 1, draw_pt_bin_label(pref->GetXaxis(), pt_bins[islot]));
    }
    hframe->GetXaxis()->SetLabelSize(0.045);
    hframe->GetXaxis()->SetNdivisions(npt_slots, false);
    hframe->GetXaxis()->SetTitle("p_{T}^{jet,calib} [GeV]");
    hframe->GetYaxis()->SetTitle("<UE_{total}> [GeV]");
    hframe->GetXaxis()->CenterTitle(); hframe->GetYaxis()->CenterTitle();
    hframe->GetYaxis()->SetRangeUser(0., 7.7);
    hframe->SetLineColor(0); hframe->SetFillColor(0);
    hframe->GetXaxis()->SetTickSize(0.);
    hframe->GetXaxis()->SetTitleOffset(1.55);
    hframe->Draw("AXIS");

    TLegend* leg = new TLegend(0.18, 0.66, 0.53, 0.92);
    SetLegendStyle(leg);
    leg->SetTextSize(0.025);
    leg->SetNColumns(2);
    leg->AddEntry((TObject*)nullptr, "Data", "");
    leg->AddEntry((TObject*)nullptr, "Pythia+Hijing", "");

    double shift_size = 0.05;
    double shift_offset = 0.25;
    double shift_point_cent_data[nsel] = {shift_size*1-shift_offset, shift_size*2-shift_offset, -shift_offset, -shift_size*1-shift_offset, -shift_size*2-shift_offset};
    double shift_point_cent_mc[nsel]   = {shift_offset+shift_size*1, shift_offset+shift_size*2, shift_offset, shift_offset-shift_size*1, shift_offset-shift_size*2};

    for (int ic = 0; ic < nsel; ++ic) {
      TProfile* pd = static_cast<TProfile*>(fin->Get(Form("p_data_%s_total_vs_pt_%s_%s", draw_dijet_tag(idijet), cent_keys[ic], rs)));
      TProfile* pm = static_cast<TProfile*>(fin->Get(Form("p_mc_%s_total_vs_pt_%s_%s",  draw_dijet_tag(idijet), cent_keys[ic], rs)));
      if (!pd || !pm) { std::cerr << "Missing pt profiles for " << draw_dijet_tag(idijet) << " " << cent_keys[ic] << " " << rs << std::endl; continue; }

      TGraphErrors* gd = profile_to_bins_graph(pd, pt_bins);
      TGraphErrors* gm = profile_to_bins_graph(pm, pt_bins);

      move_graph_points(gd, shift_point_cent_data[ic]);
      move_graph_points(gm, shift_point_cent_mc[ic]);

      gd->SetMarkerStyle(kFullCircle); gd->SetMarkerSize(0.8);
      gd->SetMarkerColor(cent_colors[ic]); gd->SetLineColor(cent_colors[ic]);

      gm->SetMarkerStyle(kOpenSquare); gm->SetMarkerSize(0.8);
      gm->SetMarkerColor(cent_colors[ic]); gm->SetLineColor(cent_colors[ic]);

      gm->SetFillColorAlpha(cent_colors[ic], 0.7);
      gd->Draw("P SAME");
      gm->Draw("P SAME");

      leg->AddEntry(gd, cent_labels[ic], "lep");
      leg->AddEntry(gm, cent_labels[ic], "lep");
    }
    leg->Draw("same");

    for(int ipt=0; ipt<npt_slots;++ipt){
      dashedLine(ipt+0.5, 0, ipt+0.5, 3.1, kGray+1, 1);
      if(ipt<npt_slots-1)solidLine(ipt+1, 0, ipt+1, 3.1, kBlack, 2);
    }

    drawText("#bf{#it{sPHENIX}} Internal",       sphenix_posx, sphenix_posy,            kBlack, 20);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", sphenix_posx, sphenix_posy-sphenix_dy, kBlack, 17);
    drawText("|v_{z}| < 60 cm", sphenix_posx, sphenix_posy-sphenix_dy*2, kBlack, 16);
    drawText("|#eta_{jet}| < 0.7", sphenix_posx, sphenix_posy-sphenix_dy*3, kBlack, 16);
    drawText("p_{T}^{jet,calib} > 19 GeV", sphenix_posx, sphenix_posy-sphenix_dy*4, kBlack, 16);
    drawText(draw_dijet_label(idijet, applyEmcalFracCut), sphenix_posx, sphenix_posy-sphenix_dy*5, kBlack, 16);
    drawText(draw_timing_label().c_str(), sphenix_posx, sphenix_posy-sphenix_dy*6, kBlack, 16);

    gSystem->mkdir(Form("plots_ue/%s/%s", out_tag.Data(), rs), true);
    c->SaveAs(Form("plots_ue/%s/%s/ue_total_vs_pt_allcent.pdf", out_tag.Data(), rs));
    delete hframe; delete c;
  }
  }
  }

  fin->Close();

  gSystem->Exec("rm -f draw_ue_hists_cc.so draw_ue_hists_cc.d "
                "draw_ue_hists_cc_ACLiC_dict.cxx "
                "draw_ue_hists_cc_ACLiC_dict_rdict.pcm draw_ue_hists_cc_ACLiC_map "
                "draw_ue_hists_cc_ACLiC_linkdef.h");
}
