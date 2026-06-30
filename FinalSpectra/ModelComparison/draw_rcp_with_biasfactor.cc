// Nominal dijet0 + ptrecoweight0 R_CP (vs 60-80% and vs 40-60%) with
// Angantyr bias-factor ratios overlaid as colored bands. Drawing is a copy
// of the c_rcp_sub_calib / c_rcp_lowcent blocks in draw_final_spectra.cc;
// bands are drawn on top of the points.

#include <iostream>
#include <string>

#include "TBox.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"
#include "../../Headers/analysiscuts.h"

namespace
{
  TH1D* load_hist_owned(TFile* fin, const std::string& name)
  {
    TH1D* hin = dynamic_cast<TH1D*>(fin->Get(name.c_str()));
    if (!hin) return nullptr;
    TH1D* hout = static_cast<TH1D*>(hin->Clone(Form("%s_draw", name.c_str())));
    hout->SetDirectory(nullptr);
    return hout;
  }

  TGraphAsymmErrors* make_syst_graph(TGraphAsymmErrors* gnom, TH1D* h_up, TH1D* h_dn,
                                     const char* name)
  {
    if (!h_up || !h_dn) return nullptr;
    int n = gnom->GetN();
    TGraphAsymmErrors* gsys = new TGraphAsymmErrors(n);
    gsys->SetName(name);
    for (int i = 0; i < n; ++i) {
      double x, y;
      gnom->GetPoint(i, x, y);
      int bin = h_up->FindBin(x);
      double half_bw = 0.5 * h_up->GetBinWidth(bin);
      double exl = (gnom->GetErrorXlow(i)  > 0) ? gnom->GetErrorXlow(i)  : half_bw;
      double exh = (gnom->GetErrorXhigh(i) > 0) ? gnom->GetErrorXhigh(i) : half_bw;
      gsys->SetPoint(i, x, y);
      gsys->SetPointError(i, exl, exh,
                          TMath::Abs(y * h_dn->GetBinContent(bin)),
                          TMath::Abs(y * h_up->GetBinContent(bin)));
    }
    return gsys;
  }

  // Draws one RCP canvas (data + syst + bias-factor overlay) and saves PDF.
  // nC      : number of centralities to draw (3 for vs-6080, 2 for vs-4060)
  // iref    : reference centrality index (3 for 60-80%, 2 for 40-60%)
  // ref_tag : "6080" or "4060" — used to fetch matching bfratio_sel histograms
  // ncoll_unc : per-cent global Ncoll uncertainty array
  void draw_one(TH1D* const* h_rcp_data,
                TH1D* const* h_sys_up, TH1D* const* h_sys_dn,
                TFile* fbf,
                int nC, int iref,
                const char* ref_tag,
                const double* ncoll_unc,
                const char* canvas_name,
                const char* out_pdf)
  {
    constexpr double xrangemin = 19.0;
    constexpr double xrangemax = 60.0;
    constexpr double maxy_rcp  = 1.6;
    const     double boxdiff   = 1.6;
    const     double sphenixposx = 0.63;
    const     double sphenixposy = 0.89;
    const     double sphenix_ydiff = 0.06;

    TCanvas* c = new TCanvas(canvas_name, "", 700, 600);
    c->cd();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);  c->SetBottomMargin(0.11);

    TH1D* hframe = new TH1D(Form("hframe_%s", canvas_name), ";p_{T} [GeV];R_{CP}", 100, xrangemin, xrangemax);
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetYaxis()->SetRangeUser(0.0, maxy_rcp + 0.14);
    hframe->GetXaxis()->SetTitleSize(0.045);
    hframe->GetXaxis()->SetTitleOffset(1.1);
    hframe->GetYaxis()->SetTitleSize(0.046);
    hframe->GetYaxis()->SetLabelSize(0.043);
    hframe->GetXaxis()->SetLabelSize(0.043);
    hframe->Draw();

    // Data legend position matches canonical c_rcp_sub_calib (nC=3) or
    // c_rcp_lowcent (nC=2) in draw_final_spectra.cc.
    const double leg_x1 = (nC == 3) ? 0.25  : 0.267;
    const double leg_y1 = (nC == 3) ? 0.66  : 0.66;
    const double leg_x2 = (nC == 3) ? 0.60  : 0.535;
    const double leg_y2 = (nC == 3) ? 0.84  : 0.83;
    TLegend* leg_data = new TLegend(leg_x1, leg_y1, leg_x2, leg_y2);
    SetLegendStyle(leg_data);
    leg_data->SetHeader("Data");
    leg_data->SetTextSize(0.030);

    // Bias-factor legend: align horizontally with the Data legend
    // (same x1/x2). vs4060 also trims ~0.06 of vertical range.
    const double bf_x1 = (nC == 3) ? 0.25 : 0.267;
    const double bf_y1 = (nC == 3) ? 0.15 : 0.17;
    const double bf_x2 = (nC == 3) ? 0.60 : 0.535;
    const double bf_y2 = (nC == 3) ? 0.36 : 0.34;
    TLegend* leg_bf = new TLegend(bf_x1, bf_y1, bf_x2, bf_y2);
    SetLegendStyle(leg_bf);
    leg_bf->SetHeader("Bias factor (Angantyr)");
    leg_bf->SetTextSize(0.030);

    // -------- data + syst --------
    TGraphAsymmErrors* g_arr[3]    = {nullptr};
    TGraphAsymmErrors* gsys_arr[3] = {nullptr};
    for (int ic = 0; ic < nC; ++ic) {
      TGraphAsymmErrors* g = new TGraphAsymmErrors(h_rcp_data[ic]);
      g->SetTitle("");
      g->SetMarkerColor(color[ic]);
      g->SetLineColor(color[ic]);
      g->SetLineWidth(2);
      g->SetMarkerStyle(kFullCircle);
      g->SetMarkerSize(1.25);
      for (int ip = g->GetN() - 1; ip >= 0; --ip) {
        double x, y;
        g->GetPoint(ip, x, y);
        if (x > 60.0) g->RemovePoint(ip);
      }
      g_arr[ic] = g;

      TGraphAsymmErrors* gsys = make_syst_graph(g, h_sys_up[ic], h_sys_dn[ic],
                                                Form("gsys_%s_%d", ref_tag, ic));
      if (gsys) {
        gsys->SetFillColorAlpha(colorsys[ic], 0.75);
        if (ic == 1) gsys->SetFillColorAlpha(colorsys[ic], 0.3);
        if (ic == 2) gsys->SetFillColorAlpha(colorsys[ic], 0.8);
        gsys->SetLineColor(color[ic]);
        gsys->SetMarkerColor(color[ic]);
        gsys->SetMarkerStyle(kFullCircle);
        gsys->SetLineWidth(1);
        leg_data->AddEntry(gsys, Form("%s / %s", cent_str[ic].c_str(), cent_str[iref].c_str()), "PFE");
      }
      gsys_arr[ic] = gsys;
    }
    // vs6080 (nC=3): custom draw order — 40-60% (bottom), 0-20% (middle),
    // 20-40% (top). vs4060 (nC=2): keep original forward order.
    if (nC == 3) {
      const int rcp_draw_order[3] = {2, 0, 1};
      for (int i = 0; i < nC; ++i) {
        const int ic = rcp_draw_order[i];
        if (gsys_arr[ic]) gsys_arr[ic]->Draw("5 same");
        if (g_arr[ic])    g_arr[ic]   ->Draw("PE same");
      }
    } else {
      for (int ic = 0; ic < nC; ++ic) {
        if (gsys_arr[ic]) gsys_arr[ic]->Draw("5 same");
        if (g_arr[ic])    g_arr[ic]   ->Draw("PE same");
      }
    }

    // -------- bias-factor (Angantyr) bands on top --------
    const char* bf_labels[3] = {"0020", "2040", "4060"};
    TH1D* hbf[3] = {nullptr};
    if (fbf && !fbf->IsZombie()) {
      for (int ic = 0; ic < nC; ++ic) {
        TH1D* hin = dynamic_cast<TH1D*>(
            fbf->Get(Form("bfratio_sel_%s_vs_%s", bf_labels[ic], ref_tag)));
        if (!hin) continue;
        hbf[ic] = static_cast<TH1D*>(hin->Clone(Form("bf_overlay_%s_%d", ref_tag, ic)));
        hbf[ic]->SetDirectory(nullptr);
        hbf[ic]->SetFillColorAlpha(color[ic], 0.6);
        hbf[ic]->SetLineColor(color[ic]);
        hbf[ic]->SetLineWidth(3);
        hbf[ic]->SetMarkerSize(0);
        hbf[ic]->Draw("E3 same");
        // Center line through bin centers, same object drawn without fill.
        TH1D* hbf_line = static_cast<TH1D*>(hbf[ic]->Clone(Form("bf_line_%s_%d", ref_tag, ic)));
        hbf_line->SetDirectory(nullptr);
        hbf_line->SetFillStyle(0);
        hbf_line->SetLineColor(color[ic]);
        hbf_line->SetLineWidth(3);
        hbf_line->Draw("HIST L same");
        leg_bf->AddEntry(hbf[ic],
                         Form("%s / %s", cent_str[ic].c_str(), cent_str[iref].c_str()),
                         "lf");
      }
    }

    leg_data->Draw("same");
    leg_bf  ->Draw("same");

    drawText("#bf{#it{sPHENIX}} Preliminary",                             sphenixposx, sphenixposy,                          1, 22);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",                 sphenixposx, sphenixposy - sphenix_ydiff,          1, 21);
    drawText(Form("#it{L}_{int} = %.1f nb^{-1}", kOOTotalLumiPbInv*1000), sphenixposx, sphenixposy - 2 * sphenix_ydiff,      1, 19);
    drawText("|#eta| < 0.7",                                              sphenixposx, sphenixposy - 3 * sphenix_ydiff,      1, 19);
    drawText("anti-k_{t} #kern[-0.85]{#it{R}}=0.4",                       sphenixposx, sphenixposy - 4 * sphenix_ydiff + 0.005, 1, 19);

    dashedLine(xrangemin, 1.0, xrangemax, 1.0, kBlack);
    for (int ic = 0; ic < nC; ++ic) {
      TBox* b = new TBox(xrangemax - boxdiff * (ic + 1), 1.0 - ncoll_unc[ic],
                         xrangemax - boxdiff * ic,        1.0 + ncoll_unc[ic]);
      const double box_alpha = (ic == 0) ? 0.85 : 0.8;
      b->SetFillColorAlpha(colorsys[ic], box_alpha);
      b->SetLineColor(color[ic]);
      b->Draw("L same");
    }

    // "<T_AA> unc." inline mini-legend boxes (one per drawn cent) along the top.
    const double xboxtxt = 27.95;
    const double xboxdiff_lbl = 0.803;
    const double txtboxposy1 = 1.56;
    const double txtboxposy2 = 1.63;
    for (int ic = 0; ic < nC; ++ic) {
      TBox* bt = new TBox(xboxtxt - xboxdiff_lbl * (ic + 1), txtboxposy1,
                          xboxtxt - xboxdiff_lbl *  ic,       txtboxposy2);
      bt->SetLineColor(color[ic]);
      bt->SetFillColorAlpha(colorsys[ic], 0.6);
      bt->Draw("L same");
    }
    drawText("#LTT_{AA}#GT unc.", sphenixposx - 0.31, sphenixposy - 0.016, 1, 18);

    c->SaveAs(out_pdf);
  }

  // Draw one RCP canvas for a single numerator centrality, with its matching
  // Angantyr bias-factor band overlaid (per-centrality, not overlaid).
  void draw_one_cent(TH1D* h_rcp_data, TH1D* h_sys_up, TH1D* h_sys_dn,
                     TFile* fbf,
                     int ic, int iref,
                     const char* ref_tag, const char* num_tag,
                     double ncoll_unc,
                     const char* canvas_name,
                     const char* out_pdf)
  {
    if (!h_rcp_data) return;

    constexpr double xrangemin = 19.0;
    constexpr double xrangemax = 60.0;
    constexpr double maxy_rcp  = 1.6;
    const     double boxdiff   = 1.6;
    const     double sphenixposx = 0.63;
    const     double sphenixposy = 0.89;
    const     double sphenix_ydiff = 0.06;

    TCanvas* c = new TCanvas(canvas_name, "", 700, 600);
    c->cd();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);  c->SetBottomMargin(0.11);

    TH1D* hframe = new TH1D(Form("hframe_%s", canvas_name), ";p_{T} [GeV];R_{CP}", 100, xrangemin, xrangemax);
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetYaxis()->SetRangeUser(0.0, maxy_rcp + 0.14);
    hframe->GetXaxis()->SetTitleSize(0.045);
    hframe->GetXaxis()->SetTitleOffset(1.1);
    hframe->GetYaxis()->SetTitleSize(0.046);
    hframe->GetYaxis()->SetLabelSize(0.043);
    hframe->GetXaxis()->SetLabelSize(0.043);
    hframe->Draw();

    TLegend* leg = new TLegend(0.25, 0.66, 0.6, 0.84);
    SetLegendStyle(leg);
    leg->SetTextSize(0.030);

    TGraphAsymmErrors* g = new TGraphAsymmErrors(h_rcp_data);
    g->SetTitle("");
    g->SetMarkerColor(color[ic]);
    g->SetLineColor(color[ic]);
    g->SetLineWidth(2);
    g->SetMarkerStyle(kFullCircle);
    g->SetMarkerSize(1.25);
    for (int ip = g->GetN() - 1; ip >= 0; --ip) {
      double x, y;
      g->GetPoint(ip, x, y);
      if (x > 60.0) g->RemovePoint(ip);
    }

    TGraphAsymmErrors* gsys = make_syst_graph(g, h_sys_up, h_sys_dn,
                                              Form("gsys_%s_%s", ref_tag, num_tag));
    if (gsys) {
      gsys->SetFillColorAlpha(colorsys[ic], 0.75);
      if (ic == 1) gsys->SetFillColorAlpha(colorsys[ic], 0.3);
      if (ic == 2) gsys->SetFillColorAlpha(colorsys[ic], 0.8);
      gsys->SetLineColor(color[ic]);
      gsys->SetMarkerColor(color[ic]);
      gsys->SetMarkerStyle(kFullCircle);
      gsys->SetLineWidth(1);
      gsys->Draw("5 same");
      leg->AddEntry(gsys, Form("Data: %s / %s", cent_str[ic].c_str(), cent_str[iref].c_str()), "PFE");
    } else {
      leg->AddEntry(g, Form("Data: %s / %s", cent_str[ic].c_str(), cent_str[iref].c_str()), "PE");
    }
    g->Draw("PE same");

    TH1D* hbf = nullptr;
    if (fbf && !fbf->IsZombie()) {
      TH1D* hin = dynamic_cast<TH1D*>(
          fbf->Get(Form("bfratio_sel_%s_vs_%s", num_tag, ref_tag)));
      if (hin) {
        hbf = static_cast<TH1D*>(hin->Clone(Form("bf_overlay_%s_%s", ref_tag, num_tag)));
        hbf->SetDirectory(nullptr);
        hbf->SetFillColorAlpha(color[ic], 0.6);
        hbf->SetLineColor(color[ic]);
        hbf->SetLineWidth(3);
        hbf->SetMarkerSize(0);
        hbf->Draw("E3 same");
        TH1D* hbf_line = static_cast<TH1D*>(hbf->Clone(Form("bf_line_%s_%s", ref_tag, num_tag)));
        hbf_line->SetDirectory(nullptr);
        hbf_line->SetFillStyle(0);
        hbf_line->SetLineColor(color[ic]);
        hbf_line->SetLineWidth(3);
        hbf_line->Draw("HIST L same");
        leg->AddEntry(hbf, "Bias factor (Angantyr)", "lf");
      }
    }

    leg->Draw("same");

    drawText("#bf{#it{sPHENIX}} Preliminary",                             sphenixposx, sphenixposy,                          1, 22);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",                 sphenixposx, sphenixposy - sphenix_ydiff,          1, 21);
    drawText(Form("#it{L}_{int} = %.1f nb^{-1}", kOOTotalLumiPbInv*1000), sphenixposx, sphenixposy - 2 * sphenix_ydiff,      1, 19);
    drawText("|#eta| < 0.7",                                              sphenixposx, sphenixposy - 3 * sphenix_ydiff,      1, 19);
    drawText("anti-k_{t} #kern[-0.85]{#it{R}}=0.4",                       sphenixposx, sphenixposy - 4 * sphenix_ydiff + 0.005, 1, 19);

    dashedLine(xrangemin, 1.0, xrangemax, 1.0, kBlack);
    TBox* b = new TBox(xrangemax - boxdiff, 1.0 - ncoll_unc,
                       xrangemax,           1.0 + ncoll_unc);
    const double box_alpha = (ic == 0) ? 0.85 : 0.8;
    b->SetFillColorAlpha(colorsys[ic], box_alpha);
    b->SetLineColor(color[ic]);
    b->Draw("L same");

    // "<T_AA> unc." single inline box for this cent along the top.
    const double xboxtxt = 27.95;
    const double xboxdiff_lbl = 0.803;
    const double txtboxposy1 = 1.56;
    const double txtboxposy2 = 1.63;
    TBox* bt = new TBox(xboxtxt - xboxdiff_lbl, txtboxposy1, xboxtxt, txtboxposy2);
    bt->SetLineColor(color[ic]);
    bt->SetFillColorAlpha(colorsys[ic], 0.6);
    bt->Draw("L same");
    drawText("#LTT_{AA}#GT unc.", sphenixposx - 0.31, sphenixposy - 0.016, 1, 18);

    c->SaveAs(out_pdf);
  }
}

void draw_rcp_with_biasfactor()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string fin_name = "../final_spectra_OO_dijet0_ptrecoweight0";
  TFile* fin = TFile::Open(Form("%s.root", fin_name.c_str()), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "draw_rcp_with_biasfactor: failed to open " << fin_name << ".root" << std::endl;
    return;
  }

  // ---- nominal data hists ----
  TH1D* h_rcp[nCentBins - 1]         = {nullptr};
  TH1D* h_rcp_lowcent[nCentBins - 2] = {nullptr};
  for (int ic = 0; ic < nCentBins - 1; ++ic) h_rcp[ic]         = load_hist_owned(fin, Form("h_rcp_%d", ic));
  for (int ic = 0; ic < nCentBins - 2; ++ic) h_rcp_lowcent[ic] = load_hist_owned(fin, Form("h_rcp_lowcent_%d", ic));

  // ---- systematics ----
  TH1D* h_sys_rcp_up[nCentBins - 1]         = {nullptr};
  TH1D* h_sys_rcp_dn[nCentBins - 1]         = {nullptr};
  TH1D* h_sys_rcp_lc_up[nCentBins - 2]      = {nullptr};
  TH1D* h_sys_rcp_lc_dn[nCentBins - 2]      = {nullptr};
  {
    TFile* fsys = TFile::Open("../../Systematics/systematics_combined_dijet0_ptrecoweight0.root", "READ");
    if (fsys && !fsys->IsZombie()) {
      const char* rcp_labels[nCentBins - 1] = {"020", "2040", "4060"};
      for (int ic = 0; ic < nCentBins - 1; ++ic) {
        h_sys_rcp_up[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_up_rcp_%s",   rcp_labels[ic])));
        h_sys_rcp_dn[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_down_rcp_%s", rcp_labels[ic])));
        if (h_sys_rcp_up[ic]) h_sys_rcp_up[ic]->SetDirectory(nullptr);
        if (h_sys_rcp_dn[ic]) h_sys_rcp_dn[ic]->SetDirectory(nullptr);
      }
      const char* rcp_lc_labels[nCentBins - 2] = {"020", "2040"};
      for (int ic = 0; ic < nCentBins - 2; ++ic) {
        h_sys_rcp_lc_up[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_up_rcp_lowcent_%s",   rcp_lc_labels[ic])));
        h_sys_rcp_lc_dn[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_down_rcp_lowcent_%s", rcp_lc_labels[ic])));
        if (h_sys_rcp_lc_up[ic]) h_sys_rcp_lc_up[ic]->SetDirectory(nullptr);
        if (h_sys_rcp_lc_dn[ic]) h_sys_rcp_lc_dn[ic]->SetDirectory(nullptr);
      }
      fsys->Close();
    } else {
      std::cerr << "draw_rcp_with_biasfactor: could not open systematics file — syst bands skipped\n";
    }
  }

  TFile* fbf = TFile::Open("../../BiasEffect/FinalBias/biasfactor_all.root", "READ");
  if (!fbf || fbf->IsZombie())
    std::cerr << "draw_rcp_with_biasfactor: could not open biasfactor_all.root — bands skipped\n";

  // vs 60-80% (3 numerators: 0-20, 20-40, 40-60)
  draw_one(h_rcp, h_sys_rcp_up, h_sys_rcp_dn, fbf,
           /*nC*/3, /*iref*/3, /*ref_tag*/"6080",
           rcp_ncoll_unc_6080,
           "c_rcp_sub_bf_6080",
           "c_rcp_sub_dijet0_ptrecoweight0_with_biasfactor_vs6080.pdf");

  // vs 40-60% (2 numerators: 0-20, 20-40)
  if (h_rcp_lowcent[0]) {
    draw_one(h_rcp_lowcent, h_sys_rcp_lc_up, h_sys_rcp_lc_dn, fbf,
             /*nC*/2, /*iref*/2, /*ref_tag*/"4060",
             rcp_ncoll_unc_4060,
             "c_rcp_lowcent_bf_4060",
             "c_rcp_lowcent_dijet0_ptrecoweight0_with_biasfactor_vs4060.pdf");
  }

  // Per-centrality (not overlaid) versions
  const char* num_tags[3] = {"0020", "2040", "4060"};
  for (int ic = 0; ic < 3; ++ic) {
    draw_one_cent(h_rcp[ic], h_sys_rcp_up[ic], h_sys_rcp_dn[ic], fbf,
                  ic, /*iref*/3, "6080", num_tags[ic],
                  rcp_ncoll_unc_6080[ic],
                  Form("c_rcp_bf_%svs6080", num_tags[ic]),
                  Form("c_rcp_dijet0_ptrecoweight0_with_biasfactor_%svs6080.pdf", num_tags[ic]));
  }
  for (int ic = 0; ic < 2; ++ic) {
    if (!h_rcp_lowcent[ic]) continue;
    draw_one_cent(h_rcp_lowcent[ic], h_sys_rcp_lc_up[ic], h_sys_rcp_lc_dn[ic], fbf,
                  ic, /*iref*/2, "4060", num_tags[ic],
                  rcp_ncoll_unc_4060[ic],
                  Form("c_rcp_bf_%svs4060", num_tags[ic]),
                  Form("c_rcp_dijet0_ptrecoweight0_with_biasfactor_%svs4060.pdf", num_tags[ic]));
  }

  if (fbf) fbf->Close();
  fin->Close();
}
