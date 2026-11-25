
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
  constexpr int   kNR_local           = 6;
  const     char* kJetRSuffix_local[kNR_local] = { "r03","r04","r05","r06","r07","r08" };
  const     char* kJetRLabel_local  [kNR_local] = { "0.3","0.4","0.5","0.6","0.7","0.8" };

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

  void draw_one(TH1D* const* h_rcp_data,
                TH1D* const* h_sys_up, TH1D* const* h_sys_dn,
                TFile* fjewel,
                int nC, int iref,
                const char* ref_tag,
                const double* ncoll_unc,
                const char* jewel_variant,        // "nr" (recoils off) or "wr" (recoils on)
                const char* jewel_variant_text,   // "recoils off" or "recoils on"
                const char* r_label,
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

    const double leg_x1 = (nC == 3) ? 0.25  : 0.267;
    const double leg_y1 = (nC == 3) ? 0.66  : 0.69;
    const double leg_x2 = (nC == 3) ? 0.60  : 0.535;
    const double leg_y2 = (nC == 3) ? 0.84  : 0.82;
    TLegend* leg_data = new TLegend(leg_x1, leg_y1, leg_x2, leg_y2);
    SetLegendStyle(leg_data);
    leg_data->SetHeader("Data");
    leg_data->SetTextSize(0.030);

    const double jewel_x1   = 0.36;
    const double jewel_x2   = 0.68;
    const double jewel_y1   = 0.15;
    const double jewel_y2   = 0.32;
    const double jewel_xmid = 0.475;
    const double leg_jewel_y1 = (nC == 2) ? jewel_y1 + 0.032 : jewel_y1;
    const double leg_jewel_y2 = (nC == 2) ? jewel_y2 - 0.012 : jewel_y2;
    TLegend* leg_jewel = new TLegend(jewel_xmid, leg_jewel_y1, jewel_x2, leg_jewel_y2);
    SetLegendStyle(leg_jewel);
    leg_jewel->SetTextSize(0.030);
    const double txt_x  = jewel_x1 - 0.165;
    const double txt_y0 = jewel_y2 - 0.05;
    const double dy_txt = 0.03;
    drawText(Form("JEWEL 2.4.0, %s",jewel_variant_text),                  txt_x, txt_y0 - 0 * dy_txt, 1, 18);
    drawText("CT10 NLO + no nPDF",                      txt_x, txt_y0 - 2 * dy_txt, 1, 18);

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
                                                Form("gsys_%s_%d_%s", ref_tag, ic, canvas_name));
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

    const char* jewel_labels[3] = {"0020", "2040", "4060"};
    auto divide_graphs = [](TGraphErrors* num, TGraphErrors* ref, const char* name) -> TGraphErrors* {
      if (!num || !ref) return nullptr;
      const int n = num->GetN();
      TGraphErrors* res = new TGraphErrors();
      res->SetName(name);
      int k = 0;
      for (int i = 0; i < n; ++i) {
        double xn, yn;
        num->GetPoint(i, xn, yn);
        double xr, yr;
        ref->GetPoint(i, xr, yr);
        if (yr <= 0) continue;
        const double r = yn / yr;
        const double eyn = num->GetErrorY(i);
        const double eyr = ref->GetErrorY(i);
        const double rel2 = (yn > 0 ? (eyn / yn) * (eyn / yn) : 0.0)
                          +              (eyr / yr) * (eyr / yr);
        const double er  = TMath::Abs(r) * TMath::Sqrt(rel2);
        const double exn = num->GetErrorX(i);
        res->SetPoint(k, xn, r);
        res->SetPointError(k, exn, er);
        ++k;
      }
      return res;
    };

    if (fjewel && !fjewel->IsZombie()) {
      TGraphErrors* g_ref = dynamic_cast<TGraphErrors*>(
          fjewel->Get(Form("%s/roo_%s", jewel_variant, ref_tag)));
      for (int ic = 0; ic < nC; ++ic) {
        TGraphErrors* g_num = dynamic_cast<TGraphErrors*>(
            fjewel->Get(Form("%s/roo_%s", jewel_variant, jewel_labels[ic])));
        TGraphErrors* g = divide_graphs(g_num, g_ref,
            Form("jewel_rcp_%s_%s_vs%s_%s", jewel_variant, jewel_labels[ic], ref_tag, canvas_name));
        if (g) {
          g->SetFillColorAlpha(color[ic], 0.55);
          g->SetLineColor(color[ic]);
          g->SetLineStyle(1);
          g->SetLineWidth(0);
          g->SetMarkerSize(0);
          TGraphErrors* g_line = static_cast<TGraphErrors*>(g->Clone(Form("%s_line", g->GetName())));
          g_line->SetFillStyle(0);
          g_line->SetLineColor(color[ic]);
          g_line->SetLineWidth(2);
          g     ->Draw("3 same");
          g_line->Draw("LX same");
          leg_jewel->AddEntry(g, Form("%s / %s", cent_str[ic].c_str(), cent_str[iref].c_str()), "lf");
        }
      }
    }

    leg_data ->Draw("same");
    leg_jewel->Draw("same");

    drawText("#bf{#it{sPHENIX}} Preliminary",                             sphenixposx, sphenixposy,                          1, 22);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",                 sphenixposx, sphenixposy - sphenix_ydiff,          1, 21);
    drawText(Form("#it{L}_{int} = %.1f nb^{-1}", kOOTotalLumiPbInv*1000), sphenixposx, sphenixposy - 2 * sphenix_ydiff,      1, 19);
    drawText("|#eta| < 0.7",                                              sphenixposx, sphenixposy - 3 * sphenix_ydiff,      1, 19);
    drawText(Form("anti-k_{t} #kern[-0.85]{#it{R}}=%s", r_label),         sphenixposx, sphenixposy - 4 * sphenix_ydiff + 0.005, 1, 19);

    dashedLine(xrangemin, 1.0, xrangemax, 1.0, kBlack);
    for (int ic = 0; ic < nC; ++ic) {
      TBox* b = new TBox(xrangemax - boxdiff * (ic + 1), 1.0 - ncoll_unc[ic],
                         xrangemax - boxdiff * ic,        1.0 + ncoll_unc[ic]);
      const double box_alpha = (ic == 0) ? 0.85 : 0.8;
      b->SetFillColorAlpha(colorsys[ic], box_alpha);
      b->SetLineColor(color[ic]);
      b->Draw("L same");
    }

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
}

void draw_rcp_with_jewel()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string fin_name = "../final_spectra_OO_dijet0_ptrecoweight0";
  TFile* fin = TFile::Open(Form("%s.root", fin_name.c_str()), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "draw_rcp_with_jewel: failed to open " << fin_name << ".root" << std::endl;
    return;
  }

  TFile* fsys = TFile::Open("../../Systematics/systematics_combined_dijet0_ptrecoweight0.root", "READ");
  if (!fsys || fsys->IsZombie()) {
    std::cerr << "draw_rcp_with_jewel: could not open systematics file — syst bands skipped\n";
  }

  TFile* fjewel = TFile::Open("roo_oo_rhic200_jewel.root", "READ");
  if (!fjewel || fjewel->IsZombie())
    std::cerr << "draw_rcp_with_jewel: could not open roo_oo_rhic200_jewel.root — JEWEL curves skipped\n";

  struct JewelVariant { const char* subdir; const char* text; const char* fname; };
  const JewelVariant variants[2] = {
      {"nr", "recoils off", "recoilsoff"},
      {"wr", "recoils on",  "recoilson"},
  };

  for (int ir = 0; ir < kNR_local; ++ir) {
    const char* rs = kJetRSuffix_local[ir];
    const char* rl = kJetRLabel_local[ir];

    TH1D* h_rcp[nCentBins - 1]         = {nullptr};
    TH1D* h_rcp_lowcent[nCentBins - 2] = {nullptr};
    for (int ic = 0; ic < nCentBins - 1; ++ic) h_rcp[ic]         = load_hist_owned(fin, Form("h_rcp_%d_%s", ic, rs));
    for (int ic = 0; ic < nCentBins - 2; ++ic) h_rcp_lowcent[ic] = load_hist_owned(fin, Form("h_rcp_lowcent_%d_%s", ic, rs));

    if (!h_rcp[0]) {
      std::cerr << "draw_rcp_with_jewel: missing h_rcp_0_" << rs << "; skipping R" << std::endl;
      continue;
    }

    TH1D* h_sys_rcp_up[nCentBins - 1]    = {nullptr};
    TH1D* h_sys_rcp_dn[nCentBins - 1]    = {nullptr};
    TH1D* h_sys_rcp_lc_up[nCentBins - 2] = {nullptr};
    TH1D* h_sys_rcp_lc_dn[nCentBins - 2] = {nullptr};
    if (fsys && !fsys->IsZombie()) {
      const char* rcp_labels[nCentBins - 1] = {"020", "2040", "4060"};
      for (int ic = 0; ic < nCentBins - 1; ++ic) {
        h_sys_rcp_up[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_up_rcp_%s_%s",   rcp_labels[ic], rs)));
        h_sys_rcp_dn[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_down_rcp_%s_%s", rcp_labels[ic], rs)));
        if (h_sys_rcp_up[ic]) h_sys_rcp_up[ic]->SetDirectory(nullptr);
        if (h_sys_rcp_dn[ic]) h_sys_rcp_dn[ic]->SetDirectory(nullptr);
      }
      const char* rcp_lc_labels[nCentBins - 2] = {"020", "2040"};
      for (int ic = 0; ic < nCentBins - 2; ++ic) {
        h_sys_rcp_lc_up[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_up_rcp_lowcent_%s_%s",   rcp_lc_labels[ic], rs)));
        h_sys_rcp_lc_dn[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_down_rcp_lowcent_%s_%s", rcp_lc_labels[ic], rs)));
        if (h_sys_rcp_lc_up[ic]) h_sys_rcp_lc_up[ic]->SetDirectory(nullptr);
        if (h_sys_rcp_lc_dn[ic]) h_sys_rcp_lc_dn[ic]->SetDirectory(nullptr);
      }
    }

    for (const auto& v : variants) {
      draw_one(h_rcp, h_sys_rcp_up, h_sys_rcp_dn, fjewel,
               /*nC*/3, /*iref*/3, /*ref_tag*/"6080",
               rcp_ncoll_unc_6080,
               v.subdir, v.text, rl,
               Form("c_rcp_sub_jewel_%s_6080_%s", v.subdir, rs),
               Form("c_rcp_sub_dijet0_ptrecoweight0_with_jewel_%s_vs6080_%s.pdf", v.fname, rs));

      if (h_rcp_lowcent[0]) {
        draw_one(h_rcp_lowcent, h_sys_rcp_lc_up, h_sys_rcp_lc_dn, fjewel,
                 /*nC*/2, /*iref*/2, /*ref_tag*/"4060",
                 rcp_ncoll_unc_4060,
                 v.subdir, v.text, rl,
                 Form("c_rcp_lowcent_jewel_%s_4060_%s", v.subdir, rs),
                 Form("c_rcp_lowcent_dijet0_ptrecoweight0_with_jewel_%s_vs4060_%s.pdf", v.fname, rs));
      }
    }
  }

  if (fjewel) fjewel->Close();
  if (fsys) fsys->Close();
  fin->Close();
}
