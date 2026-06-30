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
  // Local copy of pp total luminosity; ppAnalysis/Headers/basicplotutils.h cannot
  // be included alongside ../../Headers/basicplotutils.h (file-scope symbol collisions).
  constexpr double kPpTotalLumiPbInv = 21.27728;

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

  // Per-centrality R_AA + 3 JEWEL variant curves on one canvas. Loads the
  // matching JEWEL roo_<cent> graph from each of nr/, wr/, 4m/.
  void draw_one_cent(int ic,
                     TGraphAsymmErrors* graa_cent,
                     TH1D* h_sys_up, TH1D* h_sys_dn,
                     TFile* fjewel,
                     const char* cent_tag_jewel)
  {
    if (!graa_cent) return;
    constexpr double xrangemin    = 19.0;
    constexpr double xrangemax    = 60.0;
    constexpr double xrangemaxraa = 67.0;   // extended for right-edge boxes (nominal c_raa_cent style)
    constexpr double maxy_raa     = 2.0;

    const char* jewel_subdirs[2] = {"nr", "wr"};
    const char* jewel_labels [2] = {"recoils off",
                                    "recoils on"};
    const int   jewel_colors [2] = {kBlue+1, kRed+1};
    TGraphErrors* gjewel     [2] = {nullptr};
    TGraphErrors* gjewel_line[2] = {nullptr};
    if (fjewel && !fjewel->IsZombie()) {
      for (int iv = 0; iv < 2; ++iv) {
        TGraphErrors* gin = dynamic_cast<TGraphErrors*>(
            fjewel->Get(Form("%s/roo_%s", jewel_subdirs[iv], cent_tag_jewel)));
        if (!gin) continue;
        gjewel[iv] = static_cast<TGraphErrors*>(gin->Clone(
            Form("jewel_%s_%s", cent_tag_jewel, jewel_subdirs[iv])));
        gjewel[iv]->SetFillColorAlpha(jewel_colors[iv], 0.55);
        gjewel[iv]->SetLineColor(jewel_colors[iv]);
        gjewel[iv]->SetLineWidth(0);
        gjewel[iv]->SetMarkerSize(0);

        gjewel_line[iv] = static_cast<TGraphErrors*>(
            gjewel[iv]->Clone(Form("%s_line", gjewel[iv]->GetName())));
        gjewel_line[iv]->SetFillStyle(0);
        gjewel_line[iv]->SetLineColor(jewel_colors[iv]);
        gjewel_line[iv]->SetLineWidth(2);
      }
    }

    graa_cent->SetMarkerColor(color[ic]);
    graa_cent->SetTitle("");
    graa_cent->SetLineColor(color[ic]);
    graa_cent->SetLineWidth(2);
    graa_cent->SetMarkerStyle(kFullCircle);
    graa_cent->SetMarkerSize(1.25);
    for (int ip = graa_cent->GetN() - 1; ip >= 0; --ip) {
      double x, y;
      graa_cent->GetPoint(ip, x, y);
      if (x > 60.0) graa_cent->RemovePoint(ip);
    }

    TCanvas* c = new TCanvas(Form("c_raa_cent%s_jewel", cent_tag_jewel), "", 700, 600);
    c->cd();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
    c->SetTopMargin(0.07);  c->SetBottomMargin(0.11);

    TH1D* hframe = new TH1D(Form("hframe_cent%s_jewel", cent_tag_jewel),
                            ";p_{T} [GeV];R_{AA}", 100, xrangemin, xrangemaxraa);
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetYaxis()->SetRangeUser(0.0, maxy_raa);
    hframe->GetXaxis()->SetTitleSize(0.045);
    hframe->GetXaxis()->SetTitleOffset(1.1);
    hframe->GetYaxis()->SetTitleSize(0.046);
    hframe->GetYaxis()->SetLabelSize(0.043);
    hframe->GetXaxis()->SetLabelSize(0.043);
    hframe->Draw();

    TGraphAsymmErrors* graa_sys = make_syst_graph(graa_cent, h_sys_up, h_sys_dn,
        Form("graa_sys_cent%s", cent_tag_jewel));
    if (graa_sys) {
      graa_sys->SetFillColorAlpha(colorsys[ic], 0.75);
      if (ic == 1) graa_sys->SetFillColorAlpha(colorsys[ic], 0.3);
      if (ic == 2) graa_sys->SetFillColorAlpha(colorsys[ic], 0.8);
      graa_sys->SetLineColor(color[ic]);
      graa_sys->SetMarkerColor(color[ic]);
      graa_sys->SetMarkerStyle(kFullCircle);
      graa_sys->SetLineWidth(1);
      graa_sys->Draw("5 same");
    }

    for (int iv = 0; iv < 2; ++iv) {
      if (!gjewel[iv]) continue;
      gjewel[iv]     ->Draw("3 same");
      gjewel_line[iv]->Draw("LX same");
    }

    graa_cent->Draw("PE same");

    dashedLine(xrangemin, 1.0, xrangemaxraa, 1.0, kBlack, 2);

    // Right-edge unity boxes: pp lumi (rightmost, gray) + this-cent ncoll unc.
    // Widths match nominal c_raa_cent (boxdiffraacent = 1.25).
    const double boxdiff_cent = 1.25;
    TBox* glbpp = new TBox(xrangemaxraa - boxdiff_cent, 1.0 - pplumiuncup,
                           xrangemaxraa,                1.0 + pplumiuncdown);
    glbpp->SetLineColor(kBlack);
    glbpp->SetFillColorAlpha(kGray+1, 0.6);
    glbpp->Draw("L same");
    const double box_alpha = (ic == 0) ? 0.85 : 0.8;
    TBox* glbnc = new TBox(xrangemaxraa - 2 * boxdiff_cent, 1.0 - ncoll_unc[ic],
                           xrangemaxraa -     boxdiff_cent, 1.0 + ncoll_unc[ic]);
    glbnc->SetLineColor(color[ic]);
    glbnc->SetFillColorAlpha(colorsys[ic], box_alpha);
    glbnc->Draw("L same");

    // For the most central bins (0-20, 20-40) the data + JEWEL all sit well
    // below 1, so place both legends in the upper half, side by side: Data on
    // the left, JEWEL on the right at the same height (parallel). Mid-cent
    // (40-60) and peripheral (60-80) keep the original lower-JEWEL /
    // upper-data placement.
    const bool   legends_top   = true;
    const double leg_data_y1   = 0.70;
    const double leg_data_y2   = 0.78;
    const double leg_data_x1   = 0.38;
    const double leg_data_x2   = 0.60;
    const double leg_jewel_y1  = 0.14;
    const double leg_jewel_y2  = 0.33;
    const double leg_jewel_x1  = 0.25;
    const double leg_jewel_x2  = 0.55;

    TLegend* leg_raa = new TLegend(leg_data_x1, leg_data_y1, leg_data_x2, leg_data_y2);
    SetLegendStyle(leg_raa);
    leg_raa->SetTextSize(0.030);
    leg_raa->SetHeader("Data");
    if (graa_sys) leg_raa->AddEntry(graa_sys,  Form("Cent. %s", cent_str[ic].c_str()), "PFE");
    else          leg_raa->AddEntry(graa_cent, Form("Cent. %s", cent_str[ic].c_str()), "PE");
    leg_raa->Draw("same");

    TLegend* leg_jewel = new TLegend(leg_jewel_x1, leg_jewel_y1, leg_jewel_x2, leg_jewel_y2);
    SetLegendStyle(leg_jewel);
    leg_jewel->SetHeader("JEWEL 2.4.0, CT10 NLO + no nPDF");
    leg_jewel->SetTextSize(0.030);
    for (int iv = 0; iv < 2; ++iv) {
      if (!gjewel[iv]) continue;
      leg_jewel->AddEntry(gjewel[iv], jewel_labels[iv], "lf");
    }
    leg_jewel->Draw("same");

    const double sphenixposx   = 0.17;
    const double sphenixposy   = 0.87;
    const double sphenix_ydiff = 0.06;
    drawText("#bf{#it{sPHENIX}} Preliminary", sphenixposx, sphenixposy, 1, 22);
    drawText(Form("O+O %.1f nb^{-1}, #kern[-0.34]{#it{p}+#it{p}} %.1f pb^{-1} (200 GeV)", kOOTotalLumiPbInv*1000., kPpTotalLumiPbInv), sphenixposx, sphenixposy + 0.08, 1, 21);
    drawText("|#eta| < 0.7",                        sphenixposx, sphenixposy - 1 * sphenix_ydiff,         1, 19);
    drawText("anti-k_{t} #kern[-0.86]{#it{R}}=0.4", sphenixposx, sphenixposy - 2 * sphenix_ydiff + 0.007, 1, 19);

    // Boxes lowered (axis 1.686/1.774) so they sit on the same row as the
    // "|#eta| < 0.7" / TAA-unc text at sphenixposy - sphenix_ydiff.
    const double taa_y_lift_axis = -0.05;
    const double xboxdiff = 0.8;
    const double xboxtxt  = 35.6;
    TBox* boxcent_top = new TBox(xboxtxt - 2 * xboxdiff, 1.731 + taa_y_lift_axis, xboxtxt - xboxdiff,  1.819 + taa_y_lift_axis);
    boxcent_top->SetLineColor(color[ic]);
    boxcent_top->SetFillColorAlpha(colorsys[ic], 0.8);
    boxcent_top->Draw("L same");
    TBox* boxpp_top = new TBox(xboxtxt - xboxdiff,   1.731 + taa_y_lift_axis, xboxtxt,             1.819 + taa_y_lift_axis);
    boxpp_top->SetLineColor(kBlack);
    boxpp_top->SetFillColorAlpha(kGray, 0.8);
    boxpp_top->Draw("L same");
    drawText("#LTT_{AA}#GT and lumi. unc.", sphenixposx + 0.260, sphenixposy - 1 * sphenix_ydiff, 1, 19);

    c->SaveAs(Form("c_raa_cent%s_dijet0_ptrecoweight0_with_jewel.pdf", cent_tag_jewel));
  }
}

void draw_raa_with_jewel()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  constexpr double xrangemin = 19.0;
  constexpr double xrangemax = 60.0;

  const std::string fin_name = "../final_spectra_OO_dijet0_ptrecoweight0";
  TFile* fin = TFile::Open(Form("%s.root", fin_name.c_str()), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "draw_raa_with_jewel: failed to open " << fin_name << ".root" << std::endl;
    return;
  }

  // ---- inclusive data ----
  TGraphAsymmErrors* graa_in = dynamic_cast<TGraphAsymmErrors*>(fin->Get("graa"));
  if (!graa_in) {
    std::cerr << "draw_raa_with_jewel: graa not found in " << fin_name << ".root" << std::endl;
    fin->Close();
    return;
  }
  TGraphAsymmErrors* graa = static_cast<TGraphAsymmErrors*>(graa_in->Clone("graa_draw"));

  // ---- inclusive systematics ----
  TH1D* h_sys_raa_incl_up = nullptr;
  TH1D* h_sys_raa_incl_dn = nullptr;
  {
    TFile* fsys = TFile::Open("../../Systematics/systematics_combined_dijet0_ptrecoweight0.root", "READ");
    if (fsys && !fsys->IsZombie()) {
      h_sys_raa_incl_up = static_cast<TH1D*>(fsys->Get("h_sys_total_up_raa_incl"));
      h_sys_raa_incl_dn = static_cast<TH1D*>(fsys->Get("h_sys_total_down_raa_incl"));
      if (h_sys_raa_incl_up) h_sys_raa_incl_up->SetDirectory(nullptr);
      if (h_sys_raa_incl_dn) h_sys_raa_incl_dn->SetDirectory(nullptr);
      fsys->Close();
    } else {
      std::cerr << "draw_raa_with_jewel: could not open systematics file — syst band skipped\n";
    }
  }

  // ---- JEWEL min-bias curves ----
  TFile* fjewel = TFile::Open("roo_oo_rhic200_jewel.root", "READ");
  if (!fjewel || fjewel->IsZombie())
    std::cerr << "draw_raa_with_jewel: could not open roo_oo_rhic200_jewel.root — JEWEL curves skipped\n";

  const char*       jewel_subdirs[2] = {"nr", "wr"};
  const char*       jewel_labels [2] = {"recoils off",
                                        "recoils on"};
  const int         jewel_colors [2] = {kBlue+1, kRed+1};
  TGraphErrors*     gjewel       [2] = {nullptr};
  TGraphErrors*     gjewel_line  [2] = {nullptr};
  if (fjewel && !fjewel->IsZombie()) {
    for (int iv = 0; iv < 2; ++iv) {
      TGraphErrors* gin = dynamic_cast<TGraphErrors*>(
          fjewel->Get(Form("%s/roo_mb", jewel_subdirs[iv])));
      if (!gin) continue;
      gjewel[iv] = static_cast<TGraphErrors*>(gin->Clone(Form("jewel_mb_%s", jewel_subdirs[iv])));
      gjewel[iv]->SetFillColorAlpha(jewel_colors[iv], 0.55);
      gjewel[iv]->SetLineColor(jewel_colors[iv]);
      gjewel[iv]->SetLineWidth(0);
      gjewel[iv]->SetMarkerSize(0);

      gjewel_line[iv] = static_cast<TGraphErrors*>(
          gjewel[iv]->Clone(Form("jewel_mb_%s_line", jewel_subdirs[iv])));
      gjewel_line[iv]->SetFillStyle(0);
      gjewel_line[iv]->SetLineColor(jewel_colors[iv]);
      gjewel_line[iv]->SetLineWidth(2);
    }
  }

  // ---- canvas ----
  graa->SetMarkerColor(kBlack);
  graa->SetTitle("");
  graa->SetLineColor(kBlack);
  graa->SetLineWidth(2);
  graa->SetMarkerStyle(kFullCircle);
  graa->SetMarkerSize(1.25);
  for (int ip = graa->GetN() - 1; ip >= 0; --ip) {
    double x, y;
    graa->GetPoint(ip, x, y);
    if (x > 60.0) graa->RemovePoint(ip);
  }

  TCanvas* c = new TCanvas("c_raa_incl_jewel", "", 700, 600);
  c->cd();
  c->SetTicks(1, 1);
  c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
  c->SetTopMargin(0.07);  c->SetBottomMargin(0.11);

  TH1D* hframe_raa = new TH1D("hframe_raa_jewel", ";p_{T} [GeV];R_{AA}", 100, xrangemin, xrangemax);
  hframe_raa->GetXaxis()->CenterTitle();
  hframe_raa->GetYaxis()->CenterTitle();
  hframe_raa->GetYaxis()->SetRangeUser(0.0, 1.25);
  hframe_raa->GetXaxis()->SetTitleSize(0.045);
  hframe_raa->GetXaxis()->SetTitleOffset(1.1);
  hframe_raa->GetYaxis()->SetTitleSize(0.046);
  hframe_raa->GetYaxis()->SetLabelSize(0.043);
  hframe_raa->GetXaxis()->SetLabelSize(0.043);
  hframe_raa->Draw();

  TGraphAsymmErrors* graa_sys = make_syst_graph(graa, h_sys_raa_incl_up, h_sys_raa_incl_dn, "graa_sys");
  if (graa_sys) {
    graa_sys->SetFillColorAlpha(kCyan-1, 0.15);
    graa_sys->SetLineColor(kBlack);
    graa_sys->SetMarkerColor(kBlack);
    graa_sys->SetMarkerStyle(kFullCircle);
    graa_sys->SetLineWidth(1);
    graa_sys->Draw("5 same");
  }

  // JEWEL bands + centre lines (drawn under the data points).
  for (int iv = 0; iv < 2; ++iv) {
    if (!gjewel[iv]) continue;
    gjewel[iv]     ->Draw("3 same");
    gjewel_line[iv]->Draw("LX same");
  }

  graa->Draw("PE same");

  dashedLine(xrangemin, 1.0, xrangemax, 1.0, kBlack);

  const double boxdiff_raa = 1.6;
  TBox* glbraapp = new TBox(xrangemax - boxdiff_raa, 1.0 - pplumiuncup, xrangemax, 1.0 + pplumiuncdown);
  glbraapp->SetLineColor(kBlack);
  glbraapp->SetFillColorAlpha(kGray, 0.5);
  glbraapp->Draw("L same");
  TBox* glbraaoo = new TBox(xrangemax - 2*boxdiff_raa, 1.0 - oo_inclusive_cross_section_unc, xrangemax - boxdiff_raa, 1.0 + oo_inclusive_cross_section_unc);
  glbraaoo->SetLineColor(kBlack);
  glbraaoo->SetFillColorAlpha(kCyan-2, 0.5);
  glbraaoo->Draw("L same");

  TLegend* leg_raa = new TLegend(0.5353, 0.769, 0.7623, 0.821);
  SetLegendStyle(leg_raa);
  leg_raa->SetTextSize(0.0315);
  if (graa_sys) leg_raa->AddEntry(graa_sys, "#kern[-0.1]{} Data Cent. 0-100%", "PF");
  else          leg_raa->AddEntry(graa,     "#kern[-0.1]{} Data Cent. 0-100%", "PE");
  leg_raa->Draw("same");

  TLegend* leg_jewel = new TLegend(0.28, 0.23, 0.58, 0.45);
  SetLegendStyle(leg_jewel);
  leg_jewel->SetHeader("JEWEL 2.4.0, CT10 NLO + no nPDF");
  leg_jewel->SetTextSize(0.030);
  for (int iv = 0; iv < 2; ++iv) {
    if (!gjewel[iv]) continue;
    leg_jewel->AddEntry(gjewel[iv], jewel_labels[iv], "lf");
  }
  leg_jewel->Draw("same");

  const double sphenixposx   = 0.17;
  const double sphenixposy   = 0.8735;
  const double sphenix_ydiff = 0.042;
  drawText("#bf{#it{sPHENIX}} Preliminary", sphenixposx, sphenixposy, 1, 22);
  drawText(Form("O+O %.1f nb^{-1}, #kern[-0.34]{#it{p}+#it{p}} %.1f pb^{-1} (200 GeV)",
                kOOTotalLumiPbInv*1000., kPpTotalLumiPbInv),
           sphenixposx, sphenixposy + 0.07, 1, 21);
  drawText("|#eta| < 0.7",                          sphenixposx, sphenixposy - 1 * sphenix_ydiff,         1, 19);
  drawText("anti-k_{t} #kern[-0.86]{#it{R}}=0.4",   sphenixposx, sphenixposy - 2 * sphenix_ydiff - 0.005, 1, 19);

  double xboxtxt = 41.221;
  double xboxdiff = 0.8;
  TBox* glbcenttxtincl = new TBox(xboxtxt - xboxdiff, 1.104, xboxtxt, 1.152);
  glbcenttxtincl->SetLineColor(kBlack);
  glbcenttxtincl->SetFillColorAlpha(kGray, 0.8);
  TBox* glbcenttxtinclpp = new TBox(xboxtxt - 2*xboxdiff, 1.104, xboxtxt - xboxdiff, 1.152);
  glbcenttxtinclpp->SetLineColor(kBlack);
  glbcenttxtinclpp->SetFillColorAlpha(kCyan-2, 0.5);
  glbcenttxtincl->Draw("L same");
  glbcenttxtinclpp->Draw("L same");
  drawText("#LTT_{AA}#GT and lumi. unc.", 0.586, sphenixposy - 0.033, 1, 18);

  c->SaveAs("c_raa_incl_dijet0_ptrecoweight0_with_jewel.pdf");

  // ---- per-centrality R_AA + JEWEL ----
  const char* cent_tag_data [4] = {"020", "2040", "4060", "6080"};
  const char* cent_tag_jewel[4] = {"0020", "2040", "4060", "6080"};

  TH1D* h_sys_raa_cent_up[4] = {nullptr};
  TH1D* h_sys_raa_cent_dn[4] = {nullptr};
  {
    TFile* fsys = TFile::Open("../../Systematics/systematics_combined_dijet0_ptrecoweight0.root", "READ");
    if (fsys && !fsys->IsZombie()) {
      for (int ic = 0; ic < 4; ++ic) {
        h_sys_raa_cent_up[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_up_raa_%s",   cent_tag_data[ic])));
        h_sys_raa_cent_dn[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_down_raa_%s", cent_tag_data[ic])));
        if (h_sys_raa_cent_up[ic]) h_sys_raa_cent_up[ic]->SetDirectory(nullptr);
        if (h_sys_raa_cent_dn[ic]) h_sys_raa_cent_dn[ic]->SetDirectory(nullptr);
      }
      fsys->Close();
    } else {
      std::cerr << "draw_raa_with_jewel: could not reopen systematics file for per-cent — syst bands skipped\n";
    }
  }

  for (int ic = 0; ic < 4; ++ic) {
    TGraphAsymmErrors* graa_cent_in = dynamic_cast<TGraphAsymmErrors*>(
        fin->Get(Form("graa_cent%d", ic)));
    if (!graa_cent_in) {
      std::cerr << "draw_raa_with_jewel: graa_cent" << ic << " not found, skipping\n";
      continue;
    }
    TGraphAsymmErrors* graa_cent = static_cast<TGraphAsymmErrors*>(
        graa_cent_in->Clone(Form("graa_cent%d_draw", ic)));
    draw_one_cent(ic, graa_cent,
                  h_sys_raa_cent_up[ic], h_sys_raa_cent_dn[ic],
                  fjewel, cent_tag_jewel[ic]);
  }

  if (fjewel) fjewel->Close();
  fin->Close();
}
