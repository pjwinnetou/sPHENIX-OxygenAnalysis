#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
#include "../Unfolding/unfolding_workflow.h"

namespace
{
  constexpr double kPpTotalLumiPbInv = 21.27728;

  constexpr int   kNR_local           = 6;
  const     char* kJetRSuffix_local[kNR_local] = { "r03","r04","r05","r06","r07","r08" };
  const     char* kJetRLabel_local  [kNR_local] = { "0.3","0.4","0.5","0.6","0.7","0.8" };

  std::string append_suffix_to_stem(const char* stem, const std::string& tag, const char* output_suffix)
  {
    const std::string suffix = (output_suffix && output_suffix[0] != '\0') ? output_suffix : "";
    return Form("%s_%s%s", stem, tag.c_str(), suffix.c_str());
  }

  const char* final_dijet_label(const bool applyDijetCut, const bool applyEmcalFracCut,
                                const bool applyEmcalFracCutNoUpper = false)
  {
    const char* base = applyDijetCut ? "Dijet cut" : "No dijet cut";
    if (applyEmcalFracCutNoUpper) return Form("%s + f_{EM} > %.2f", base, kJetEmcalMinFractionCut);
    if (!applyEmcalFracCut) return base;
    return Form("%s + %.2f < f_{EM} < %.2f", base,
                kJetEmcalMinFractionCut, kJetEmcalMaxFractionCut);
  }

  TH1D* load_hist_owned(TFile* fin, const std::string& name)
  {
    TH1D* hin = dynamic_cast<TH1D*>(fin->Get(name.c_str()));
    if (!hin) return nullptr;
    TH1D* hout = static_cast<TH1D*>(hin->Clone(Form("%s_draw", name.c_str())));
    hout->SetDirectory(nullptr);
    return hout;
  }
}

void draw_final_spectra(bool apply_reco_pt_reweight = false, bool applyDijetCut = false,
                        bool applyEmcalFracCut = false, bool applyEmcalFracCutNoUpper = false,
                        bool applyTimeShiftCorrection = true,
                        int force_iter = -1,
                        const char* output_suffix = "")
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string tag = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, applyDijetCut,
                                                        applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                                        applyTimeShiftCorrection);
  const std::string fin_name = append_suffix_to_stem("final_spectra_OO", tag, output_suffix);
  TFile* fin = TFile::Open(Form("%s.root", fin_name.c_str()), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "draw_final_spectra: failed to open " << fin_name << ".root" << std::endl;
    return;
  }

  constexpr double xrangemin = 19.0;
  constexpr double xrangemax = 60.0;
  constexpr double maxy_rcp = 1.6;
  double boxdiff=1.6;

  const int nSelections = nCentBins + 1;
  const int spectra_colors[nSelections] = {kBlack, color[0], color[1], color[2], color[3]};
  const int spectra_markers[nSelections] = {kFullSquare, kFullCircle, kFullCircle, kFullCircle, kFullCircle};

  const int dijet_num = applyDijetCut ? 1 : 0;
  const std::string sys_fname = Form("../Systematics/systematics_combined_dijet%d_ptrecoweight0.root",
                                     dijet_num);
  TFile* fsys = TFile::Open(sys_fname.c_str(), "READ");
  if (!fsys || fsys->IsZombie()) {
    std::cerr << "draw_final_spectra: could not open " << sys_fname << " — syst bands skipped\n";
  }

  for (int ir = 0; ir < kNR_local; ++ir) {
    const char* rs = kJetRSuffix_local[ir];
    const char* rl = kJetRLabel_local[ir];

    TH1D* hfinal_spectra[nSelections] = {nullptr};
    TH1D* h_rcp[nCentBins - 1] = {nullptr};
    TH1D* h_rcp_lowcent[nCentBins - 2] = {nullptr};
    TGraphAsymmErrors* graa = dynamic_cast<TGraphAsymmErrors*>(fin->Get(Form("graa_%s", rs)));
    TGraphAsymmErrors* graa_cent[nCentBins] = {nullptr};

    for (int isel = 0; isel < nSelections; ++isel) {
      const std::string suffix = (isel == 0) ? "" : Form("_cent%d", isel - 1);
      hfinal_spectra[isel] = load_hist_owned(fin, Form("h_taa_normalized_spectrum%s_%s", suffix.c_str(), rs));
      if (!hfinal_spectra[isel]) {
        hfinal_spectra[isel] = load_hist_owned(fin, Form("h_final_unfolded_normalized%s_%s", suffix.c_str(), rs));
      }
    }
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      h_rcp[ic] = load_hist_owned(fin, Form("h_rcp_%d_%s", ic, rs));
    }
    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      h_rcp_lowcent[ic] = load_hist_owned(fin, Form("h_rcp_lowcent_%d_%s", ic, rs));
    }
    if (graa) graa = static_cast<TGraphAsymmErrors*>(graa->Clone(Form("graa_%s_draw", rs)));
    for (int ic = 0; ic < nCentBins; ++ic) {
      TGraphAsymmErrors* gin = dynamic_cast<TGraphAsymmErrors*>(fin->Get(Form("graa_cent%d_%s", ic, rs)));
      if (gin) graa_cent[ic] = static_cast<TGraphAsymmErrors*>(gin->Clone(Form("graa_cent%d_%s_draw", ic, rs)));
    }

    if (!hfinal_spectra[1] || !h_rcp[0] || !graa || !graa_cent[0]) {
      std::cerr << "draw_final_spectra: missing required objects in " << fin_name
                << ".root for " << rs << std::endl;
      continue;
    }

    // Per-R syst objects
    TH1D* h_sys_rcp_up[nCentBins - 1] = {nullptr};
    TH1D* h_sys_rcp_dn[nCentBins - 1] = {nullptr};
    TH1D* h_sys_rcp_lowcent_up[nCentBins - 2] = {nullptr};
    TH1D* h_sys_rcp_lowcent_dn[nCentBins - 2] = {nullptr};
    TH1D* h_sys_raa_incl_up = nullptr;
    TH1D* h_sys_raa_incl_dn = nullptr;
    TH1D* h_sys_raa_cent_up[nCentBins] = {nullptr};
    TH1D* h_sys_raa_cent_dn[nCentBins] = {nullptr};
    if (fsys && !fsys->IsZombie()) {
      const char* rcp_labels[nCentBins - 1] = {"020", "2040", "4060"};
      for (int ic = 0; ic < nCentBins - 1; ++ic) {
        h_sys_rcp_up[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_up_rcp_%s_%s", rcp_labels[ic], rs)));
        h_sys_rcp_dn[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_down_rcp_%s_%s", rcp_labels[ic], rs)));
        if (h_sys_rcp_up[ic]) h_sys_rcp_up[ic]->SetDirectory(nullptr);
        if (h_sys_rcp_dn[ic]) h_sys_rcp_dn[ic]->SetDirectory(nullptr);
      }
      const char* rcp_lc_labels[nCentBins - 2] = {"020", "2040"};
      for (int ic = 0; ic < nCentBins - 2; ++ic) {
        h_sys_rcp_lowcent_up[ic] = static_cast<TH1D*>(
            fsys->Get(Form("h_sys_total_up_rcp_lowcent_%s_%s", rcp_lc_labels[ic], rs)));
        h_sys_rcp_lowcent_dn[ic] = static_cast<TH1D*>(
            fsys->Get(Form("h_sys_total_down_rcp_lowcent_%s_%s", rcp_lc_labels[ic], rs)));
        if (h_sys_rcp_lowcent_up[ic]) h_sys_rcp_lowcent_up[ic]->SetDirectory(nullptr);
        if (h_sys_rcp_lowcent_dn[ic]) h_sys_rcp_lowcent_dn[ic]->SetDirectory(nullptr);
      }
      h_sys_raa_incl_up = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_up_raa_incl_%s", rs)));
      h_sys_raa_incl_dn = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_down_raa_incl_%s", rs)));
      if (h_sys_raa_incl_up) h_sys_raa_incl_up->SetDirectory(nullptr);
      if (h_sys_raa_incl_dn) h_sys_raa_incl_dn->SetDirectory(nullptr);
      const char* raa_labels[nCentBins] = {"020", "2040", "4060", "6080"};
      for (int ic = 0; ic < nCentBins; ++ic) {
        h_sys_raa_cent_up[ic] = static_cast<TH1D*>(
            fsys->Get(Form("h_sys_total_up_raa_%s_%s", raa_labels[ic], rs)));
        h_sys_raa_cent_dn[ic] = static_cast<TH1D*>(
            fsys->Get(Form("h_sys_total_down_raa_%s_%s", raa_labels[ic], rs)));
        if (h_sys_raa_cent_up[ic]) h_sys_raa_cent_up[ic]->SetDirectory(nullptr);
        if (h_sys_raa_cent_dn[ic]) h_sys_raa_cent_dn[ic]->SetDirectory(nullptr);
      }
    }

    // Build a syst-band TGraphAsymmErrors from a nominal graph.
    auto make_syst_graph = [](TGraphAsymmErrors* gnom, TH1D* h_up, TH1D* h_dn,
                              const char* name) -> TGraphAsymmErrors* {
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
        double frac_up = h_up->GetBinContent(bin);
        double frac_dn = h_dn->GetBinContent(bin);

        gsys->SetPoint(i, x, y);
        gsys->SetPointError(i, exl, exh, TMath::Abs(y * frac_dn), TMath::Abs(y * frac_up));
      }
      return gsys;
    };

    double sphenixposx = 0.63;
    double sphenixposy = 0.89;
    double sphenix_ydiff = 0.07;
    double xpos2d = 0.63;
    double ypos2d = 0.85;
    double ydiff2d = 0.06;

    TCanvas* c_rcp_sub_calib = new TCanvas(Form("c_rcp_sub_calib_%s", rs), "", 700, 600);
    c_rcp_sub_calib->cd();
    c_rcp_sub_calib->SetTicks(1, 1);
    c_rcp_sub_calib->SetLeftMargin(0.13);
    c_rcp_sub_calib->SetRightMargin(0.05);
    c_rcp_sub_calib->SetTopMargin(0.05);
    c_rcp_sub_calib->SetBottomMargin(0.11);

    TH1D* hframe_rcp = new TH1D(Form("hframe_rcp_%s", rs), ";p_{T} [GeV];R_{CP}", 100, xrangemin, xrangemax);
    hframe_rcp->GetXaxis()->CenterTitle();
    hframe_rcp->GetYaxis()->CenterTitle();
    hframe_rcp->GetYaxis()->SetRangeUser(0.0, maxy_rcp+0.14);
    hframe_rcp->GetXaxis()->SetTitleSize(0.045);
    hframe_rcp->GetXaxis()->SetTitleOffset(1.1);
    hframe_rcp->GetYaxis()->SetTitleSize(0.046);
    hframe_rcp->GetYaxis()->SetLabelSize(0.043);
    hframe_rcp->GetXaxis()->SetLabelSize(0.043);
    hframe_rcp->Draw();

    TLegend* leg_rcp = new TLegend(0.25, 0.66, 0.6, 0.84);
    SetLegendStyle(leg_rcp);
    leg_rcp->SetTextSize(0.030);

    TGraphAsymmErrors* g_rcp_arr[nCentBins - 1] = {nullptr};
    TGraphAsymmErrors* g_rcp_sys_arr[nCentBins - 1] = {nullptr};
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      TGraphAsymmErrors* g_rcp = new TGraphAsymmErrors(h_rcp[ic]);
      g_rcp->SetTitle("");
      g_rcp->SetMarkerColor(color[ic]);
      g_rcp->SetLineColor(color[ic]);
      g_rcp->SetLineWidth(2);
      g_rcp->SetMarkerStyle(kFullCircle);
      g_rcp->SetMarkerSize(1.25);
      for (int ip = g_rcp->GetN() - 1; ip >= 0; --ip) {
        double x, y;
        g_rcp->GetPoint(ip, x, y);
        if (x > 60.0) g_rcp->RemovePoint(ip);
      }
      g_rcp_arr[ic] = g_rcp;

      TGraphAsymmErrors* g_rcp_sys = make_syst_graph(g_rcp, h_sys_rcp_up[ic], h_sys_rcp_dn[ic],
                                                     Form("g_rcp_sys_%d_%s", ic, rs));
      if (g_rcp_sys) {
        g_rcp_sys->SetFillColorAlpha(colorsys[ic], 0.75);
        if (ic == 1) g_rcp_sys->SetFillColorAlpha(colorsys[ic], 0.3);
        if (ic == 2) g_rcp_sys->SetFillColorAlpha(colorsys[ic], 0.8);
        g_rcp_sys->SetLineColor(color[ic]);
        g_rcp_sys->SetMarkerColor(color[ic]);
        g_rcp_sys->SetMarkerStyle(kFullCircle);
        g_rcp_sys->SetLineWidth(1);
        leg_rcp->AddEntry(g_rcp_sys, Form("%s / %s", cent_str[ic].c_str(), cent_str[nCentBins - 1].c_str()), "PFE");
      }
      g_rcp_sys_arr[ic] = g_rcp_sys;
    }
    const int rcp_draw_order[3] = {2, 0, 1};
    for (int i = 0; i < nCentBins - 1; ++i) {
      const int ic = rcp_draw_order[i];
      if (g_rcp_sys_arr[ic]) g_rcp_sys_arr[ic]->Draw("5 same");
      if (g_rcp_arr[ic])     g_rcp_arr[ic]    ->Draw("PE same");
    }
    leg_rcp->Draw("same");

    sphenix_ydiff=0.06;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 22);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText(Form("#it{L}_{int} = %.1f nb^{-1}",kOOTotalLumiPbInv*1000), sphenixposx, sphenixposy - 2*sphenix_ydiff, 1, 19);
    drawText(Form("|#eta| < %.1f", jet_eta_cut_r[ir]), sphenixposx, sphenixposy - 3* sphenix_ydiff - 0.0, 1, 19);
    drawText(Form("anti-k_{t} #kern[-0.85]{#it{R}}=%s", rl), sphenixposx, sphenixposy - 4* sphenix_ydiff + 0.005, 1, 19);

    dashedLine(xrangemin, 1.0, xrangemax, 1.0, kBlack);
    TBox *glbrcp1 = new TBox(xrangemax-boxdiff, 1.0 - rcp_ncoll_unc_6080[0], xrangemax, 1.0 + rcp_ncoll_unc_6080[0]);
    glbrcp1->SetFillColorAlpha(colorsys[0], 0.85);
    glbrcp1->SetLineColor(color[0]);
    glbrcp1->Draw("L same");
    TBox *glbrcp2 = new TBox(xrangemax-boxdiff*2, 1.0 - rcp_ncoll_unc_6080[1], xrangemax-boxdiff, 1.0 + rcp_ncoll_unc_6080[1]);
    glbrcp2->SetFillColorAlpha(colorsys[1], 0.8);
    glbrcp2->SetLineColor(color[1]);
    glbrcp2->Draw("L same");
    TBox *glbrcp3 = new TBox(xrangemax-boxdiff*3, 1.0 - rcp_ncoll_unc_6080[2], xrangemax-boxdiff*2, 1.0 + rcp_ncoll_unc_6080[2]);
    glbrcp3->SetFillColorAlpha(colorsys[2], 0.8);
    glbrcp3->SetLineColor(color[2]);
    glbrcp3->Draw("L same");



    double xboxtxt=27.95;
    double xboxdiff=0.803;
    double txtboxposy1=1.56, txtboxposy2=1.63;
    TBox *glbrcptxt1 = new TBox(xboxtxt-xboxdiff, txtboxposy1, xboxtxt-xboxdiff*0, txtboxposy2);
    glbrcptxt1->SetLineColor(color[0]);
    glbrcptxt1->SetFillColorAlpha(colorsys[0],0.6);
    TBox *glbrcptxt2 = new TBox(xboxtxt-xboxdiff*2, txtboxposy1, xboxtxt - xboxdiff, txtboxposy2);
    glbrcptxt2->SetLineColor(color[1]);
    glbrcptxt2->SetFillColorAlpha(colorsys[1],0.6);
    TBox *glbrcptxt3 = new TBox(xboxtxt-xboxdiff*3, txtboxposy1, xboxtxt - xboxdiff*2,txtboxposy2);
    glbrcptxt3->SetLineColor(color[2]);
    glbrcptxt3->SetFillColorAlpha(colorsys[2],0.6);
    glbrcptxt1->Draw("L same");
    glbrcptxt2->Draw("L same");
    glbrcptxt3->Draw("L same");
    drawText("#LTT_{AA}#GT unc.", sphenixposx-0.31, sphenixposy -0.016, 1, 18);

    c_rcp_sub_calib->SaveAs(Form("%s_%s.pdf", append_suffix_to_stem("c_rcp_sub", tag, output_suffix).c_str(), rs));

    TCanvas* c_unfold_spectra = new TCanvas(Form("c_unfold_spectra_%s", rs), "", 700, 600);
    c_unfold_spectra->cd();
    c_unfold_spectra->SetTicks(1, 1);
    c_unfold_spectra->SetLeftMargin(0.13);
    c_unfold_spectra->SetRightMargin(0.05);
    c_unfold_spectra->SetTopMargin(0.05);
    c_unfold_spectra->SetBottomMargin(0.10);
    c_unfold_spectra->SetLogy();

    TLegend* leg_spectra = new TLegend(0.40, 0.60, 0.72, 0.90);
    SetLegendStyle(leg_spectra);
    leg_spectra->SetTextSize(0.028);
    const char* scale_label[5] = {"", "", "(#times 10)", "(#times 10^{2})", "(#times 10^{3})"};
    TH1D* hfinal_spectra_scaled[nSelections] = {nullptr};
    for (int isel = 1; isel < nSelections; ++isel) {
      const double scale = TMath::Power(10.0, isel - 1);
      hfinal_spectra_scaled[isel] =
          static_cast<TH1D*>(hfinal_spectra[isel]->Clone(Form("h_unfolded_scaled_%d_%s", isel, rs)));
      hfinal_spectra_scaled[isel]->SetDirectory(nullptr);
      hfinal_spectra_scaled[isel]->Scale(scale);
      TH1D* hh = hfinal_spectra_scaled[isel];
      hh->SetTitle("");
      hh->SetMarkerColor(spectra_colors[isel]);
      hh->SetLineColor(spectra_colors[isel]);
      hh->SetLineWidth(2);
      hh->SetMarkerStyle(spectra_markers[isel]);
      hh->SetMarkerSize(0.5);
      hh->GetXaxis()->CenterTitle();
      hh->GetYaxis()->CenterTitle();
      hh->GetXaxis()->SetTitle("p_{T} [GeV]");
      hh->GetYaxis()->SetTitle("#frac{1}{T_{AA}} #frac{dN}{dp_{T}d#eta} [pb/GeV]");
      hh->SetMinimum(1e-2);
      hh->SetMaximum(1e+10);
      hh->GetXaxis()->SetRangeUser(xrangemin, xrangemax);
      if (isel == 1) hh->Draw("hist");
      else hh->Draw("hist same");
      hh->Draw("pe same");
      leg_spectra->AddEntry(hh,
          Form("%s %s", cent_str[isel - 1].c_str(), scale_label[isel]), "pel");
    }
    leg_spectra->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[ir]), xpos2d, ypos2d - ydiff2d * 2, 1, 18);
    drawText(Form("anti-k_{t} #it{R}=%s", rl), xpos2d, ypos2d - ydiff2d * 3, 1, 18);
    c_unfold_spectra->SaveAs(Form("%s_%s.pdf", append_suffix_to_stem("c_unfold_spectra", tag, output_suffix).c_str(), rs));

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

    TCanvas* c_raa = new TCanvas(Form("c_raa_%s", rs), "", 700, 600);
    c_raa->cd();
    c_raa->SetTicks(1, 1);
    c_raa->SetLeftMargin(0.13);
    c_raa->SetRightMargin(0.05);
    c_raa->SetTopMargin(0.07);
    c_raa->SetBottomMargin(0.11);

    TH1D* hframe_raa = new TH1D(Form("hframe_raa_%s", rs), ";p_{T} [GeV];R_{AA}", 100, xrangemin, xrangemax);
    hframe_raa->GetXaxis()->CenterTitle();
    hframe_raa->GetYaxis()->CenterTitle();
    hframe_raa->GetYaxis()->SetRangeUser(0.0, 1.25);
    hframe_raa->GetXaxis()->SetTitleSize(0.045);
    hframe_raa->GetXaxis()->SetTitleOffset(1.1);
    hframe_raa->GetYaxis()->SetTitleSize(0.046);
    hframe_raa->GetYaxis()->SetLabelSize(0.043);
    hframe_raa->GetXaxis()->SetLabelSize(0.043);
    hframe_raa->Draw();

    TGraphAsymmErrors* graa_sys = make_syst_graph(graa, h_sys_raa_incl_up, h_sys_raa_incl_dn, Form("graa_sys_%s", rs));
    if (graa_sys) {
      graa_sys->SetFillColorAlpha(kCyan-1, 0.15);
      graa_sys->SetLineColor(kBlack);
      graa_sys->SetMarkerColor(kBlack);
      graa_sys->SetMarkerStyle(kFullCircle);
      graa_sys->SetLineWidth(1);
      graa_sys->Draw("5 same");
    }
    graa->Draw("PE same");

    dashedLine(xrangemin, 1.0, xrangemax, 1.0, kBlack);

    TBox* glbraapp = new TBox(xrangemax - boxdiff, 1.0 - pplumiuncup, xrangemax, 1.0 + pplumiuncdown);
    glbraapp->SetLineColor(kBlack);
    glbraapp->SetFillColorAlpha(kGray, 0.5);
    glbraapp->Draw("L same");
    TBox* glbraaoo = new TBox(xrangemax - 2*boxdiff, 1.0 - oo_inclusive_cross_section_unc, xrangemax - boxdiff, 1.0 + oo_inclusive_cross_section_unc);
    glbraaoo->SetLineColor(kBlack);
    glbraaoo->SetFillColorAlpha(kCyan-2, 0.5);
    glbraaoo->Draw("L same");

    TLegend* leg_raa = new TLegend(0.5353, 0.769, 0.7623, 0.821);
    SetLegendStyle(leg_raa);
    leg_raa->SetTextSize(0.0315);
    leg_raa->AddEntry(graa_sys ? (TGraphAsymmErrors*) graa_sys : graa,
                      "#kern[-0.1]{} Data Cent. 0-100%", graa_sys ? "PF" : "PE");
    leg_raa->Draw("same");

    sphenixposx= 0.17;
    sphenixposy=0.8735;
    sphenix_ydiff = 0.042;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 22);
    drawText(Form("O+O %.1f nb^{-1}, #kern[-0.34]{#it{p}+#it{p}} %.1f pb^{-1} (200 GeV)",kOOTotalLumiPbInv*1000.,kPpTotalLumiPbInv), sphenixposx, sphenixposy + 0.07, 1, 21);
    drawText(Form("|#eta| < %.1f", jet_eta_cut_r[ir]), sphenixposx, sphenixposy - 1 * sphenix_ydiff, 1, 19);
    drawText(Form("anti-k_{t} #kern[-0.86]{#it{R}}=%s", rl), sphenixposx, sphenixposy - 2 * sphenix_ydiff + -0.005, 1, 19);

    xboxtxt=41.221;
    xboxdiff=0.8;
    TBox *glbcenttxtincl = new TBox(xboxtxt-xboxdiff, 1.104, xboxtxt-xboxdiff*0, 1.152);
    glbcenttxtincl->SetLineColor(kBlack);
    glbcenttxtincl->SetFillColorAlpha(kGray,0.8);
    TBox *glbcenttxtinclpp = new TBox(xboxtxt-xboxdiff*2, 1.104, xboxtxt - xboxdiff, 1.152);
    glbcenttxtinclpp->SetLineColor(kBlack);
    glbcenttxtinclpp->SetFillColorAlpha(kCyan-2,0.5);
    glbcenttxtincl->Draw("L same");
    glbcenttxtinclpp->Draw("L same");
    drawText("#LTT_{AA}#GT and lumi. unc.", 0.586, sphenixposy - 0.033, 1, 18);

    c_raa->SaveAs(Form("%s_%s.pdf", append_suffix_to_stem("c_raa", tag, output_suffix).c_str(), rs));

    TCanvas* c_raa_cent = new TCanvas(Form("c_raa_cent_%s", rs), "", 700, 600);
    c_raa_cent->cd();
    c_raa_cent->SetTicks(1, 1);
    c_raa_cent->SetLeftMargin(0.13);
    c_raa_cent->SetRightMargin(0.05);
    c_raa_cent->SetTopMargin(0.07);
    c_raa_cent->SetBottomMargin(0.11);

    double xrangemaxraacent = 67;
    TH1D* hframe_raa_cent = new TH1D(Form("hframe_raa_cent_%s", rs), ";p_{T} [GeV];R_{AA}", 100, xrangemin, xrangemaxraacent);
    hframe_raa_cent->GetXaxis()->CenterTitle();
    hframe_raa_cent->GetYaxis()->CenterTitle();
    hframe_raa_cent->GetYaxis()->SetRangeUser(0.0, 2.0);
    hframe_raa_cent->GetXaxis()->SetTitleSize(0.045);
    hframe_raa_cent->GetXaxis()->SetTitleOffset(1.1);
    hframe_raa_cent->GetYaxis()->SetTitleSize(0.046);
    hframe_raa_cent->GetYaxis()->SetLabelSize(0.043);
    hframe_raa_cent->GetXaxis()->SetLabelSize(0.043);
    hframe_raa_cent->Draw();

    TLine* line_raa_cent_unity = new TLine(xrangemin, 1.0, xrangemax, 1.0);
    line_raa_cent_unity->SetLineStyle(2);
    line_raa_cent_unity->SetLineWidth(2);
    line_raa_cent_unity->SetLineColor(kBlack);

    TLegend* leg_raa_cent1 = new TLegend(0.338, 0.680, 0.602, 0.793);
    SetLegendStyle(leg_raa_cent1);
    leg_raa_cent1->SetTextSize(0.0315);
    TLegend* leg_raa_cent2 = new TLegend(0.487, 0.680, 0.742, 0.793);
    SetLegendStyle(leg_raa_cent2);
    leg_raa_cent2->SetTextSize(0.0315);

    TGraphAsymmErrors *graa_cent_sys[nCentBins];

    for (int ic = 0; ic < nCentBins; ++ic) {
      if (!graa_cent[ic]) continue;
      for (int ip = graa_cent[ic]->GetN() - 1; ip >= 0; --ip) {
        double x, y;
        graa_cent[ic]->GetPoint(ip, x, y);
        if (x > 60.0) graa_cent[ic]->RemovePoint(ip);
      }
    }

    for (int ic = nCentBins-1; ic >=0; --ic) {
      graa_cent[ic]->SetTitle("");
      graa_cent[ic]->SetMarkerColor(color[ic]);
      graa_cent[ic]->SetLineColor(color[ic]);
      graa_cent[ic]->SetLineWidth(2);
      graa_cent[ic]->SetMarkerStyle(kFullCircle);
      graa_cent[ic]->SetMarkerSize(1.25);
      graa_cent_sys[ic] = make_syst_graph(
          graa_cent[ic], h_sys_raa_cent_up[ic], h_sys_raa_cent_dn[ic],
          Form("graa_cent%d_sys_%s", ic, rs));
      if (graa_cent_sys[ic]) {
        graa_cent_sys[ic]->SetFillColorAlpha(colorsys[ic], 0.75);
        if(ic==1) graa_cent_sys[ic]->SetFillColorAlpha(colorsys[ic], 0.3);
        if(ic==2) graa_cent_sys[ic]->SetFillColorAlpha(colorsys[ic], 0.8);
        graa_cent_sys[ic]->SetLineColor(color[ic]);
        graa_cent_sys[ic]->GetXaxis()->SetTitle("p_{T} [GeV]");
        graa_cent_sys[ic]->GetYaxis()->SetTitle("R_{AA}");
        graa_cent_sys[ic]->GetYaxis()->SetTitleSize(1.4);
        graa_cent_sys[ic]->GetXaxis()->SetTitleSize(1.4);
        graa_cent_sys[ic]->SetLineWidth(1);
        graa_cent_sys[ic]->SetMarkerStyle(kFullCircle);
        graa_cent_sys[ic]->SetMarkerColor(color[ic]);
        graa_cent_sys[ic]->Draw("5 same");
      }
      graa_cent[ic]->Draw("PE same");
    }

    for(int ic=0;ic<nCentBins; ++ic){
      TGraphAsymmErrors* leg_src = graa_cent_sys[ic] ? graa_cent_sys[ic] : graa_cent[ic];
      const char* leg_opt = graa_cent_sys[ic] ? "PFE" : "PE";
      if(ic<2) leg_raa_cent1->AddEntry(leg_src, cent_str[ic].c_str(), leg_opt);
      else leg_raa_cent2->AddEntry(leg_src, cent_str[ic].c_str(), leg_opt);
    }
    leg_raa_cent1->Draw("same");
    leg_raa_cent2->Draw("same");
    dashedLine(19,1,xrangemaxraacent,1,1,2);

    double boxdiffraacent=1.25;
    TBox *glbcentpp =  new TBox(xrangemaxraacent - boxdiffraacent, 1.0 - pplumiuncup, xrangemaxraacent, 1.0 + pplumiuncdown);
    glbcentpp->SetLineColor(kBlack);
    glbcentpp->SetFillColorAlpha(kGray+1,0.6);
    glbcentpp->Draw("L same");
    TBox *glbcent[nCentBins];
    for(int ic=0; ic<nCentBins; ic++){
      glbcent[ic]= new TBox(xrangemaxraacent - boxdiffraacent*(ic+2), 1.0 - ncoll_unc[ic], xrangemaxraacent - boxdiffraacent*(ic+1), 1.0 + ncoll_unc[ic]);
      glbcent[ic] -> SetLineColor(color[ic]);
      glbcent[ic] -> SetFillColorAlpha(colorsys[ic],0.85);
      if(ic==1) glbcent[ic] -> SetFillColorAlpha(colorsys[ic],0.8);
      if(ic==2) glbcent[ic] -> SetFillColorAlpha(colorsys[ic],0.8);
      glbcent[ic]->Draw("L same");
    }

    sphenixposx = 0.17;
    sphenixposy = 0.87;
    sphenix_ydiff = 0.06;

    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 22);
    drawText(Form("O+O %.1f nb^{-1}, #kern[-0.34]{#it{p}+#it{p}} %.1f pb^{-1} (200 GeV)",kOOTotalLumiPbInv*1000.,kPpTotalLumiPbInv), sphenixposx, sphenixposy + 0.08, 1, 21);
    drawText(Form("|#eta| < %.1f", jet_eta_cut_r[ir]), sphenixposx, sphenixposy - 1*sphenix_ydiff, 1, 19);
    drawText(Form("anti-k_{t} #kern[-0.86]{#it{R}}=%s", rl), sphenixposx, sphenixposy - 2 * sphenix_ydiff+0.007, 1, 19);

    xboxtxt=35.6;
    xboxdiff=0.8;
    TBox *glbcenttxt[nCentBins+1];
    for(int ic=0; ic<nCentBins+1; ic++){
      glbcenttxt[ic]= new TBox(xboxtxt-xboxdiff*(ic+1), 1.686, xboxtxt-xboxdiff*ic, 1.774);
      if(ic==0){
        glbcenttxt[ic]->SetLineColor(kBlack);
        glbcenttxt[ic]->SetFillColorAlpha(kGray,0.8);
      }
      else{
        glbcenttxt[ic] -> SetLineColor(color[ic-1]);
        glbcenttxt[ic] -> SetFillColorAlpha(colorsys[ic-1],0.8);
      }
      glbcenttxt[ic]->Draw("L same");
    }
    drawText("#LTT_{AA}#GT and lumi. unc.", sphenixposx+0.26, sphenixposy - sphenix_ydiff*1, 1, 19);
    c_raa_cent->SaveAs(Form("%s_%s.pdf", append_suffix_to_stem("c_raa_cent", tag, output_suffix).c_str(), rs));


    // RCP_lowcent canvas — 0-20% and 20-40% divided by 40-60%
    if (h_rcp_lowcent[0]) {
      TCanvas* c_rcp_lowcent = new TCanvas(Form("c_rcp_lowcent_sub_calib_%s", rs), "", 700, 600);
      c_rcp_lowcent->cd();
      c_rcp_lowcent->SetTicks(1, 1);
      c_rcp_lowcent->SetLeftMargin(0.13);
      c_rcp_lowcent->SetRightMargin(0.05);
      c_rcp_lowcent->SetTopMargin(0.05);
      c_rcp_lowcent->SetBottomMargin(0.11);

      TH1D* hframe_rcp_lc = new TH1D(Form("hframe_rcp_lc_%s", rs), ";p_{T} [GeV];R_{CP}", 100, xrangemin, xrangemax);
      hframe_rcp_lc->GetXaxis()->CenterTitle();
      hframe_rcp_lc->GetYaxis()->CenterTitle();
      hframe_rcp_lc->GetYaxis()->SetRangeUser(0.0, maxy_rcp+0.14);
      hframe_rcp_lc->GetXaxis()->SetTitleSize(0.045);
      hframe_rcp_lc->GetXaxis()->SetTitleOffset(1.1);
      hframe_rcp_lc->GetYaxis()->SetTitleSize(0.046);
      hframe_rcp_lc->GetYaxis()->SetLabelSize(0.043);
      hframe_rcp_lc->GetXaxis()->SetLabelSize(0.043);
      hframe_rcp_lc->Draw();

      TLegend* leg_rcp_lc = new TLegend(0.267, 0.69, 0.535, 0.82);
      SetLegendStyle(leg_rcp_lc);
      leg_rcp_lc->SetTextSize(0.030);

      for (int ic = 0; ic < nCentBins - 2; ++ic) {
        TGraphAsymmErrors* g_rcp_lc = new TGraphAsymmErrors(h_rcp_lowcent[ic]);
        g_rcp_lc->SetTitle("");
        g_rcp_lc->SetMarkerColor(color[ic]);
        g_rcp_lc->SetLineColor(color[ic]);
        g_rcp_lc->SetLineWidth(2);
        g_rcp_lc->SetMarkerStyle(kFullCircle);
        g_rcp_lc->SetMarkerSize(1.25);
        for (int ip = g_rcp_lc->GetN() - 1; ip >= 0; --ip) {
          double x, y;
          g_rcp_lc->GetPoint(ip, x, y);
          if (x > 60.0) g_rcp_lc->RemovePoint(ip);
        }

        TGraphAsymmErrors* g_rcp_lc_sys = make_syst_graph(g_rcp_lc, h_sys_rcp_lowcent_up[ic], h_sys_rcp_lowcent_dn[ic],Form("g_rcp_lowcent_sys_%d_%s", ic, rs));
        if (g_rcp_lc_sys) {
          g_rcp_lc_sys->SetFillColorAlpha(colorsys[ic], 0.75);
          if (ic == 1) g_rcp_lc_sys->SetFillColorAlpha(colorsys[ic], 0.3);
          g_rcp_lc_sys->SetLineColor(color[ic]);
          g_rcp_lc_sys->SetMarkerColor(color[ic]);
          g_rcp_lc_sys->SetMarkerStyle(kFullCircle);
          g_rcp_lc_sys->SetLineWidth(1);
          g_rcp_lc_sys->Draw("5 same");
          leg_rcp_lc->AddEntry(g_rcp_lc_sys, Form("%s / %s", cent_str[ic].c_str(), cent_str[nCentBins - 2].c_str()), "PFE");
        }
        g_rcp_lc->Draw("PE same");
      }
      leg_rcp_lc->Draw("same");

      dashedLine(xrangemin, 1.0, xrangemax, 1.0, kBlack);
      TBox *glbrcplc1 = new TBox(xrangemax-boxdiff, 1.0 - rcp_ncoll_unc_4060[0], xrangemax, 1.0 + rcp_ncoll_unc_4060[0]);
      glbrcplc1->SetFillColorAlpha(colorsys[0], 0.85);
      glbrcplc1->SetLineColor(color[0]);
      glbrcplc1->Draw("L same");
      TBox *glbrcplc2 = new TBox(xrangemax-boxdiff*2, 1.0 - rcp_ncoll_unc_4060[1], xrangemax-boxdiff, 1.0 + rcp_ncoll_unc_4060[1]);
      glbrcplc2->SetFillColorAlpha(colorsys[1], 0.8);
      glbrcplc2->SetLineColor(color[1]);
      glbrcplc2->Draw("L same");

      sphenixposx = 0.63;
      sphenixposy = 0.89;
      sphenix_ydiff = 0.06;
      drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 22);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
      drawText(Form("#it{L}_{int} = %.1f nb^{-1}",kOOTotalLumiPbInv*1000), sphenixposx, sphenixposy - 2*sphenix_ydiff, 1, 19);
      drawText(Form("|#eta| < %.1f", jet_eta_cut_r[ir]), sphenixposx, sphenixposy - 3* sphenix_ydiff - 0.0, 1, 19);
      drawText(Form("anti-k_{t} #kern[-0.85]{#it{R}}=%s", rl), sphenixposx, sphenixposy - 4* sphenix_ydiff + 0.005, 1, 19);

      xboxtxt=27.95;
      xboxdiff=0.803;
      txtboxposy1=1.56, txtboxposy2=1.63;
      TBox *glblowrcptxt1 = new TBox(xboxtxt-xboxdiff, txtboxposy1, xboxtxt-xboxdiff*0, txtboxposy2);
      glblowrcptxt1->SetLineColor(color[0]);
      glblowrcptxt1->SetFillColorAlpha(colorsys[0],0.6);
      TBox *glblowrcptxt2 = new TBox(xboxtxt-xboxdiff*2, txtboxposy1, xboxtxt - xboxdiff, txtboxposy2);
      glblowrcptxt2->SetLineColor(color[1]);
      glblowrcptxt2->SetFillColorAlpha(colorsys[1],0.6);
      glblowrcptxt1->Draw("L same");
      glblowrcptxt2->Draw("L same");
      drawText("#LTT_{AA}#GT unc.", sphenixposx-0.31, sphenixposy -0.016, 1, 18);

      c_rcp_lowcent->SaveAs(Form("%s_%s.pdf", append_suffix_to_stem("c_rcp_lowcent_sub", tag, output_suffix).c_str(), rs));
    }
  }  // end R loop

  if (fsys) fsys->Close();
  fin->Close();
}
