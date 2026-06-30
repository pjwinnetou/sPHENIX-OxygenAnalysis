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
#include "../../Headers/basicplotutils.h"
#include "../../Headers/analysiscuts.h"
#include "bkgremoval_workflow.h"

namespace
{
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

  const std::string tag = BkgRemovalWorkflow::option_tag(apply_reco_pt_reweight, applyDijetCut,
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
  constexpr double maxy_rcp = 1.5;

  const int nSelections = nCentBins + 1;
  const int spectra_colors[nSelections] = {kBlack, color[0], color[1], color[2], color[3]};
  const int spectra_markers[nSelections] = {kFullSquare, kFullCircle, kFullCircle, kFullCircle, kFullCircle};

  TH1D* hfinal_spectra[nSelections] = {nullptr};
  TH1D* h_rcp[nCentBins - 1] = {nullptr};
  TH1D* h_rcp_lowcent[nCentBins - 2] = {nullptr};
  TGraphAsymmErrors* graa = dynamic_cast<TGraphAsymmErrors*>(fin->Get("graa"));
  TGraphAsymmErrors* graa_cent[nCentBins] = {nullptr};

  for (int isel = 0; isel < nSelections; ++isel) {
    const std::string suffix = (isel == 0) ? "" : Form("_cent%d", isel - 1);
    hfinal_spectra[isel] = load_hist_owned(fin, Form("h_taa_normalized_spectrum%s", suffix.c_str()));
    if (!hfinal_spectra[isel]) {
      hfinal_spectra[isel] = load_hist_owned(fin, Form("h_final_unfolded_normalized%s", suffix.c_str()));
    }
  }
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    h_rcp[ic] = load_hist_owned(fin, Form("h_rcp_%d", ic));
  }
  for (int ic = 0; ic < nCentBins - 2; ++ic) {
    h_rcp_lowcent[ic] = load_hist_owned(fin, Form("h_rcp_lowcent_%d", ic));
  }
  if (graa) graa = static_cast<TGraphAsymmErrors*>(graa->Clone("graa_draw"));
  for (int ic = 0; ic < nCentBins; ++ic) {
    TGraphAsymmErrors* gin = dynamic_cast<TGraphAsymmErrors*>(fin->Get(Form("graa_cent%d", ic)));
    if (gin) graa_cent[ic] = static_cast<TGraphAsymmErrors*>(gin->Clone(Form("graa_cent%d_draw", ic)));
  }

  if (!hfinal_spectra[1] || !h_rcp[0] || !graa || !graa_cent[0]) {
    std::cerr << "draw_final_spectra: missing required objects in " << fin_name << ".root" << std::endl;
    fin->Close();
    return;
  }

  // Load total systematics from the dijet-appropriate combined file
  TH1D* h_sys_rcp_up[nCentBins - 1] = {nullptr};
  TH1D* h_sys_rcp_dn[nCentBins - 1] = {nullptr};
  TH1D* h_sys_rcp_lowcent_up[nCentBins - 2] = {nullptr};
  TH1D* h_sys_rcp_lowcent_dn[nCentBins - 2] = {nullptr};
  TH1D* h_sys_raa_incl_up = nullptr;
  TH1D* h_sys_raa_incl_dn = nullptr;
  {
    const int dijet_num = applyDijetCut ? 1 : 0;
    const std::string sys_fname = Form("../../Systematics/systematics_combined_dijet%d_ptrecoweight0.root",
                                       dijet_num);
    TFile* fsys = TFile::Open(sys_fname.c_str(), "READ");
    if (fsys && !fsys->IsZombie()) {
      const char* rcp_labels[nCentBins - 1] = {"020", "2040", "4060"};
      for (int ic = 0; ic < nCentBins - 1; ++ic) {
        h_sys_rcp_up[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_up_rcp_%s", rcp_labels[ic])));
        h_sys_rcp_dn[ic] = static_cast<TH1D*>(fsys->Get(Form("h_sys_total_down_rcp_%s", rcp_labels[ic])));
        if (h_sys_rcp_up[ic]) h_sys_rcp_up[ic]->SetDirectory(nullptr);
        if (h_sys_rcp_dn[ic]) h_sys_rcp_dn[ic]->SetDirectory(nullptr);
      }
      const char* rcp_lc_labels[nCentBins - 2] = {"020", "2040"};
      for (int ic = 0; ic < nCentBins - 2; ++ic) {
        h_sys_rcp_lowcent_up[ic] = static_cast<TH1D*>(
            fsys->Get(Form("h_sys_total_up_rcp_lowcent_%s", rcp_lc_labels[ic])));
        h_sys_rcp_lowcent_dn[ic] = static_cast<TH1D*>(
            fsys->Get(Form("h_sys_total_down_rcp_lowcent_%s", rcp_lc_labels[ic])));
        if (h_sys_rcp_lowcent_up[ic]) h_sys_rcp_lowcent_up[ic]->SetDirectory(nullptr);
        if (h_sys_rcp_lowcent_dn[ic]) h_sys_rcp_lowcent_dn[ic]->SetDirectory(nullptr);
      }
      h_sys_raa_incl_up = static_cast<TH1D*>(fsys->Get("h_sys_total_up_raa_incl"));
      h_sys_raa_incl_dn = static_cast<TH1D*>(fsys->Get("h_sys_total_down_raa_incl"));
      if (h_sys_raa_incl_up) h_sys_raa_incl_up->SetDirectory(nullptr);
      if (h_sys_raa_incl_dn) h_sys_raa_incl_dn->SetDirectory(nullptr);
      fsys->Close();
    } else {
      std::cerr << "draw_final_spectra: could not open " << sys_fname << " — syst bands skipped\n";
    }
  }

  // Build a syst-band TGraphAsymmErrors from a nominal graph.
  // h_up / h_dn contain fractional uncertainties (e.g. 0.15 = 15%).
  // Errors are set to |y| * fraction; x errors match the nominal or fall back to half the syst-hist bin width.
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
  double sphenixposy = 0.87;
  double sphenix_ydiff = 0.07;
  double xpos2d = 0.63;
  double ypos2d = 0.85;
  double ydiff2d = 0.06;

  TCanvas* c_rcp_sub_calib = new TCanvas("c_rcp_sub_calib", "", 700, 600);
  c_rcp_sub_calib->cd();
  c_rcp_sub_calib->SetTicks(1, 1);
  c_rcp_sub_calib->SetLeftMargin(0.13);
  c_rcp_sub_calib->SetRightMargin(0.05);
  c_rcp_sub_calib->SetTopMargin(0.05);
  c_rcp_sub_calib->SetBottomMargin(0.10);

  TLegend* leg_rcp = new TLegend(0.24, 0.69, 0.48, 0.90);
  SetLegendStyle(leg_rcp);
  leg_rcp->SetTextSize(0.028);

  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    TGraphAsymmErrors* g_rcp = new TGraphAsymmErrors(h_rcp[ic]);
    g_rcp->SetMarkerColor(color[ic]);
    g_rcp->SetLineColor(color[ic]);
    g_rcp->SetLineWidth(2);
    g_rcp->SetMarkerStyle(kFullCircle);
    g_rcp->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    g_rcp->GetYaxis()->SetTitle("R_{CP}");
    g_rcp->GetXaxis()->CenterTitle();
    g_rcp->GetYaxis()->CenterTitle();
    g_rcp->GetYaxis()->SetRangeUser(0.0, maxy_rcp);
    g_rcp->GetXaxis()->SetRangeUser(xrangemin, xrangemax);
    if (ic == 0) g_rcp->Draw("APE");  // establish axes on first draw

    TGraphAsymmErrors* g_rcp_sys = make_syst_graph(g_rcp, h_sys_rcp_up[ic], h_sys_rcp_dn[ic],
                                                    Form("g_rcp_sys_%d", ic));
    if (g_rcp_sys) {
      g_rcp_sys->SetFillColorAlpha(colorsys[ic], 0.5);
      g_rcp_sys->SetLineColor(color[ic]);
      g_rcp_sys->SetMarkerSize(0);
      g_rcp_sys->Draw("5 same");
    }
    g_rcp->Draw("PE same");
    leg_rcp->AddEntry(g_rcp, Form("%s / %s", cent_str[ic].c_str(), cent_str[nCentBins - 1].c_str()), "PE");
  }
  leg_rcp->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
  drawText("|#eta^{jet}| < 0.7", xpos2d, ypos2d - ydiff2d * 2, 1, 18);
  drawText("anti-k_{t} R=0.4", xpos2d, ypos2d - ydiff2d * 3, 1, 18);
  drawText(final_dijet_label(applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper), xpos2d, ypos2d - ydiff2d * 4, 1, 18);
  c_rcp_sub_calib->SaveAs(Form("%s.pdf", append_suffix_to_stem("c_rcp_sub", tag, output_suffix).c_str()));

  TCanvas* c_unfold_spectra = new TCanvas("c_unfold_spectra", "", 700, 600);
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
  for (int isel = 1; isel < nSelections; ++isel) {
    hfinal_spectra[isel]->SetMarkerColor(spectra_colors[isel]);
    hfinal_spectra[isel]->SetLineColor(spectra_colors[isel]);
    hfinal_spectra[isel]->SetLineWidth(2);
    hfinal_spectra[isel]->SetMarkerStyle(spectra_markers[isel]);
    hfinal_spectra[isel]->GetXaxis()->CenterTitle();
    hfinal_spectra[isel]->GetYaxis()->CenterTitle();
    hfinal_spectra[isel]->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    hfinal_spectra[isel]->GetYaxis()->SetTitle("#frac{1}{T_{AA}} #frac{dN}{dp_{T}d#eta} [pb/GeV]");
    hfinal_spectra[isel]->SetMinimum(1e-5);
    hfinal_spectra[isel]->SetMaximum(1e+9);
    hfinal_spectra[isel]->GetXaxis()->SetRangeUser(xrangemin, xrangemax);
    if (isel == 1) hfinal_spectra[isel]->Draw("hist");
    else hfinal_spectra[isel]->Draw("hist same");
    hfinal_spectra[isel]->Draw("p same");
    leg_spectra->AddEntry(hfinal_spectra[isel], cent_str[isel - 1].c_str(), "pel");
  }
  leg_spectra->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
  drawText("|#eta^{jet}| < 0.7", xpos2d, ypos2d - ydiff2d * 2, 1, 18);
  drawText(final_dijet_label(applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper), xpos2d, ypos2d - ydiff2d * 3, 1, 18);
  c_unfold_spectra->SaveAs(Form("%s.pdf", append_suffix_to_stem("c_unfold_spectra", tag, output_suffix).c_str()));

  graa->SetMarkerColor(kBlack);
  graa->SetLineColor(kBlack);
  graa->SetLineWidth(2);
  graa->SetMarkerStyle(kFullCircle);
  graa->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  graa->GetYaxis()->SetTitle("R_{AA}");
  graa->GetXaxis()->CenterTitle();
  graa->GetYaxis()->CenterTitle();
  graa->GetYaxis()->SetRangeUser(0, 5);

  TCanvas* c_raa = new TCanvas("c_raa", "", 700, 600);
  c_raa->cd();
  c_raa->SetTicks(1, 1);
  c_raa->SetLeftMargin(0.13);
  c_raa->SetRightMargin(0.05);
  c_raa->SetTopMargin(0.05);
  c_raa->SetBottomMargin(0.10);
  graa->Draw("APE");  // establish axes

  TGraphAsymmErrors* graa_sys = make_syst_graph(graa, h_sys_raa_incl_up, h_sys_raa_incl_dn, "graa_sys");
  if (graa_sys) {
    graa_sys->SetFillColorAlpha(kGray+1, 0.5);
    graa_sys->SetLineColor(kBlack);
    graa_sys->SetMarkerSize(0);
    graa_sys->Draw("5 same");
  }
  graa->Draw("PE same");

  TLegend* leg_raa = new TLegend(0.15, 0.50, 0.40, 0.58);
  SetLegendStyle(leg_raa);
  leg_raa->SetTextSize(0.028);
  leg_raa->AddEntry(graa, "Inclusive jet 0-100%", "PE");
  leg_raa->Draw("same");

  sphenixposx= 0.17;
  sphenixposy=0.88;
  drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
  drawText("|#eta^{jet}| < 0.7", sphenixposx, sphenixposy - 2 * sphenix_ydiff, 1, 18);
  drawText("anti-k_{t} R=0.4", sphenixposx, sphenixposy - 3 * sphenix_ydiff, 1, 18);
  drawText(final_dijet_label(applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper), sphenixposx, sphenixposy - 4 * sphenix_ydiff, 1, 18);
  c_raa->SaveAs(Form("%s.pdf", append_suffix_to_stem("c_raa", tag, output_suffix).c_str()));

  TCanvas* c_raa_cent = new TCanvas("c_raa_cent", "", 700, 600);
  c_raa_cent->cd();
  c_raa_cent->SetTicks(1, 1);
  c_raa_cent->SetLeftMargin(0.13);
  c_raa_cent->SetRightMargin(0.05);
  c_raa_cent->SetTopMargin(0.05);
  c_raa_cent->SetBottomMargin(0.10);

  TH1D* hframe_raa_cent = new TH1D("hframe_raa_cent", ";p_{T}^{jet} [GeV];R_{AA}", 100, xrangemin, xrangemax);
  hframe_raa_cent->GetXaxis()->CenterTitle();
  hframe_raa_cent->GetYaxis()->CenterTitle();
  hframe_raa_cent->GetYaxis()->SetRangeUser(0.0, 5.0);
  hframe_raa_cent->Draw();

  TLine* line_raa_cent_unity = new TLine(xrangemin, 1.0, xrangemax, 1.0);
  line_raa_cent_unity->SetLineStyle(2);
  line_raa_cent_unity->SetLineWidth(1);
  line_raa_cent_unity->SetLineColor(kGray + 1);
  line_raa_cent_unity->Draw("same");

  TLegend* leg_raa_cent = new TLegend(0.22, 0.64, 0.50, 0.88);
  SetLegendStyle(leg_raa_cent);
  leg_raa_cent->SetTextSize(0.028);
  for (int ic = 0; ic < nCentBins; ++ic) {
    graa_cent[ic]->SetMarkerColor(color[ic]);
    graa_cent[ic]->SetLineColor(color[ic]);
    graa_cent[ic]->SetLineWidth(2);
    graa_cent[ic]->SetMarkerStyle(kFullCircle);
    graa_cent[ic]->Draw("PE same");
    leg_raa_cent->AddEntry(graa_cent[ic], cent_str[ic].c_str(), "PE");
  }
  leg_raa_cent->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
  drawText("|#eta^{jet}| < 0.7", sphenixposx, sphenixposy - 2 * sphenix_ydiff, 1, 18);
  drawText("anti-k_{t} R=0.4", sphenixposx, sphenixposy - 3 * sphenix_ydiff, 1, 18);
  drawText(final_dijet_label(applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper), sphenixposx, sphenixposy - 4 * sphenix_ydiff, 1, 18);
  c_raa_cent->SaveAs(Form("%s.pdf", append_suffix_to_stem("c_raa_cent", tag, output_suffix).c_str()));

  // RCP_lowcent canvas — 0-20% and 20-40% divided by 40-60%
  if (h_rcp_lowcent[0]) {
    TCanvas* c_rcp_lowcent = new TCanvas("c_rcp_lowcent_sub_calib", "", 700, 600);
    c_rcp_lowcent->cd();
    c_rcp_lowcent->SetTicks(1, 1);
    c_rcp_lowcent->SetLeftMargin(0.13);
    c_rcp_lowcent->SetRightMargin(0.05);
    c_rcp_lowcent->SetTopMargin(0.05);
    c_rcp_lowcent->SetBottomMargin(0.10);

    TLegend* leg_rcp_lc = new TLegend(0.24, 0.74, 0.48, 0.90);
    SetLegendStyle(leg_rcp_lc);
    leg_rcp_lc->SetHeader(Form("%s",final_dijet_label(applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper)));
    leg_rcp_lc->SetTextSize(0.030);

    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      TGraphAsymmErrors* g_rcp_lc = new TGraphAsymmErrors(h_rcp_lowcent[ic]);
      g_rcp_lc->SetMarkerColor(color[ic]);
      g_rcp_lc->SetLineColor(color[ic]);
      g_rcp_lc->SetLineWidth(2);
      g_rcp_lc->SetMarkerStyle(kFullCircle);
      g_rcp_lc->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
      g_rcp_lc->GetYaxis()->SetTitle("R_{CP}");
      g_rcp_lc->GetXaxis()->CenterTitle();
      g_rcp_lc->GetYaxis()->CenterTitle();
      g_rcp_lc->GetYaxis()->SetRangeUser(0.0, maxy_rcp);
      g_rcp_lc->GetXaxis()->SetRangeUser(xrangemin, xrangemax);
      if (ic == 0) g_rcp_lc->Draw("APE");

      TGraphAsymmErrors* g_rcp_lc_sys = make_syst_graph(g_rcp_lc, h_sys_rcp_lowcent_up[ic], h_sys_rcp_lowcent_dn[ic],Form("g_rcp_lowcent_sys_%d", ic));
      if (g_rcp_lc_sys) {
        g_rcp_lc_sys->SetFillColorAlpha(colorsys[ic], 0.5);
        g_rcp_lc_sys->SetLineColor(color[ic]);
        g_rcp_lc_sys->SetMarkerSize(0);
        g_rcp_lc_sys->Draw("5 same");
      }
      g_rcp_lc->Draw("PE same");
      leg_rcp_lc->AddEntry(g_rcp_lc,Form("%s / %s", cent_str[ic].c_str(), cent_str[nCentBins - 2].c_str()), "PE");
    }
    leg_rcp_lc->Draw("same");
    
    sphenixposx = 0.63;
    sphenixposy = 0.87;
    sphenix_ydiff = 0.065;

    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText("|#eta^{jet}| < 0.7", sphenixposx, sphenixposy - 2 * sphenix_ydiff, 1, 18);
    drawText("anti-k_{t} R=0.4", sphenixposx, sphenixposy - 3 * sphenix_ydiff, 1, 18);
    c_rcp_lowcent->SaveAs(Form("%s.pdf", append_suffix_to_stem("c_rcp_lowcent_sub", tag, output_suffix).c_str()));
  }

  fin->Close();
}
