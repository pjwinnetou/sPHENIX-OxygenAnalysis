#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/jettreesetup.h"
#include "../Unfolding/unfolding_workflow.h"

namespace {

TH1D* load_hist_owned(TFile* fin, const std::string& name)
{
  TH1D* hin = dynamic_cast<TH1D*>(fin->Get(name.c_str()));
  if (!hin) return nullptr;
  TH1D* hout = static_cast<TH1D*>(hin->Clone(Form("%s_draw", name.c_str())));
  hout->SetDirectory(nullptr);
  return hout;
}

TGraphAsymmErrors* make_stat_graph(TH1D* h, const char* name, double xmax_cut = 60.0)
{
  if (!h) return nullptr;
  TGraphAsymmErrors* g = new TGraphAsymmErrors(h);
  g->SetName(name);
  g->SetTitle("");
  for (int ip = g->GetN() - 1; ip >= 0; --ip) {
    double x, y;
    g->GetPoint(ip, x, y);
    if (x > xmax_cut) g->RemovePoint(ip);
  }
  return g;
}

}  // namespace

void draw_rcp_statonly(bool applyDijetCut = false, bool applyTimeShiftCorrection = true)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string tag = UnfoldingWorkflow::option_tag(false, applyDijetCut,
                                                        false, false,
                                                        applyTimeShiftCorrection);
  const std::string fin_name = Form("final_spectra_OO_%s.root", tag.c_str());
  TFile* fin = TFile::Open(fin_name.c_str(), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "draw_rcp_statonly: failed to open " << fin_name << std::endl;
    return;
  }

  constexpr double xrangemin = 19.0;
  constexpr double xrangemax = 60.0;
  constexpr double maxy_rcp = 1.6;

  double sphenixposx = 0.63;
  double sphenixposy = 0.89;
  double sphenix_ydiff = 0.06;

  const char* r_label[kNR] = {"R=0.3", "R=0.4", "R=0.5", "R=0.6", "R=0.7", "R=0.8"};

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];

    TH1D* h_rcp[nCentBins - 1] = {nullptr};
    TH1D* h_rcp_lowcent[nCentBins - 2] = {nullptr};
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      h_rcp[ic] = load_hist_owned(fin, Form("h_rcp_%d_%s", ic, rs));
    }
    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      h_rcp_lowcent[ic] = load_hist_owned(fin, Form("h_rcp_lowcent_%d_%s", ic, rs));
    }
    if (!h_rcp[0]) {
      std::cerr << "draw_rcp_statonly: h_rcp_0_" << rs << " missing in " << fin_name << std::endl;
      continue;
    }

  {
    TCanvas* c = new TCanvas(Form("c_rcp_sub_statonly_%s", rs), "", 700, 600);
    c->cd();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);
    c->SetBottomMargin(0.11);

    TH1D* hframe = new TH1D(Form("hframe_rcp_stat_%s", rs), ";p_{T} [GeV];R_{CP}", 100, xrangemin, xrangemax);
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

    TGraphAsymmErrors* g_arr[nCentBins - 1] = {nullptr};
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      TGraphAsymmErrors* g = make_stat_graph(h_rcp[ic], Form("g_rcp_stat_%d_%s", ic, rs), xrangemax);
      if (!g) continue;
      g->SetMarkerColor(color[ic]);
      g->SetLineColor(color[ic]);
      g->SetLineWidth(2);
      g->SetMarkerStyle(kFullCircle);
      g->SetMarkerSize(1.25);
      g_arr[ic] = g;
      leg->AddEntry(g, Form("%s / %s", cent_str[ic].c_str(), cent_str[nCentBins - 1].c_str()), "pe");
    }
    // Draw order: 40-60 (bottom), 0-20 (middle), 20-40 (top)
    const int rcp_draw_order[3] = {2, 0, 1};
    for (int i = 0; i < nCentBins - 1; ++i) {
      const int ic = rcp_draw_order[i];
      if (g_arr[ic]) g_arr[ic]->Draw("PE same");
    }
    leg->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 22);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText(Form("#it{L}_{int} = %.1f nb^{-1}", kOOTotalLumiPbInv * 1000), sphenixposx, sphenixposy - 2 * sphenix_ydiff, 1, 19);
    drawText(Form("|#eta| < %.1f", jet_eta_cut_r[r]), sphenixposx, sphenixposy - 3 * sphenix_ydiff, 1, 19);
    drawText(Form("anti-k_{t} #kern[-0.85]{#it{R}}=%.1f", 0.3 + 0.1 * r), sphenixposx, sphenixposy - 4 * sphenix_ydiff + 0.005, 1, 19);
    drawText("Stat. unc. only", sphenixposx, sphenixposy - 5 * sphenix_ydiff + 0.005, 1, 18);

    dashedLine(xrangemin, 1.0, xrangemax, 1.0, kBlack);

    c->SaveAs(Form("c_rcp_sub_%s_%s_statonly.pdf", tag.c_str(), rs));
    delete c;
  }

  if (h_rcp_lowcent[0]) {
    TCanvas* c = new TCanvas(Form("c_rcp_lowcent_sub_statonly_%s", rs), "", 700, 600);
    c->cd();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);
    c->SetBottomMargin(0.11);

    TH1D* hframe = new TH1D(Form("hframe_rcp_lc_stat_%s", rs), ";p_{T} [GeV];R_{CP}", 100, xrangemin, xrangemax);
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetYaxis()->SetRangeUser(0.0, maxy_rcp + 0.14);
    hframe->GetXaxis()->SetTitleSize(0.045);
    hframe->GetXaxis()->SetTitleOffset(1.1);
    hframe->GetYaxis()->SetTitleSize(0.046);
    hframe->GetYaxis()->SetLabelSize(0.043);
    hframe->GetXaxis()->SetLabelSize(0.043);
    hframe->Draw();

    TLegend* leg = new TLegend(0.267, 0.69, 0.535, 0.82);
    SetLegendStyle(leg);
    leg->SetTextSize(0.030);

    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      TGraphAsymmErrors* g = make_stat_graph(h_rcp_lowcent[ic], Form("g_rcp_lc_stat_%d_%s", ic, rs), xrangemax);
      if (!g) continue;
      g->SetMarkerColor(color[ic]);
      g->SetLineColor(color[ic]);
      g->SetLineWidth(2);
      g->SetMarkerStyle(kFullCircle);
      g->SetMarkerSize(1.25);
      g->Draw("PE same");
      leg->AddEntry(g, Form("%s / %s", cent_str[ic].c_str(), cent_str[nCentBins - 2].c_str()), "pe");
    }
    leg->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 22);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText(Form("#it{L}_{int} = %.1f nb^{-1}", kOOTotalLumiPbInv * 1000), sphenixposx, sphenixposy - 2 * sphenix_ydiff, 1, 19);
    drawText(Form("|#eta| < %.1f", jet_eta_cut_r[r]), sphenixposx, sphenixposy - 3 * sphenix_ydiff, 1, 19);
    drawText(Form("anti-k_{t} #kern[-0.85]{#it{R}}=%.1f", 0.3 + 0.1 * r), sphenixposx, sphenixposy - 4 * sphenix_ydiff + 0.005, 1, 19);
    drawText("Stat. unc. only", sphenixposx, sphenixposy - 5 * sphenix_ydiff + 0.005, 1, 18);

    dashedLine(xrangemin, 1.0, xrangemax, 1.0, kBlack);

    c->SaveAs(Form("c_rcp_lowcent_sub_%s_%s_statonly.pdf", tag.c_str(), rs));
    delete c;
  }
  }  // end R loop

  fin->Close();
}
