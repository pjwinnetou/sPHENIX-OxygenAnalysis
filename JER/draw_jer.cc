
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"

const double kFitNSigma  = 1.5;
const int    kMinEntries = 20;

const double kRatioDist_YHeadroom = 300.;
const double kRatioDist_LegX1 = 0.16, kRatioDist_LegX2 = 0.46;
const double kRatioDist_LegY1 = 0.50, kRatioDist_LegY2 = 0.92;
const double kRatioDist_LabelX = 0.55, kRatioDist_LabelY = 0.92;
const double kRatioDist_CentDY = 0.30; 

const double kMean_YLo = 0.70, kMean_YHi = 1.30;
const double kMean_LegX1 = 0.16, kMean_LegX2 = 0.44;
const double kMean_LegY1 = 0.55, kMean_LegY2 = 0.88;
const double kMean_LabelX = 0.62, kMean_LabelY = 0.88;
const double kMean_CentDY = 0.28;

const double kJER_YLo = 0.0, kJER_YHi = 0.35;
const double kJER_LegX1 = 0.22, kJER_LegX2 = 0.52;
const double kJER_LegY1 = 0.60, kJER_LegY2 = 0.90;

const double kJER_LabelX = 0.69, kJER_LabelY = 0.88, kJER_LabelDY=0.065;
const double kJER_CentDY = 0.28;

const double kFitPad_TextX   = 0.55;
const double kFitPad_TextY   = 0.88;
const double kFitPad_TextDY  = 0.10;
const double kFitPad_LabelX  = 0.18;
const double kFitPad_LabelY  = 0.92;
const double kFitPad_CentDY  = 0.09;

const double kJERFit_Lo      = 20., kJERFit_Hi = 70.;
const double kJERFit_LabelX  = 0.16, kJERFit_LabelY = 0.85;
const double kJERFit_DY      = 0.08;
const double kJER_IndLabelX  = 0.63;

const double kFineBin_StatX   = 0.16, kFineBin_StatY   = 0.88;
const double kFineBin_StatDY  = 0.10;
const double kFineBin_LabelX  = 0.62, kFineBin_LabelY  = 0.88;
const double kFineBin_LabelDY = 0.08;
const double kFineBin_CentDY  = 0.26;


static const char* cent_label(int ic)
{
  if (ic == 0) return "0-100%";
  if (ic == 1) return "0-20%";
  if (ic == 2) return "20-40%";
  if (ic == 3) return "40-60%";
  if (ic == 4) return "60-80%";
  return "";
}

static const char* cent_hname(int ic)
{
  return (ic == 0) ? "all" : Form("cent%d", ic - 1);
}

static int cent_color(int ic)
{
  if (ic == 0) return kBlack;
  return color[ic - 1];
}

static void setup_style()
{
  gStyle->SetEndErrorSize(0);
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
}

static bool fit_gaus(TH1D* h, double& mean, double& mean_err, double& sigma, double& sigma_err,
                     const char* fname = "fgaus")
{
  mean = mean_err = sigma = sigma_err = 0.;
  if (!h || h->GetEntries() < kMinEntries) return false;
  const int    peakBin = h->GetMaximumBin();
  const double peak    = h->GetBinCenter(peakBin);
  const double rms     = h->GetRMS();
  TF1* fit = new TF1(fname, "gaus", peak - kFitNSigma * rms, peak + kFitNSigma * rms);
  fit->SetParameters(h->GetMaximum(), peak, rms);
  if (h->Fit(fit, "RWLQ0") != 0) { delete fit; return false; }
  mean      = fit->GetParameter(1);
  mean_err  = fit->GetParError(1);
  sigma     = std::abs(fit->GetParameter(2));
  sigma_err = fit->GetParError(2);
  return (sigma > 0.);
}

static void draw_labels(double x, double y)
{
  drawText("#bf{#it{sPHENIX}} Internal",        x, y,        kBlack, 20);
  drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", x, y - kJER_LabelDY, kBlack, 17);
  drawText("Pythia+Hijing",                   x, y - kJER_LabelDY*2, kBlack, 16);
  drawText("|v_{z}| < 60 cm",                   x, y - kJER_LabelDY*3, kBlack, 16);
  drawText("|#eta_{jet}| < 0.7",                x, y - kJER_LabelDY*4, kBlack, 16);
}

static TCanvas* make_canvas(const char* name, int w = 700, int h = 600)
{
  TCanvas* c = new TCanvas(name, name, w, h);
  c->SetLeftMargin(0.14);
  c->SetBottomMargin(0.13);
  c->SetTopMargin(0.06);
  c->SetRightMargin(0.05);
  c->SetTicks(1, 1);
  return c;
}

void draw_jer(const char* infile = "jer_hists.root")
{
  setup_style();

  TFile* fin = TFile::Open(infile, "READ");
  if (!fin || fin->IsZombie()) { std::cerr << "Cannot open " << infile << std::endl; return; }

  gSystem->mkdir("plots_jer", true);

  const int kNSel = nCentBins + 1;

  const int kNFineBins = 51;
  const int kFinePtLo  = 19;

  for (int r = 0; r < kNR; ++r) {
  const char* rs = kJetRSuffix[r];
  gSystem->mkdir(Form("plots_jer/%s", rs), true);

  TH1D* h[kNSel][10] = {};
  for (int ic = 0; ic < kNSel; ++ic)
    for (int ip = 0; ip < n_ptbinjet_truth; ++ip) {
      h[ic][ip] = static_cast<TH1D*>(fin->Get(Form("h_ptratio_%s_ptbin%d_%s", cent_hname(ic), ip, rs)));
      if (h[ic][ip]) h[ic][ip]->SetDirectory(nullptr);
    }

  TH1D* hf[kNSel][kNFineBins] = {};
  for (int ic = 0; ic < kNSel; ++ic)
    for (int ip = 0; ip < kNFineBins; ++ip) {
      hf[ic][ip] = static_cast<TH1D*>(fin->Get(Form("h_ptratio_fine_%s_pt%d_%s", cent_hname(ic), kFinePtLo + ip, rs)));
      if (hf[ic][ip]) hf[ic][ip]->SetDirectory(nullptr);
    }

  // Fit coarse bins
  double go_mean[kNSel][10], go_mean_err[kNSel][10];
  double go_sig[kNSel][10],  go_sig_err[kNSel][10];
  bool   go_ok[kNSel][10];
  for (int ic = 0; ic < kNSel; ++ic)
    for (int ip = 0; ip < n_ptbinjet_truth; ++ip)
      go_ok[ic][ip] = fit_gaus(h[ic][ip], go_mean[ic][ip], go_mean_err[ic][ip], go_sig[ic][ip], go_sig_err[ic][ip],
                               Form("fgo_%s_%d_%s", cent_hname(ic), ip, rs));

  //Fit fine bins
  double g_mean[kNSel][kNFineBins], g_mean_err[kNSel][kNFineBins];
  double g_sig[kNSel][kNFineBins],  g_sig_err[kNSel][kNFineBins];
  bool   g_ok[kNSel][kNFineBins];
  double pt_center[kNFineBins], pt_half[kNFineBins];
  for (int ip = 0; ip < kNFineBins; ++ip) {
    pt_center[ip] = kFinePtLo + ip + 0.5;
    pt_half[ip]   = 0.5;
  }
  for (int ic = 0; ic < kNSel; ++ic)
    for (int ip = 0; ip < kNFineBins; ++ip)
      g_ok[ic][ip] = fit_gaus(hf[ic][ip], g_mean[ic][ip], g_mean_err[ic][ip], g_sig[ic][ip], g_sig_err[ic][ip],
                               Form("fgf_%s_%d_%s", cent_hname(ic), ip, rs));

  const int kNColors = 10;
  int dist_colors[kNColors] = { kBlue+1, kAzure+7, kCyan+1, kGreen+2, kSpring+5,
                                 kYellow+2, kOrange+1, kRed, kMagenta+1, kViolet+2 };
  const int kGoodMarkers[5] = {20, 21, 33, 34, 29};


  //pp info
  TFile* fpp = TFile::Open("jer_fits_pp.root", "READ");
  TF1* f_pp_fit = static_cast<TF1*>(fpp->Get("f_jer_pp"));
  TF1* f_pp_fit_sub = static_cast<TF1*>(fpp->Get("f_jer_pp_sub"));
  f_pp_fit->SetLineColor(kGray+2); f_pp_fit->SetLineWidth(3); f_pp_fit->SetLineStyle(kDashed);
  f_pp_fit_sub->SetLineColor(kBlack); f_pp_fit_sub->SetLineWidth(3); f_pp_fit_sub->SetLineStyle(1);

  TGraphErrors *g_jer_pp= (TGraphErrors*) fpp->Get("g_jer_pp");
  TGraphErrors *g_jer_pp_sub = (TGraphErrors*) fpp->Get("g_jer_pp_sub");
  TGraphErrors *g_mean_pp= (TGraphErrors*) fpp->Get("g_mean_pp");
  TGraphErrors *g_mean_pp_sub= (TGraphErrors*) fpp->Get("g_mean_pp_sub");
  (void)f_pp_fit; (void)f_pp_fit_sub; (void)g_jer_pp; (void)g_jer_pp_sub; (void)g_mean_pp; (void)g_mean_pp_sub;

  //Ratio
  for (int ic = 0; ic < kNSel; ++ic) {
    TCanvas* c = make_canvas(Form("c_ratio_dist_%s_%s", cent_hname(ic), rs), 750, 620);
    c->SetLogy();

    TLegend* leg = new TLegend(kRatioDist_LegX1, kRatioDist_LegY1, kRatioDist_LegX2, kRatioDist_LegY2);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.030);

    TH1D* hn[10] = {};
    double ymax_overall = 0.;
    for (int ip = 0; ip < n_ptbinjet_truth; ++ip) {
      if (ptbinjet_truth[ip] < 19 || ptbinjet_truth[ip+1] > 60) continue;
      if (!h[ic][ip] || h[ic][ip]->GetEntries() < kMinEntries) continue;
      hn[ip] = static_cast<TH1D*>(h[ic][ip]->Clone(Form("hn_dist_%s_%d_%s", cent_hname(ic), ip, rs)));
      hn[ip]->SetDirectory(nullptr);
      const double integral = hn[ip]->Integral();
      if (integral > 0.) hn[ip]->Scale(1. / integral);
      ymax_overall = std::max(ymax_overall, hn[ip]->GetMaximum());
    }

    bool first = true;
    for (int ip = 0; ip < n_ptbinjet_truth; ++ip) {
      if (ptbinjet_truth[ip] < 19 || ptbinjet_truth[ip+1] > 60) continue;
      if (!hn[ip]) continue;
      hn[ip]->SetLineColor(dist_colors[ip % kNColors]);
      hn[ip]->SetLineWidth(2);
      hn[ip]->SetMarkerSize(0);
      if (first) {
        hn[ip]->GetXaxis()->SetTitle("p_{T}^{reco,calib} / p_{T}^{truth}");
        hn[ip]->GetYaxis()->SetTitle("(1/N) dN/d(p_{T}^{reco}/p_{T}^{truth})");
        hn[ip]->GetXaxis()->SetTitleSize(0.048); hn[ip]->GetYaxis()->SetTitleSize(0.045);
        hn[ip]->GetXaxis()->SetTitleOffset(1.1); hn[ip]->GetYaxis()->SetTitleOffset(1.4);
        hn[ip]->GetXaxis()->CenterTitle();       hn[ip]->GetYaxis()->CenterTitle();
        hn[ip]->GetYaxis()->SetRangeUser(1e-4, ymax_overall * kRatioDist_YHeadroom);
        hn[ip]->Draw("hist");
        first = false;
      } else {
        hn[ip]->Draw("hist same");
      }
      leg->AddEntry(hn[ip], Form("%.0f-%.0f GeV", ptbinjet_truth[ip], ptbinjet_truth[ip+1]), "l");

      if (go_ok[ic][ip] && h[ic][ip]->Integral() > 0.) {
        TF1* fgaus = h[ic][ip]->GetFunction(Form("fgo_%s_%d_%s", cent_hname(ic), ip, rs));
        if (fgaus) {
          TF1* fplot = static_cast<TF1*>(fgaus->Clone(Form("fplot_%s_%d_%s", cent_hname(ic), ip, rs)));
          fplot->SetParameter(0, fplot->GetParameter(0) / h[ic][ip]->Integral());
          fplot->SetLineColor(dist_colors[ip % kNColors]);
          fplot->SetLineWidth(2); fplot->SetLineStyle(2);
          fplot->Draw("same");
        }
      }
    }
    leg->Draw();
    draw_labels(kRatioDist_LabelX, kRatioDist_LabelY);
    drawText(cent_label(ic), kRatioDist_LabelX, kRatioDist_LabelY - kJER_LabelDY*5, kBlack, 17);
    c->SaveAs(Form("plots_jer/%s/jer_ratio_dist_%s.pdf", rs, cent_hname(ic)));
    delete c;
  }

  //Mean
  for (int ic = 0; ic < kNSel; ++ic) {
    TGraphErrors* gmean = new TGraphErrors();
    int np = 0;
    for (int ip = 0; ip < kNFineBins; ++ip) {
      if (!g_ok[ic][ip]) continue;
      gmean->SetPoint(np, pt_center[ip], g_mean[ic][ip]);
      gmean->SetPointError(np, pt_half[ip], g_mean_err[ic][ip]);
      ++np;
    }
    TCanvas* c = make_canvas(Form("c_mean_%s_%s", cent_hname(ic), rs));
    TH1D* hframe = new TH1D(Form("hfr_mean_%s_%s", cent_hname(ic), rs), "", 1, 19, 60);
    hframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hframe->GetYaxis()->SetTitle("#LTp_{T}^{reco,calib} / p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.048); hframe->GetYaxis()->SetTitleSize(0.048);
    hframe->GetXaxis()->CenterTitle();       hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1); hframe->GetYaxis()->SetTitleOffset(1.4);
    hframe->GetYaxis()->SetRangeUser(kMean_YLo, kMean_YHi);
    hframe->Draw("axis");
    dashedLine(19, 1.0, 60, 1.0, kGray+1, 1);
    gmean->SetMarkerStyle(20); gmean->SetMarkerSize(1.0);
    gmean->SetMarkerColor(kBlack); gmean->SetLineColor(kBlack);
    gmean->Draw("P same");
    draw_labels(kMean_LabelX, kMean_LabelY);
    drawText(cent_label(ic), kMean_LabelX, kMean_LabelY - kJER_LabelDY*5, kBlack, 17);
    c->SaveAs(Form("plots_jer/%s/jer_mean_%s.pdf", rs, cent_hname(ic)));
    delete c; delete gmean;
  }

  // Mean overlay
  {
    TCanvas* c = make_canvas(Form("c_mean_overlay_%s", rs));
    TH1D* hframe = new TH1D(Form("hfr_mean_ovl_%s", rs), "", 1, 19, 60);
    hframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hframe->GetYaxis()->SetTitle("#LTp_{T}^{reco,calib} / p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.048); hframe->GetYaxis()->SetTitleSize(0.048);
    hframe->GetXaxis()->CenterTitle();       hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1); hframe->GetYaxis()->SetTitleOffset(1.4);
    hframe->GetYaxis()->SetRangeUser(kMean_YLo, kMean_YHi);
    hframe->Draw("axis");
    dashedLine(19, 1.0, 60, 1.0, kGray+1, 1);
    TLegend* leg = new TLegend(kMean_LegX1, kMean_LegY1, kMean_LegX2, kMean_LegY2);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.034);
    for (int ic = 0; ic < kNSel; ++ic) {
      TGraphErrors* gmean = new TGraphErrors();
      int np = 0;
      for (int ip = 0; ip < kNFineBins; ++ip) {
        if (!g_ok[ic][ip]) continue;
        gmean->SetPoint(np, pt_center[ip], g_mean[ic][ip]);
        gmean->SetPointError(np, pt_half[ip], g_mean_err[ic][ip]);
        ++np;
      }
      gmean->SetMarkerStyle(kGoodMarkers[ic]); gmean->SetMarkerSize(1.0);
      gmean->SetMarkerColor(cent_color(ic));    gmean->SetLineColor(cent_color(ic));
      gmean->Draw("P same");
      leg->AddEntry(gmean, cent_label(ic), "p");
    }
    leg->Draw("same");
    g_mean_pp->SetFillColorAlpha(kAzure+5,0.8);
    g_mean_pp_sub->SetFillColorAlpha(kOrange+7,0.8);
    g_mean_pp->SetLineColor(kAzure+3);
    g_mean_pp_sub->SetLineColor(kOrange+9);
    g_mean_pp->SetLineWidth(2);
    g_mean_pp_sub->SetLineWidth(2);
    g_mean_pp->Draw("L3 same");
    g_mean_pp_sub->Draw("L3 same");
    
    TLegend *leg_pp = new TLegend(0.23,0.25,0.6,0.35);
    SetLegendStyle(leg_pp);
    leg_pp->AddEntry(g_mean_pp_sub, "pp MC UE subtracted","F");
    leg_pp->AddEntry(g_mean_pp, "pp MC UE unsubtracted","F");
    leg_pp->Draw("same");

    draw_labels(kMean_LabelX, kMean_LabelY);
    c->SaveAs(Form("plots_jer/%s/jer_mean_pp_overlay.pdf", rs));
    delete c;
  }

  // JER
  double jer_N[kNSel] = {}, jer_S[kNSel] = {}, jer_C[kNSel] = {};
  bool   jer_fit_ok[kNSel] = {};

  for (int ic = 0; ic < kNSel; ++ic) {
    TGraphErrors* gjer = new TGraphErrors();
    int np = 0;
    for (int ip = 0; ip < kNFineBins; ++ip) {
      if (!g_ok[ic][ip] || g_sig[ic][ip] <= 0. || g_mean[ic][ip] <= 0.) continue;
      const double jerval = g_sig[ic][ip] / g_mean[ic][ip];
      const double jerErr = jerval * std::sqrt(std::pow(g_sig_err[ic][ip] / g_sig[ic][ip], 2)
                                             + std::pow(g_mean_err[ic][ip] / g_mean[ic][ip], 2));
      gjer->SetPoint(np, pt_center[ip], jerval);
      gjer->SetPointError(np, pt_half[ip], jerErr);
      ++np;
    }
    TCanvas* c = make_canvas(Form("c_jer_%s_%s", cent_hname(ic), rs));
    TH1D* hframe = new TH1D(Form("hfr_jer_%s_%s", cent_hname(ic), rs), "", 1, 19, 60);
    hframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hframe->GetYaxis()->SetTitle("#sigma(p_{T}^{reco}/p_{T}^{truth}) / #LTp_{T}^{reco}/p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.048); hframe->GetYaxis()->SetTitleSize(0.048);
    hframe->GetXaxis()->CenterTitle();       hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1); hframe->GetYaxis()->SetTitleOffset(1.4);
    hframe->GetYaxis()->SetRangeUser(kJER_YLo, kJER_YHi);
    hframe->Draw("axis");
    gjer->SetMarkerStyle(20); gjer->SetMarkerSize(1.0);
    gjer->SetMarkerColor(kBlack); gjer->SetLineColor(kBlack);
    gjer->Draw("P same");
    if (gjer->GetN() > 3) {
      TF1* fres = new TF1(Form("fres_%s_%s", cent_hname(ic), rs),"sqrt([0]*[0]/(x*x) + [1]*[1]/x + [2]*[2])",kJERFit_Lo, kJERFit_Hi);
      fres->SetParameters(2.0, 0.8, 0.05);
      fres->SetParLimits(0, 0, 20); fres->SetParLimits(1, 0, 10); fres->SetParLimits(2, 0, 1);
      gjer->Fit(fres, "RQ");

      std::cout << std::endl;
      std::cout << "---------------------------Fit result------------------------------------" <<std::endl;
      std::cout << "for ic " << ic << std::endl;
      std::cout << "FitPar sqrt([0]*[0]/(x*x) + [1]*[1]/x + [2]*[2])  : " << fres->GetParameter(0) << " " << fres->GetParameter(1) << " " << fres->GetParameter(2 ) << std::endl;

      jer_N[ic] = fres->GetParameter(0);
      jer_S[ic] = fres->GetParameter(1);
      jer_C[ic] = fres->GetParameter(2);
      jer_fit_ok[ic] = true;
      fres->SetLineColor(kRed+1); fres->SetLineWidth(2);
      fres->Draw("same");
      TLegend* leg = new TLegend(0.14, 0.72, 0.55, 0.83);
      leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.034);
      leg->AddEntry(fres,Form("Fit: #frac{%.2f}{#sqrt{p_{T}}}#kern[-0.35]{ }#oplus#kern[-0.35]{ }#frac{%.2f}{p_{T}}#kern[-0.35]{ }#oplus#kern[-0.35]{ }%.3f",fres->GetParameter(1), fres->GetParameter(0), fres->GetParameter(2)), "l");
      leg->Draw();
    }
    drawText("#bf{#it{sPHENIX}} Internal",        kJER_IndLabelX, kJER_LabelY,        kBlack, 20);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", kJER_IndLabelX, kJER_LabelY - kJER_LabelDY, kBlack, 17);
    drawText("Pythia+Hijing",                   kJER_IndLabelX, kJER_LabelY - kJER_LabelDY*2, kBlack, 16);
    drawText("|v_{z}| < 60 cm",                   kJER_IndLabelX, kJER_LabelY - kJER_LabelDY*3, kBlack, 16);
    drawText("|#eta_{jet}| < 0.7",                kJER_IndLabelX, kJER_LabelY - kJER_LabelDY*4, kBlack, 16);
    drawText(cent_label(ic),                       kJER_IndLabelX, kJER_LabelY - kJER_LabelDY*5, kBlack, 17);
    c->SaveAs(Form("plots_jer/%s/jer_sigma_over_pt_%s.pdf", rs, cent_hname(ic)));
    delete c; delete gjer;
  }

  // JER overlay
  {
    TCanvas* c = make_canvas(Form("c_jer_overlay_%s", rs));
    TH1D* hframe = new TH1D(Form("hfr_jer_ovl_%s", rs), "", 1, 19, 60);
    hframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hframe->GetYaxis()->SetTitle("#sigma(p_{T}^{reco,calib}/p_{T}^{truth}) / #LTp_{T}^{reco,calib}/p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.048); hframe->GetYaxis()->SetTitleSize(0.048);
    hframe->GetXaxis()->CenterTitle();       hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1); hframe->GetYaxis()->SetTitleOffset(1.4);
    hframe->GetYaxis()->SetRangeUser(kJER_YLo, kJER_YHi);
    hframe->Draw("axis");
    TLegend* leg = new TLegend(kJER_LegX1, kJER_LegY1, kJER_LegX2, kJER_LegY2);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.034);
    for (int ic = 0; ic < kNSel; ++ic) {
      TGraphErrors* gjer = new TGraphErrors();
      int np = 0;
      for (int ip = 0; ip < kNFineBins; ++ip) {
        if (!g_ok[ic][ip] || g_sig[ic][ip] <= 0. || g_mean[ic][ip] <= 0.) continue;
        const double jerval = g_sig[ic][ip] / g_mean[ic][ip];
        const double jerErr = jerval * std::sqrt(std::pow(g_sig_err[ic][ip] / g_sig[ic][ip], 2) + std::pow(g_mean_err[ic][ip] / g_mean[ic][ip], 2));
        gjer->SetPoint(np, pt_center[ip], jerval);
        gjer->SetPointError(np, pt_half[ip], jerErr);
        ++np;
      }
      gjer->SetMarkerStyle(kGoodMarkers[ic]); gjer->SetMarkerSize(1.0);
      gjer->SetMarkerColor(cent_color(ic));    gjer->SetLineColor(cent_color(ic));
      gjer->Draw("P same");
      leg->AddEntry(gjer, cent_label(ic), "p");
    }
    leg->Draw("same");
    draw_labels(kJER_LabelX, kJER_LabelY);
    c->SaveAs(Form("plots_jer/%s/jer_sigma_over_pt_overlay.pdf", rs));
    delete c;
  }


  {
    TCanvas* c = make_canvas(Form("c_jer_overlay_pp_points_%s", rs));
    TH1D* hframe = new TH1D(Form("hfr_jer_ovl_pp_points_%s", rs), "", 1, 19, 60);
    hframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hframe->GetYaxis()->SetTitle("#sigma(p_{T}^{reco,calib}/p_{T}^{truth}) / #LTp_{T}^{reco,calib}/p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.048); hframe->GetYaxis()->SetTitleSize(0.048);
    hframe->GetXaxis()->CenterTitle();       hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1); hframe->GetYaxis()->SetTitleOffset(1.4);
    hframe->GetYaxis()->SetRangeUser(kJER_YLo, kJER_YHi);
    hframe->Draw("axis");
    TLegend* leg = new TLegend(kJER_LegX1, kJER_LegY1, kJER_LegX2, kJER_LegY2);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.034);
    for (int ic = 0; ic < kNSel; ++ic) {
      TGraphErrors* gjer = new TGraphErrors();
      int np = 0;
      for (int ip = 0; ip < kNFineBins; ++ip) {
        if (!g_ok[ic][ip] || g_sig[ic][ip] <= 0. || g_mean[ic][ip] <= 0.) continue;
        const double jerval = g_sig[ic][ip] / g_mean[ic][ip];
        const double jerErr = jerval * std::sqrt(std::pow(g_sig_err[ic][ip] / g_sig[ic][ip], 2) + std::pow(g_mean_err[ic][ip] / g_mean[ic][ip], 2));
        gjer->SetPoint(np, pt_center[ip], jerval);
        gjer->SetPointError(np, pt_half[ip], jerErr);
        ++np;
      }
      gjer->SetMarkerStyle(kGoodMarkers[ic]); gjer->SetMarkerSize(1.0);
      gjer->SetMarkerColor(cent_color(ic));    gjer->SetLineColor(cent_color(ic));
      gjer->Draw("P same");
      leg->AddEntry(gjer, cent_label(ic), "p");
    }
    g_jer_pp->SetFillColorAlpha(kAzure+5,0.8);
    g_jer_pp_sub->SetFillColorAlpha(kOrange+7,0.8);
    g_jer_pp->SetLineColor(kAzure+3);
    g_jer_pp_sub->SetLineColor(kOrange+9);
    g_jer_pp->SetLineWidth(2);
    g_jer_pp_sub->SetLineWidth(2);
    g_jer_pp->Draw("L3 same");
    g_jer_pp_sub->Draw("L3 same");
    leg->Draw("same");

    TLegend *leg_pp = new TLegend(0.23,0.25,0.6,0.35);
    SetLegendStyle(leg_pp);
    leg_pp->AddEntry(g_jer_pp_sub, "pp MC UE subtracted","F");
    leg_pp->AddEntry(g_jer_pp, "pp MC UE unsubtracted","F");
    leg_pp->Draw("same");
    draw_labels(kJER_LabelX, kJER_LabelY);
    c->SaveAs(Form("plots_jer/%s/jer_sigma_over_pt_pp_overlay.pdf", rs));
    delete c;
  }

  //JER fit curves overlay + pp reference curves
  {
    const int kFitOvl_colors[kNSel] = {kBlue, kRed, kGreen+1, kOrange+7, kMagenta+1};

    TCanvas* c = make_canvas(Form("c_jer_fits_pp_overlay_%s", rs));
    TH1D* hframe = new TH1D(Form("hfr_jer_fits_pp_%s", rs), "", 1, 19, 60);
    hframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hframe->GetYaxis()->SetTitle("#sigma(p_{T}^{reco,calib}/p_{T}^{truth}) / #LTp_{T}^{reco,calib}/p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.048); hframe->GetYaxis()->SetTitleSize(0.048);
    hframe->GetXaxis()->CenterTitle();       hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1); hframe->GetYaxis()->SetTitleOffset(1.4);
    hframe->GetYaxis()->SetRangeUser(kJER_YLo, kJER_YHi);
    hframe->Draw("axis");

    //centrality fit curves
    TLegend* leg_oo = new TLegend(0.32, 0.62, 0.56, 0.88);
    leg_oo->SetBorderSize(0); leg_oo->SetFillStyle(0); leg_oo->SetTextSize(0.032);

    for (int ic = 0; ic < kNSel; ++ic) {
      if (!jer_fit_ok[ic]) continue;
      TF1* f = new TF1(Form("fovl_%s_%s", cent_hname(ic), rs),
                       "sqrt([0]*[0]/(x*x) + [1]*[1]/x + [2]*[2])", 19., 60.);
      f->SetParameters(jer_N[ic], jer_S[ic], jer_C[ic]);
      f->SetLineColor(kFitOvl_colors[ic]); f->SetLineWidth(3);
      f->Draw("same");
      leg_oo->AddEntry(f, cent_label(ic), "l");
    }
    leg_oo->Draw();

    //pp reference curves
    TF1* f_imbal = new TF1(Form("f_pp_imbal_%s", rs),"sqrt([0]*[0]/(x*x) + [1]*[1]/x + [2]*[2])", 19., 60.);
    f_imbal->SetParameters(2.94, 0.59, 0.1252);
    f_imbal->SetLineColor(kBlack); f_imbal->SetLineWidth(3); f_imbal->SetLineStyle(7);

    TF1* f_bisec = new TF1(Form("f_pp_bisec_%s", rs),"sqrt([0]*[0]/(x*x) + [1]*[1]/x + [2]*[2])", 19., 60.);
    f_bisec->SetParameters(2.20, 0.63, 0.0869);
    f_bisec->SetLineColor(kGray+1); f_bisec->SetLineWidth(3); f_bisec->SetLineStyle(7);

    f_pp_fit_sub->Draw("same");
    f_pp_fit->Draw("same");

    TLegend* leg_pp = new TLegend(0.25, 0.23, 0.53, 0.42);
    leg_pp->SetBorderSize(0); leg_pp->SetFillStyle(0); leg_pp->SetTextSize(0.032);
    leg_pp->AddEntry(f_pp_fit_sub, "pp MC JER fit (UE subtracted)", "l");
    leg_pp->AddEntry(f_pp_fit, "pp MC JER fit (UE unsubtracted)", "l");
    leg_pp->Draw("same");

    draw_labels(kJER_LabelX, kJER_LabelY);
    c->SaveAs(Form("plots_jer/%s/jer_fits_pp_overlay.pdf", rs));
    delete c;
  }

  gSystem->mkdir(Form("plots_jer/%s/fits", rs), true);
  // Coarse bin
  std::vector<int> coarse_idx;
  for (int ip = 0; ip < n_ptbinjet_truth; ++ip)
    if (ptbinjet_truth[ip] >= 19 && ptbinjet_truth[ip + 1] <= 60)
      coarse_idx.push_back(ip);
  const int nCoarse = (int)coarse_idx.size();

  for (int ic = 0; ic < kNSel; ++ic) {
    TCanvas* c = new TCanvas(Form("c_fits_%s_%s", cent_hname(ic), rs), "",
                             380 * nCoarse, 380);
    c->Divide(nCoarse, 1, 0.0, 0.0);
    for (int ipad = 0; ipad < nCoarse; ++ipad) {
      const int ip = coarse_idx[ipad];
      c->cd(ipad + 1);
      gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.16);
      gPad->SetTopMargin(0.05);  gPad->SetRightMargin(0.04);
      gPad->SetTicks(1, 1);
      if (!h[ic][ip] || h[ic][ip]->GetEntries() < kMinEntries) continue;
      h[ic][ip]->SetLineColor(kBlack); h[ic][ip]->SetLineWidth(1); h[ic][ip]->SetMarkerSize(0);
      h[ic][ip]->GetXaxis()->SetTitle("p_{T}^{reco,calib} / p_{T}^{truth}");
      h[ic][ip]->GetYaxis()->SetTitle("Counts");
      h[ic][ip]->GetXaxis()->SetTitleSize(0.07); h[ic][ip]->GetYaxis()->SetTitleSize(0.07);
      h[ic][ip]->GetXaxis()->SetLabelSize(0.06);  h[ic][ip]->GetYaxis()->SetLabelSize(0.06);
      h[ic][ip]->GetXaxis()->SetTitleOffset(1.0); h[ic][ip]->GetYaxis()->SetTitleOffset(1.1);
      h[ic][ip]->GetXaxis()->CenterTitle(); h[ic][ip]->GetYaxis()->CenterTitle();
      h[ic][ip]->Draw("hist");
      TF1* fgo = h[ic][ip]->GetFunction(Form("fgo_%s_%d_%s", cent_hname(ic), ip, rs));
      if (go_ok[ic][ip] && fgo) {
        TF1* fplot = static_cast<TF1*>(fgo->Clone(Form("fcoarse_%s_%d_%s", cent_hname(ic), ip, rs)));
        fplot->SetLineColor(kRed + 1); fplot->SetLineWidth(2);
        fplot->Draw("same");
        drawText(Form("%.0f-%.0f GeV", ptbinjet_truth[ip], ptbinjet_truth[ip + 1]),
                 kFitPad_TextX, kFitPad_TextY, kBlack, 12);
        drawText(Form("#mu=%.3f#pm%.3f", go_mean[ic][ip], go_mean_err[ic][ip]),
                 kFitPad_TextX, kFitPad_TextY - kFitPad_TextDY, kBlack, 11);
        drawText(Form("#sigma=%.3f#pm%.3f", go_sig[ic][ip], go_sig_err[ic][ip]),
                 kFitPad_TextX, kFitPad_TextY - 2 * kFitPad_TextDY, kBlack, 11);
      } else {
        drawText(Form("%.0f-%.0f GeV", ptbinjet_truth[ip], ptbinjet_truth[ip + 1]),
                 kFitPad_TextX, kFitPad_TextY, kBlack, 12);
      }
      if (ipad == 0) {
        drawText("#bf{#it{sPHENIX}} Internal", kFitPad_LabelX, kFitPad_LabelY, kBlack, 11);
        drawText(cent_label(ic), kFitPad_LabelX, kFitPad_LabelY - kJER_LabelDY*5, kBlack, 10);
      }
    }
    c->SaveAs(Form("plots_jer/%s/fits/jer_fits_%s.pdf", rs, cent_hname(ic)));
    delete c;
  }

  if (r == 0) gSystem->Unlink("jer_lookup.root");
  for (int ic = 0; ic < kNSel; ++ic) {
    gSystem->mkdir(Form("plots_jer/%s/fits/finebinfit_%s", rs, cent_hname(ic)), true);
    const char* cmd = Form("root -l -b -q 'draw_jer_fine.cc(%d,%d)'", ic, r);
    std::cout << "Section 5: running subprocess for ic=" << ic << " (" << cent_hname(ic) << ") r=" << r << " (" << rs << ")" << std::endl;
    if (gSystem->Exec(cmd) != 0)
      std::cerr << "  WARNING: subprocess failed for ic=" << ic << " r=" << r << std::endl;
  }

  } // end for r
  fin->Close();

  std::cout << "Done...!!" << std::endl;
  gSystem->Exec("rm -f draw_jer_cc.so draw_jer_cc.d draw_jer_cc_ACLiC_dict_rdict.pcm");
  gSystem->Exec("rm -f draw_jer_fine_cc.so draw_jer_fine_cc.d draw_jer_fine_cc_ACLiC_dict_rdict.pcm");
}
