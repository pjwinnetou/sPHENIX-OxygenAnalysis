// draw_jer_fine.cc
// Helper macro called by draw_jer.cc section 5.
// Saves 51 individual fine-bin PDFs for one centrality.
// Run as: root -l -b -q 'draw_jer_fine.cc+(ic)'
// Reads jer_hists.root from the current directory.

#include <cmath>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

#include "../Headers/basicplotutils.h"

// ─── constants (must match draw_jer.cc) ──────────────────────────────────────
static const double kFitNSigma  = 1.5;
static const int    kMinEntries = 20;
static const int    kNFineBins  = 51;
static const int    kFinePtLo   = 19;
static const int    kNRatioBins = 120;
static const double kRatioLo    = 0.4;
static const double kRatioHi    = 1.6;

static const double kFineBin_StatX   = 0.20, kFineBin_StatY   = 0.87;
static const double kFineBin_StatDY  = 0.07, kFineBin_LabelDY = 0.07;
static const double kFineBin_LabelX  = 0.68, kFineBin_LabelY  = 0.88;

// ─── helpers ─────────────────────────────────────────────────────────────────
static const char* cent_hname(int ic)
{
  return (ic == 0) ? "all" : Form("cent%d", ic - 1);
}

static const char* cent_label(int ic)
{
  if (ic == 0) return "0-100%";
  if (ic == 1) return "0-20%";
  if (ic == 2) return "20-40%";
  if (ic == 3) return "40-60%";
  if (ic == 4) return "60-80%";
  return "";
}

static bool fit_gaus(TH1D* h,
                     double& mean, double& mean_err,
                     double& sigma, double& sigma_err,
                     const char* fname)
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

// ─── entry point ─────────────────────────────────────────────────────────────
void draw_jer_fine(int ic = 0)
{
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);

  const std::string scname = cent_hname(ic);  // copy out of Form() static buffer
  const char* cname = scname.c_str();

  TFile* fin = TFile::Open("jer_hists.root", "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "draw_jer_fine: cannot open jer_hists.root" << std::endl;
    return;
  }

  TH1D* hf[kNFineBins] = {};
  for (int ip = 0; ip < kNFineBins; ++ip) {
    hf[ip] = static_cast<TH1D*>(fin->Get(Form("h_ptratio_fine_%s_pt%d", cname, kFinePtLo + ip)));
    if (hf[ip]) hf[ip]->SetDirectory(nullptr);
  }
  fin->Close();

  // fit all bins first
  double g_mean[kNFineBins], g_mean_err[kNFineBins];
  double g_sig[kNFineBins],  g_sig_err[kNFineBins];
  bool   g_ok[kNFineBins];
  for (int ip = 0; ip < kNFineBins; ++ip)
    g_ok[ip] = fit_gaus(hf[ip], g_mean[ip], g_mean_err[ip], g_sig[ip], g_sig_err[ip],
                        Form("fgf_%s_%d", cname, ip));

  gSystem->mkdir(Form("plots_jer/fits/finebinfit_%s", cname), true);

  for (int ip = 0; ip < kNFineBins; ++ip) {
    if (!hf[ip] || hf[ip]->GetEntries() < kMinEntries) continue;
    const int ptlo = kFinePtLo + ip, pthi = ptlo + 1;

    TCanvas* c = new TCanvas(Form("c_finefit_%s_%d", cname, ip), "", 600, 500);
    c->SetLeftMargin(0.14);
    c->SetBottomMargin(0.13);
    c->SetTopMargin(0.06);
    c->SetRightMargin(0.05);
    c->SetTicks(1, 1);

    hf[ip]->SetLineColor(kBlack);
    hf[ip]->SetLineWidth(2);
    hf[ip]->SetMarkerSize(0);
    hf[ip]->GetXaxis()->SetTitle("p_{T}^{reco,calib} / p_{T}^{truth}");
    hf[ip]->GetYaxis()->SetTitle("Counts");
    hf[ip]->GetXaxis()->SetTitleSize(0.048);
    hf[ip]->GetYaxis()->SetTitleSize(0.048);
    hf[ip]->GetXaxis()->SetTitleOffset(1.1);
    hf[ip]->GetYaxis()->SetTitleOffset(1.4);
    hf[ip]->GetXaxis()->CenterTitle();
    hf[ip]->GetYaxis()->CenterTitle();
    hf[ip]->Draw("hist");

    if (g_ok[ip]) {
      TF1* fgaus = hf[ip]->GetFunction(Form("fgf_%s_%d", cname, ip));
      if (fgaus) {
        fgaus->SetLineColor(kRed + 1);
        fgaus->SetLineWidth(2);
        fgaus->Draw("same");
      }
    }

    drawText(Form("p_{T}^{truth}: %d-%d GeV", ptlo, pthi),kFineBin_StatX, kFineBin_StatY, kBlack, 16);
    if (g_ok[ip]) {
      drawText(Form("#mu = %.3f", g_mean[ip]),kFineBin_StatX, kFineBin_StatY - kFineBin_StatDY, kBlack, 15);
      drawText(Form("#sigma = %.3f", g_sig[ip]),kFineBin_StatX, kFineBin_StatY - 2 * kFineBin_StatDY, kBlack, 15);
    }

    drawText("#bf{#it{sPHENIX}} Internal",        kFineBin_LabelX, kFineBin_LabelY,        kBlack, 18);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", kFineBin_LabelX, kFineBin_LabelY - kFineBin_LabelDY, kBlack, 15);
    drawText("Pythia+Hijing",                   kFineBin_LabelX, kFineBin_LabelY - kFineBin_LabelDY*2, kBlack, 15);
    drawText("|v_{z}| < 60 cm",                   kFineBin_LabelX, kFineBin_LabelY - kFineBin_LabelDY*3, kBlack, 15);
    drawText("|#eta_{jet}| < 0.7",                kFineBin_LabelX, kFineBin_LabelY - kFineBin_LabelDY*4, kBlack, 15);
    drawText(cent_label(ic),                       kFineBin_LabelX, kFineBin_LabelY - kFineBin_LabelDY*5, kBlack, 15);

    c->SaveAs(Form("plots_jer/fits/finebinfit_%s/jer_finefit_%s_pt%d.pdf",cname, cname, ptlo));
    delete c;
  }

  // ── save σ_rel lookup TH1D ───────────────────────────────────────────────
  // σ_rel[ip] = g_sig[ip] / g_mean[ip]  (relative JER, dimensionless)
  // bin i corresponds to pt_truth in [kFinePtLo+i, kFinePtLo+i+1) GeV
  TH1D* h_jer_sigma_rel = new TH1D(
      Form("h_jer_sigma_rel_%s", cname),
      ";p_{T}^{truth} [GeV];#sigma_{rel} = #sigma / #mu",
      kNFineBins, kFinePtLo, kFinePtLo + kNFineBins);
  h_jer_sigma_rel->SetDirectory(nullptr);

  for (int ip = 0; ip < kNFineBins; ++ip) {
    if (!g_ok[ip] || g_mean[ip] <= 0.0) continue;
    const double sigma_rel     = g_sig[ip]     / g_mean[ip];
    const double sigma_rel_err = g_sig_err[ip] / g_mean[ip];
    h_jer_sigma_rel->SetBinContent(ip + 1, sigma_rel);
    h_jer_sigma_rel->SetBinError(ip + 1, sigma_rel_err);
  }

  // append to jer_lookup.root (one entry per centrality)
  TFile* flook = TFile::Open("jer_lookup.root", "UPDATE");
  if (flook && !flook->IsZombie()) {
    h_jer_sigma_rel->Write(h_jer_sigma_rel->GetName(), TObject::kOverwrite);
    flook->Close();
    std::cout << "draw_jer_fine: saved " << h_jer_sigma_rel->GetName()
              << " to jer_lookup.root" << std::endl;
  } else {
    std::cerr << "draw_jer_fine: could not open jer_lookup.root for writing" << std::endl;
  }

  std::cout << "draw_jer_fine: done ic=" << ic << " (" << cname << ")" << std::endl;

  // Remove ACLiC build artifacts
  gSystem->Exec("rm -f draw_jer_fine_cc.so draw_jer_fine_cc.d draw_jer_fine_cc_ACLiC_dict_rdict.pcm");
}
