// get_jer_fits_pp.cc
// Fits pp JER from fine-bin pT response histograms made by make_jer_hists_pp.cc.
// Output:
//   jer_fits_pp.root
//   plots_jer_pp/jer_mean_pp.pdf
//   plots_jer_pp/jer_pp_vs_pt_fit.pdf

#include <cmath>
#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

static const double kFitNSigma  = 1.5;
static const int    kFixedFitPtLo = 67;
static const double kFixedFitLo = 0.7;
static const double kFixedFitHi = 1.3;
static const int    kMinEntries = 20;
static const int    kNFineBins  = 51;  // 1 GeV bins: [19,20), ..., [69,70)
static const int    kFinePtLo   = 19;
static const double kJERFitLo   = 20.;
static const double kJERFitHi   = 70.;

static void setup_style_pp()
{
  gStyle->SetEndErrorSize(0);
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
}

static TCanvas* make_canvas_pp(const char* name, int w = 700, int h = 600)
{
  TCanvas* c = new TCanvas(name, name, w, h);
  c->SetLeftMargin(0.14);
  c->SetBottomMargin(0.13);
  c->SetTopMargin(0.06);
  c->SetRightMargin(0.05);
  c->SetTicks(1, 1);
  return c;
}

static bool fit_gaus_pp(TH1D* h,
                        double& mean, double& mean_err,
                        double& sigma, double& sigma_err,
                        const char* fname,
                        int ptlo)
{
  mean = mean_err = sigma = sigma_err = 0.;
  if (!h || h->GetEntries() < kMinEntries) return false;

  const int peakBin = h->GetMaximumBin();
  const double peak = h->GetBinCenter(peakBin);
  const double rms = h->GetRMS();
  if (rms <= 0.) return false;

  const double fit_lo = (ptlo >= kFixedFitPtLo) ? kFixedFitLo : peak - kFitNSigma * rms;
  const double fit_hi = (ptlo >= kFixedFitPtLo) ? kFixedFitHi : peak + kFitNSigma * rms;

  TF1* fit = new TF1(fname, "gaus", fit_lo, fit_hi);
  fit->SetParameters(h->GetMaximum(), peak, rms);
  if (h->Fit(fit, "RWLQ0") != 0) {
    delete fit;
    return false;
  }

  mean = fit->GetParameter(1);
  mean_err = fit->GetParError(1);
  sigma = std::abs(fit->GetParameter(2));
  sigma_err = fit->GetParError(2);
  return (mean > 0. && sigma > 0.);
}

static void draw_labels_pp(double x, double y)
{
  drawText("#bf{#it{sPHENIX}} Internal", x, y, kBlack, 20);
  drawText("pp #sqrt{#it{s}} = 200 GeV", x, y - 0.07, kBlack, 17);
  drawText("|v_{z}| < 60 cm", x, y - 0.14, kBlack, 16);
  drawText("|#eta_{jet}| < 0.7", x, y - 0.21, kBlack, 16);
  drawText("p_{T}^{jet,calib} > 19 GeV", x, y - 0.28, kBlack, 16);
}

static void get_jer_fits_pp_one(const char* infile,
                                TFile* fout,
                                const char* hist_prefix,
                                const char* suffix,
                                const char* label)
{
  setup_style_pp();
  gSystem->mkdir("plots_jer_pp", true);

  TFile* fin = TFile::Open(infile, "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open " << infile << std::endl;
    return;
  }

  TH1D* h[kNFineBins] = {};
  for (int ip = 0; ip < kNFineBins; ++ip) {
    h[ip] = static_cast<TH1D*>(fin->Get(Form("%s%d", hist_prefix, kFinePtLo + ip)));
    if (h[ip]) h[ip]->SetDirectory(nullptr);
  }
  fin->Close();

  TGraphErrors* gmean = new TGraphErrors();
  gmean->SetName(Form("g_mean_pp%s", suffix));
  gmean->SetTitle(";p_{T}^{truth} [GeV];#LTp_{T}^{reco,calib}/p_{T}^{truth}#GT");

  TGraphErrors* gjer = new TGraphErrors();
  gjer->SetName(Form("g_jer_pp%s", suffix));
  gjer->SetTitle(";p_{T}^{truth} [GeV];#sigma(p_{T}^{reco,calib}/p_{T}^{truth}) / #LTp_{T}^{reco,calib}/p_{T}^{truth}#GT");

  TTree* tfitbins = new TTree(Form("jer_pp%s_bin_fits", suffix), "Gaussian response fit results per truth pT bin");
  int ptlo = 0;
  double ptcenter = 0.;
  double mean = 0.;
  double mean_err = 0.;
  double sigma = 0.;
  double sigma_err = 0.;
  double jer = 0.;
  double jer_err = 0.;
  double entries = 0.;
  bool fit_ok = false;
  tfitbins->Branch("ptlo", &ptlo, "ptlo/I");
  tfitbins->Branch("ptcenter", &ptcenter, "ptcenter/D");
  tfitbins->Branch("mean", &mean, "mean/D");
  tfitbins->Branch("mean_err", &mean_err, "mean_err/D");
  tfitbins->Branch("sigma", &sigma, "sigma/D");
  tfitbins->Branch("sigma_err", &sigma_err, "sigma_err/D");
  tfitbins->Branch("jer", &jer, "jer/D");
  tfitbins->Branch("jer_err", &jer_err, "jer_err/D");
  tfitbins->Branch("entries", &entries, "entries/D");
  tfitbins->Branch("fit_ok", &fit_ok, "fit_ok/O");

  int np = 0;
  for (int ip = 0; ip < kNFineBins; ++ip) {
    ptlo = kFinePtLo + ip;
    ptcenter = ptlo + 0.5;
    mean = mean_err = sigma = sigma_err = jer = jer_err = 0.;
    entries = h[ip] ? h[ip]->GetEntries() : 0.;
    fit_ok = fit_gaus_pp(h[ip], mean, mean_err, sigma, sigma_err, Form("fgaus_pp%s_pt%d", suffix, ptlo), ptlo);

    if (fit_ok) {
      jer = sigma / mean;
      jer_err = jer * std::sqrt(std::pow(sigma_err / sigma, 2) + std::pow(mean_err / mean, 2));

      gmean->SetPoint(np, ptcenter, mean);
      gmean->SetPointError(np, 0.5, mean_err);
      gjer->SetPoint(np, ptcenter, jer);
      gjer->SetPointError(np, 0.5, jer_err);
      ++np;
    }
    tfitbins->Fill();
  }

  TF1* fjer = new TF1(Form("f_jer_pp%s", suffix), "sqrt([0]*[0]/(x*x) + [1]*[1]/x + [2]*[2])",
                      kJERFitLo, kJERFitHi);
  fjer->SetParNames("N", "S", "C");
  fjer->SetParameters(2.0, 0.8, 0.05);
  fjer->SetParLimits(0, 0, 1);
  fjer->SetParLimits(1, 0, 10);
  fjer->SetParLimits(2, 0, 1);

  bool jer_fit_ok = false;
  if (gjer->GetN() > 3) {
    gjer->Fit(fjer, "RQN");
    jer_fit_ok = true;
  }

  double par_N = fjer->GetParameter(0);
  double par_S = fjer->GetParameter(1);
  double par_C = fjer->GetParameter(2);
  double par_N_err = fjer->GetParError(0);
  double par_S_err = fjer->GetParError(1);
  double par_C_err = fjer->GetParError(2);
  double chi2 = fjer->GetChisquare();
  int ndf = fjer->GetNDF();

  TTree* tres = new TTree(Form("jer_pp%s_resolution_fit", suffix), "pp JER resolution-function fit results");
  tres->Branch("fit_ok", &jer_fit_ok, "fit_ok/O");
  tres->Branch("N", &par_N, "N/D");
  tres->Branch("S", &par_S, "S/D");
  tres->Branch("C", &par_C, "C/D");
  tres->Branch("N_err", &par_N_err, "N_err/D");
  tres->Branch("S_err", &par_S_err, "S_err/D");
  tres->Branch("C_err", &par_C_err, "C_err/D");
  tres->Branch("chi2", &chi2, "chi2/D");
  tres->Branch("ndf", &ndf, "ndf/I");
  tres->Fill();

  TCanvas* c = make_canvas_pp(Form("c_jer_pp%s_fit", suffix));
  TH1D* hframe = new TH1D(Form("hfr_jer_pp%s", suffix), "", 1, 19, 70);
  hframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
  hframe->GetYaxis()->SetTitle("#sigma(p_{T}^{reco,calib}/p_{T}^{truth}) / #LTp_{T}^{reco,calib}/p_{T}^{truth}#GT");
  hframe->GetXaxis()->SetTitleSize(0.048);
  hframe->GetYaxis()->SetTitleSize(0.048);
  hframe->GetXaxis()->CenterTitle();
  hframe->GetYaxis()->CenterTitle();
  hframe->GetXaxis()->SetTitleOffset(1.1);
  hframe->GetYaxis()->SetTitleOffset(1.4);
  hframe->GetYaxis()->SetRangeUser(0.0, 0.35);
  hframe->Draw("axis");

  gjer->SetMarkerStyle(20);
  gjer->SetMarkerSize(1.0);
  gjer->SetMarkerColor(kBlack);
  gjer->SetLineColor(kBlack);
  gjer->Draw("P same");

  fjer->SetLineColor(kRed + 1);
  fjer->SetLineWidth(2);
  if (jer_fit_ok) fjer->Draw("same");

  TLegend* leg = new TLegend(0.19, 0.62, 0.58, 0.87);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.027);
  if (jer_fit_ok) {
    leg->AddEntry(gjer, label, "p");
    leg->AddEntry(fjer,
      Form("Fit: #frac{%.2f}{p_{T}} #oplus #frac{%.2f}{#sqrt{p_{T}}} #oplus %.3f",
           par_S, par_N, par_C), "l");
  }
  leg->Draw();
  draw_labels_pp(0.62, 0.88);

  c->SaveAs(Form("plots_jer_pp/jer_pp%s_vs_pt_fit.pdf", suffix));

  TCanvas* cmean = make_canvas_pp(Form("c_mean_pp%s", suffix));
  TH1D* hframe_mean = new TH1D(Form("hfr_mean_pp%s", suffix), "", 1, 19, 70);
  hframe_mean->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
  hframe_mean->GetYaxis()->SetTitle("#LTp_{T}^{reco,calib} / p_{T}^{truth}#GT");
  hframe_mean->GetXaxis()->SetTitleSize(0.048);
  hframe_mean->GetYaxis()->SetTitleSize(0.048);
  hframe_mean->GetXaxis()->CenterTitle();
  hframe_mean->GetYaxis()->CenterTitle();
  hframe_mean->GetXaxis()->SetTitleOffset(1.1);
  hframe_mean->GetYaxis()->SetTitleOffset(1.4);
  hframe_mean->GetYaxis()->SetRangeUser(0.70, 1.30);
  hframe_mean->Draw("axis");
  dashedLine(19, 1.0, 70, 1.0, kGray + 1, 1);

  gmean->SetMarkerStyle(20);
  gmean->SetMarkerSize(1.0);
  gmean->SetMarkerColor(kBlack);
  gmean->SetLineColor(kBlack);
  gmean->Draw("P same");
  draw_labels_pp(0.62, 0.88);
  cmean->SaveAs(Form("plots_jer_pp/jer_mean_pp%s.pdf", suffix));

  fout->cd();
  gmean->Write();
  gjer->Write();
  fjer->Write();
  tfitbins->Write();
  tres->Write();
  cmean->Write(Form("c_mean_pp%s", suffix));
  c->Write(Form("c_jer_pp%s_fit", suffix));

  std::cout << "Saved " << Form("plots_jer_pp/jer_mean_pp%s.pdf", suffix) << std::endl;
  std::cout << "Saved " << Form("plots_jer_pp/jer_pp%s_vs_pt_fit.pdf", suffix) << std::endl;
}

void get_jer_fits_pp(const char* infile = "jer_hists_pp.root",
                     const char* outroot = "jer_fits_pp.root")
{
  TFile* fout = TFile::Open(outroot, "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Cannot create " << outroot << std::endl;
    return;
  }

  get_jer_fits_pp_one(infile,
                      fout,
                      "h_ptratio_fine_pp_pt",
                      "",
                      "pp no UE");
  get_jer_fits_pp_one(infile,
                      fout,
                      "h_ptratio_fine_pp_sub_pt",
                      "_sub",
                      "pp UE subtracted");

  fout->Close();
  std::cout << "Saved " << outroot << std::endl;

  gSystem->Exec("rm -f get_jer_fits_pp_cc.so get_jer_fits_pp_cc.d get_jer_fits_pp_cc_ACLiC_dict_rdict.pcm");
}
