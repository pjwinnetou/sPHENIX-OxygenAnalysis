// draw_jes.C
// Reads jes_hists.root, fits Gaussian (iterative ±1.5σ) in each uncalib reco-pT bin.
// Extracts JES (mean) and resolution (sigma/mean) vs p_T^{reco raw}.
// Outputs:
//   plots_jes/fits/jes_fit_ptN.pdf  — individual ratio distributions with fit
//   plots_jes/jes_mean.pdf          — <pTraw/pTtruth> vs pTraw  (JES)
//   plots_jes/jes_sigma.pdf         — sigma/mean vs pTraw       (effective JER in reco frame)
//   jes_fits.root                   — graphs + fit results

#include <cmath>
#include <iostream>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

static const int    kNJESBins   = 95;
static const int    kJESPtLo    = 5;
static const int    kMinEntries = 30;
static const double kFitNSigma  = 1.5;
// For high-pT bins with little stats, fix the fit window
static const int    kFixedWinPtLo = 65;
static const double kFixedWinLo   = 0.5;
static const double kFixedWinHi   = 1.3;

// -------------------------------------------------------------------------
// Iterative Gaussian fit: first pass on full range, second pass ±kFitNSigma*sigma
static bool fit_gaus(TH1D* h,
                     double& mean, double& mean_err,
                     double& sigma, double& sigma_err,
                     const char* fname,
                     int ptbin_lo)
{
  mean = mean_err = sigma = sigma_err = 0.;
  if (!h || h->GetEntries() < kMinEntries) return false;

  const int    peakBin = h->GetMaximumBin();
  const double peak    = h->GetBinCenter(peakBin);
  const double rms     = h->GetRMS();
  if (rms <= 0.) return false;

  double fit_lo, fit_hi;
  if (ptbin_lo >= kFixedWinPtLo) {
    fit_lo = kFixedWinLo;
    fit_hi = kFixedWinHi;
  } else {
    fit_lo = peak - kFitNSigma * rms;
    fit_hi = peak + kFitNSigma * rms;
  }

  // First pass
  TF1* f = new TF1(Form("%s_p1", fname), "gaus", fit_lo, fit_hi);
  f->SetParameters(h->GetMaximum(), peak, rms);
  if (h->Fit(f, "RWLQ0") != 0) { delete f; return false; }
  const double m1 = f->GetParameter(1);
  const double s1 = std::abs(f->GetParameter(2));
  delete f;

  if (s1 <= 0.) return false;

  // Second pass: tighten window around first result (unless fixed)
  if (ptbin_lo < kFixedWinPtLo) {
    fit_lo = m1 - kFitNSigma * s1;
    fit_hi = m1 + kFitNSigma * s1;
  }

  TF1* f2 = new TF1(fname, "gaus", fit_lo, fit_hi);
  f2->SetParameters(h->GetMaximum(), m1, s1);
  if (h->Fit(f2, "RWLQ0") != 0) { delete f2; return false; }

  mean      = f2->GetParameter(1);
  mean_err  = f2->GetParError(1);
  sigma     = std::abs(f2->GetParameter(2));
  sigma_err = f2->GetParError(2);

  // Leave f2 attached to h for drawing
  return (mean > 0. && sigma > 0.);
}

// -------------------------------------------------------------------------
static TCanvas* make_canvas(const char* name, int w = 700, int h = 600)
{
  TCanvas* c = new TCanvas(name, name, w, h);
  c->SetLeftMargin(0.14);
  c->SetBottomMargin(0.13);
  c->SetTopMargin(0.06);
  c->SetRightMargin(0.06);
  c->SetTicks(1, 1);
  return c;
}

// -------------------------------------------------------------------------
void draw_jes(const char* infile  = "jes_hists.root",
              const char* outroot = "jes_fits.root")
{
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetEndErrorSize(0);

  gSystem->mkdir("plots_jes",      kTRUE);
  gSystem->mkdir("plots_jes/fits", kTRUE);

  TFile* fin = TFile::Open(infile, "READ");
  if (!fin || fin->IsZombie()) { std::cerr << "Cannot open " << infile << "\n"; return; }

  TH1D* h60    [kNJESBins] = {};  // reco-pt bins, |vz| < 60
  TH1D* h100   [kNJESBins] = {};  // reco-pt bins, |vz| < 100
  TH1D* hnovtx [kNJESBins] = {};  // reco-pt bins, no reconstructed vertex (vz < -990)
  TH1D* ht60   [kNJESBins] = {};  // truth-pt bins, |vz| < 60
  TH1D* ht100  [kNJESBins] = {};  // truth-pt bins, |vz| < 100
  for (int ip = 0; ip < kNJESBins; ++ip) {
    h60   [ip] = static_cast<TH1D*>(fin->Get(Form("h_jes_pt%d",             kJESPtLo + ip)));
    h100  [ip] = static_cast<TH1D*>(fin->Get(Form("h_jes_vz100_pt%d",       kJESPtLo + ip)));
    hnovtx[ip] = static_cast<TH1D*>(fin->Get(Form("h_jes_novtx_pt%d",       kJESPtLo + ip)));
    ht60  [ip] = static_cast<TH1D*>(fin->Get(Form("h_jes_truth_pt%d",       kJESPtLo + ip)));
    ht100 [ip] = static_cast<TH1D*>(fin->Get(Form("h_jes_truth_vz100_pt%d", kJESPtLo + ip)));
    if (h60   [ip]) h60   [ip]->SetDirectory(nullptr);
    if (h100  [ip]) h100  [ip]->SetDirectory(nullptr);
    if (hnovtx[ip]) hnovtx[ip]->SetDirectory(nullptr);
    if (ht60  [ip]) ht60  [ip]->SetDirectory(nullptr);
    if (ht100 [ip]) ht100 [ip]->SetDirectory(nullptr);
  }
  fin->Close();

  // Alias: existing fit loop uses h[] -> point to vz60 set
  TH1D** h = h60;

  // Output graphs
  TGraphErrors* gmean  = new TGraphErrors();
  gmean->SetName("g_jes_mean");
  gmean->SetTitle(";p_{T}^{reco raw} [GeV];"
                  "#LTp_{T}^{reco raw} / p_{T}^{truth}#GT");

  TGraphErrors* gsigma = new TGraphErrors();
  gsigma->SetName("g_jes_sigma");
  gsigma->SetTitle(";p_{T}^{reco raw} [GeV];"
                   "#sigma / #LTp_{T}^{reco raw} / p_{T}^{truth}#GT");

  // TTree for per-bin fit results
  TTree* tres = new TTree("jes_bin_fits", "Gaussian fit results per reco-pT bin");
  int    t_ptlo    = 0;
  double t_ptcen   = 0.;
  double t_mean    = 0., t_mean_err = 0.;
  double t_sigma   = 0., t_sigma_err = 0.;
  double t_relres  = 0., t_relres_err = 0.;
  double t_entries = 0.;
  bool   t_fitok   = false;
  tres->Branch("ptlo",     &t_ptlo,     "ptlo/I");
  tres->Branch("ptcen",    &t_ptcen,    "ptcen/D");
  tres->Branch("mean",     &t_mean,     "mean/D");
  tres->Branch("mean_err", &t_mean_err, "mean_err/D");
  tres->Branch("sigma",    &t_sigma,    "sigma/D");
  tres->Branch("sigma_err",&t_sigma_err,"sigma_err/D");
  tres->Branch("relres",   &t_relres,   "relres/D");
  tres->Branch("relres_err",&t_relres_err,"relres_err/D");
  tres->Branch("entries",  &t_entries,  "entries/D");
  tres->Branch("fit_ok",   &t_fitok,    "fit_ok/O");

  int np = 0;

  for (int ip = 0; ip < kNJESBins; ++ip) {
    t_ptlo    = kJESPtLo + ip;
    t_ptcen   = t_ptlo + 0.5;
    t_mean = t_mean_err = t_sigma = t_sigma_err = t_relres = t_relres_err = 0.;
    t_entries = h[ip] ? h[ip]->GetEntries() : 0.;
    t_fitok   = false;

    t_fitok = fit_gaus(h[ip], t_mean, t_mean_err, t_sigma, t_sigma_err,
                       Form("fgaus_pt%d", t_ptlo), t_ptlo);

    if (t_fitok) {
      t_relres     = t_sigma / t_mean;
      t_relres_err = t_relres * std::sqrt(std::pow(t_sigma_err / t_sigma, 2)
                                        + std::pow(t_mean_err  / t_mean,  2));
      gmean ->SetPoint(np, t_ptcen, t_mean);
      gmean ->SetPointError(np, 0.5, t_mean_err);
      gsigma->SetPoint(np, t_ptcen, t_relres);
      gsigma->SetPointError(np, 0.5, t_relres_err);
      ++np;
    }
    tres->Fill();

    // --- per-bin fit plot ---
    if (!h[ip] || h[ip]->GetEntries() < kMinEntries) continue;

    TCanvas* cb = make_canvas(Form("c_jes_pt%d", t_ptlo));
    h[ip]->SetLineColor(kBlue + 1);
    h[ip]->SetLineWidth(2);
    h[ip]->SetFillStyle(0);
    h[ip]->SetMarkerSize(0);
    h[ip]->GetXaxis()->SetTitle("p_{T}^{reco raw} / p_{T}^{truth}");
    h[ip]->GetXaxis()->SetTitleOffset(1.1);
    h[ip]->GetXaxis()->CenterTitle();
    h[ip]->GetYaxis()->SetTitle("Counts");
    h[ip]->GetYaxis()->CenterTitle();
    const double ymax = h[ip]->GetMaximum() * 1.45;
    h[ip]->SetMaximum(ymax);
    h[ip]->SetMinimum(0.0);
    h[ip]->Draw("HIST");

    // Draw the fit function if fit succeeded
    if (t_fitok) {
      TF1* fdrawn = h[ip]->GetFunction(Form("fgaus_pt%d", t_ptlo));
      if (fdrawn) {
        fdrawn->SetLineColor(kRed + 1);
        fdrawn->SetLineWidth(2);
        fdrawn->Draw("same");
      }
    }

    double lx = 0.25, ly = 0.85, ldy = 0.062;
    int il = 0;
    drawText("#it{#bf{sPHENIX}} Internal",      lx, ly - il*ldy, 1, 18); ++il;
    drawText("p+p #sqrt{s} = 200 GeV",           lx, ly - il*ldy, 1, 17); ++il;
    drawText("|#eta^{jet}| < 1.1, |v_{z}| < 60 cm",               lx, ly - il*ldy, 1, 16); ++il;
    drawText(Form("p_{T}^{raw} [%d,%d) GeV", t_ptlo, t_ptlo + 1), lx, ly - il*ldy, 1, 16); ++il;
    if (t_fitok) {
      drawText(Form("#mu = %.3f #pm %.3f", t_mean,  t_mean_err),lx, ly - il*ldy, 1, 15); ++il;
      drawText(Form("#sigma = %.3f #pm %.3f", t_sigma, t_sigma_err),
                                                  lx, ly - il*ldy, 1, 15); ++il;
    }
    drawText(Form("hist mean = %.3f #pm %.3f", h[ip]->GetMean(), h[ip]->GetMeanError()),
                                                lx, ly - il*ldy, 1, 15); ++il;

    cb->SaveAs(Form("plots_jes/fits/jes_fit_pt%d.pdf", t_ptlo));
    delete cb;
  }
  std::cout << "draw_jes: " << np << " bins with successful fits\n";

  // -------------------------------------------------------------------------
  // Summary: JES mean vs pTraw
  {
    TCanvas* c = make_canvas("c_jes_mean");

    TH1D* hframe = new TH1D("hfr_jes_mean", "", 1, kJESPtLo, kJESPtLo + kNJESBins);
    hframe->GetXaxis()->SetTitle("p_{T}^{reco raw} [GeV]");
    hframe->GetYaxis()->SetTitle("#LTp_{T}^{reco raw} / p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.048);
    hframe->GetYaxis()->SetTitleSize(0.048);
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1);
    hframe->GetYaxis()->SetTitleOffset(1.4);
    hframe->GetYaxis()->SetRangeUser(0.50, 1.20);
    hframe->Draw("axis");

    // Reference line at 1
    TLine* l1 = new TLine(kJESPtLo, 1.0, kJESPtLo + kNJESBins, 1.0);
    l1->SetLineColor(kGray + 1);
    l1->SetLineStyle(2);
    l1->Draw();

    gmean->SetMarkerStyle(20);
    gmean->SetMarkerSize(0.8);
    gmean->SetMarkerColor(kBlue + 1);
    gmean->SetLineColor(kBlue + 1);
    gmean->Draw("P same");

    double lx = 0.18, ly = 0.84, ldy = 0.062;
    int il = 0;
    drawText("#it{#bf{sPHENIX}} Internal", lx, ly - il*ldy, 1, 20); ++il;
    drawText("p+p #sqrt{s} = 200 GeV",     lx, ly - il*ldy, 1, 20); ++il;
    drawText("|#eta^{jet}| < 1.1",          lx, ly - il*ldy, 1, 18); ++il;
    drawText("anti-k_{T} R=0.4",            lx, ly - il*ldy, 1, 18); ++il;
    il = 0; lx += 0.27;
    drawText("|v_{z}| < 60 cm",             lx, ly - il*ldy, 1, 18); ++il;
    drawText("#Delta#phi < 0.3 matching",      lx, ly - il*ldy, 1, 18); ++il;

    c->SaveAs("plots_jes/jes_mean.pdf");
    std::cout << "draw_jes: done -> plots_jes/jes_mean.pdf\n";
    delete c;
  }

  // -------------------------------------------------------------------------
  // Summary: sigma/mean vs pTraw
  {
    TCanvas* c = make_canvas("c_jes_sigma");

    TH1D* hframe = new TH1D("hfr_jes_sigma", "", 1, kJESPtLo, kJESPtLo + kNJESBins);
    hframe->GetXaxis()->SetTitle("p_{T}^{reco raw} [GeV]");
    hframe->GetYaxis()->SetTitle("#sigma(p_{T}^{reco raw}/p_{T}^{truth}) / "
                                 "#LTp_{T}^{reco raw}/p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.043);
    hframe->GetYaxis()->SetTitleSize(0.040);
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1);
    hframe->GetYaxis()->SetTitleOffset(1.55);
    hframe->GetYaxis()->SetRangeUser(0.0, 0.40);
    hframe->Draw("axis");

    gsigma->SetMarkerStyle(20);
    gsigma->SetMarkerSize(0.8);
    gsigma->SetMarkerColor(kRed + 1);
    gsigma->SetLineColor(kRed + 1);
    gsigma->Draw("P same");

    double lx = 0.18, ly = 0.84, ldy = 0.062;
    int il = 0;
    drawText("#it{#bf{sPHENIX}} Internal", lx, ly - il*ldy, 1, 20); ++il;
    drawText("p+p #sqrt{s} = 200 GeV",     lx, ly - il*ldy, 1, 20); ++il;
    drawText("|#eta^{jet}| < 1.1",          lx, ly - il*ldy, 1, 18); ++il;
    drawText("anti-k_{T} R=0.4",            lx, ly - il*ldy, 1, 18); ++il;
    il = 0; lx += 0.27;
    drawText("|v_{z}| < 60 cm",             lx, ly - il*ldy, 1, 18); ++il;
    drawText("#Delta#phi < 0.3 matching",      lx, ly - il*ldy, 1, 18); ++il;

    c->SaveAs("plots_jes/jes_sigma.pdf");
    std::cout << "draw_jes: done -> plots_jes/jes_sigma.pdf\n";
    delete c;
  }

  // -------------------------------------------------------------------------
  // Truth-binned Gaussian fits: ht60 -> jes_mean_truth.pdf, jes_sigma_truth.pdf
  TGraphErrors* gtmean  = new TGraphErrors();
  gtmean->SetName("g_jes_mean_truth");
  gtmean->SetTitle(";p_{T}^{truth} [GeV];"
                   "#LTp_{T}^{reco raw} / p_{T}^{truth}#GT");

  TGraphErrors* gtsigma = new TGraphErrors();
  gtsigma->SetName("g_jes_sigma_truth");
  gtsigma->SetTitle(";p_{T}^{truth} [GeV];"
                    "#sigma / #LTp_{T}^{reco raw} / p_{T}^{truth}#GT");

  TTree* trest = new TTree("jes_bin_fits_truth", "Gaussian fit results per truth-pT bin");
  int    tt_ptlo    = 0;
  double tt_ptcen   = 0.;
  double tt_mean    = 0., tt_mean_err = 0.;
  double tt_sigma   = 0., tt_sigma_err = 0.;
  double tt_relres  = 0., tt_relres_err = 0.;
  double tt_entries = 0.;
  bool   tt_fitok   = false;
  trest->Branch("ptlo",      &tt_ptlo,      "ptlo/I");
  trest->Branch("ptcen",     &tt_ptcen,     "ptcen/D");
  trest->Branch("mean",      &tt_mean,      "mean/D");
  trest->Branch("mean_err",  &tt_mean_err,  "mean_err/D");
  trest->Branch("sigma",     &tt_sigma,     "sigma/D");
  trest->Branch("sigma_err", &tt_sigma_err, "sigma_err/D");
  trest->Branch("relres",    &tt_relres,    "relres/D");
  trest->Branch("relres_err",&tt_relres_err,"relres_err/D");
  trest->Branch("entries",   &tt_entries,   "entries/D");
  trest->Branch("fit_ok",    &tt_fitok,     "fit_ok/O");

  int npt = 0;
  for (int ip = 0; ip < kNJESBins; ++ip) {
    tt_ptlo    = kJESPtLo + ip;
    tt_ptcen   = tt_ptlo + 0.5;
    tt_mean = tt_mean_err = tt_sigma = tt_sigma_err = tt_relres = tt_relres_err = 0.;
    tt_entries = ht60[ip] ? ht60[ip]->GetEntries() : 0.;
    tt_fitok   = false;

    tt_fitok = fit_gaus(ht60[ip], tt_mean, tt_mean_err, tt_sigma, tt_sigma_err,
                        Form("fgaus_truth_pt%d", tt_ptlo), tt_ptlo);

    if (tt_fitok) {
      tt_relres     = tt_sigma / tt_mean;
      tt_relres_err = tt_relres * std::sqrt(std::pow(tt_sigma_err / tt_sigma, 2)
                                          + std::pow(tt_mean_err  / tt_mean,  2));
      gtmean ->SetPoint(npt, tt_ptcen, tt_mean);
      gtmean ->SetPointError(npt, 0.5, tt_mean_err);
      gtsigma->SetPoint(npt, tt_ptcen, tt_relres);
      gtsigma->SetPointError(npt, 0.5, tt_relres_err);
      ++npt;
    }
    trest->Fill();

    if (!ht60[ip] || ht60[ip]->GetEntries() < kMinEntries) continue;

    TCanvas* cb = make_canvas(Form("c_jes_truth_pt%d", tt_ptlo));
    ht60[ip]->SetLineColor(kBlue + 1);
    ht60[ip]->SetLineWidth(2);
    ht60[ip]->SetFillStyle(0);
    ht60[ip]->SetMarkerSize(0);
    ht60[ip]->GetXaxis()->SetTitle("p_{T}^{reco raw} / p_{T}^{truth}");
    ht60[ip]->GetXaxis()->SetTitleOffset(1.1);
    ht60[ip]->GetXaxis()->CenterTitle();
    ht60[ip]->GetYaxis()->SetTitle("Counts");
    ht60[ip]->GetYaxis()->CenterTitle();
    const double tymax = ht60[ip]->GetMaximum() * 1.45;
    ht60[ip]->SetMaximum(tymax);
    ht60[ip]->SetMinimum(0.0);
    ht60[ip]->Draw("HIST");

    if (tt_fitok) {
      TF1* fdrawn = ht60[ip]->GetFunction(Form("fgaus_truth_pt%d", tt_ptlo));
      if (fdrawn) {
        fdrawn->SetLineColor(kRed + 1);
        fdrawn->SetLineWidth(2);
        fdrawn->Draw("same");
      }
    }

    double lxt = 0.60, lyt = 0.85, ldyt = 0.062;
    int ilt = 0;
    drawText("#it{#bf{sPHENIX}} Internal",        lxt, lyt - ilt*ldyt, 1, 18); ++ilt;
    drawText("p+p #sqrt{s} = 200 GeV",             lxt, lyt - ilt*ldyt, 1, 17); ++ilt;
    drawText("|#eta^{jet}| < 1.1, |v_{z}| < 60 cm",                 lxt, lyt - ilt*ldyt, 1, 16); ++ilt;
    drawText(Form("p_{T}^{truth} [%d,%d) GeV", tt_ptlo, tt_ptlo + 1),lxt, lyt - ilt*ldyt, 1, 16); ++ilt;
    if (tt_fitok) {
      drawText(Form("#mu = %.3f #pm %.3f", tt_mean,  tt_mean_err),
                                                    lxt, lyt - ilt*ldyt, 1, 15); ++ilt;
      drawText(Form("#sigma = %.3f #pm %.3f", tt_sigma, tt_sigma_err),
                                                    lxt, lyt - ilt*ldyt, 1, 15); ++ilt;
    }
    drawText(Form("hist mean = %.3f #pm %.3f", ht60[ip]->GetMean(), ht60[ip]->GetMeanError()),
                                                lxt, lyt - ilt*ldyt, 1, 15); ++ilt;

    cb->SaveAs(Form("plots_jes/fits/jes_fit_truth_pt%d.pdf", tt_ptlo));
    delete cb;
  }
  std::cout << "draw_jes: " << npt << " truth bins with successful fits\n";

  // -- Summary: JES mean vs pTtruth (fit) --
  {
    TCanvas* c = make_canvas("c_jes_mean_truth");
    TH1D* hframe = new TH1D("hfr_jes_mean_truth", "", 1, kJESPtLo, kJESPtLo + kNJESBins);
    hframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hframe->GetYaxis()->SetTitle("#LTp_{T}^{reco raw} / p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.048);
    hframe->GetYaxis()->SetTitleSize(0.048);
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1);
    hframe->GetYaxis()->SetTitleOffset(1.4);
    hframe->GetYaxis()->SetRangeUser(0.50, 1.20);
    hframe->Draw("axis");

    TLine* l1t = new TLine(kJESPtLo, 1.0, kJESPtLo + kNJESBins, 1.0);
    l1t->SetLineColor(kGray + 1);
    l1t->SetLineStyle(2);
    l1t->Draw();

    gtmean->SetMarkerStyle(20);
    gtmean->SetMarkerSize(0.8);
    gtmean->SetMarkerColor(kBlue + 1);
    gtmean->SetLineColor(kBlue + 1);
    gtmean->Draw("P same");

    double lx = 0.18, ly = 0.84, ldy = 0.062;
    int il = 0;
    drawText("#it{#bf{sPHENIX}} Internal", lx, ly - il*ldy, 1, 20); ++il;
    drawText("p+p #sqrt{s} = 200 GeV",     lx, ly - il*ldy, 1, 20); ++il;
    drawText("|#eta^{jet}| < 1.1",          lx, ly - il*ldy, 1, 18); ++il;
    drawText("anti-k_{T} R=0.4",            lx, ly - il*ldy, 1, 18); ++il;
    il = 0; lx += 0.27;
    drawText("|v_{z}| < 60 cm",             lx, ly - il*ldy, 1, 18); ++il;
    drawText("#Delta#phi < 0.3 matching",      lx, ly - il*ldy, 1, 18); ++il;

    c->SaveAs("plots_jes/jes_mean_truth.pdf");
    std::cout << "draw_jes: done -> plots_jes/jes_mean_truth.pdf\n";
    delete c;
  }

  // -- Summary: sigma/mean vs pTtruth (fit) --
  {
    TCanvas* c = make_canvas("c_jes_sigma_truth");
    TH1D* hframe = new TH1D("hfr_jes_sigma_truth", "", 1, kJESPtLo, kJESPtLo + kNJESBins);
    hframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hframe->GetYaxis()->SetTitle("#sigma(p_{T}^{reco raw}/p_{T}^{truth}) / "
                                 "#LTp_{T}^{reco raw}/p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.043);
    hframe->GetYaxis()->SetTitleSize(0.040);
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1);
    hframe->GetYaxis()->SetTitleOffset(1.55);
    hframe->GetYaxis()->SetRangeUser(0.0, 0.40);
    hframe->Draw("axis");

    gtsigma->SetMarkerStyle(20);
    gtsigma->SetMarkerSize(0.8);
    gtsigma->SetMarkerColor(kRed + 1);
    gtsigma->SetLineColor(kRed + 1);
    gtsigma->Draw("P same");

    double lx = 0.18, ly = 0.84, ldy = 0.062;
    int il = 0;
    drawText("#it{#bf{sPHENIX}} Internal", lx, ly - il*ldy, 1, 20); ++il;
    drawText("p+p #sqrt{s} = 200 GeV",     lx, ly - il*ldy, 1, 20); ++il;
    drawText("|#eta^{jet}| < 1.1",          lx, ly - il*ldy, 1, 18); ++il;
    drawText("anti-k_{T} R=0.4",            lx, ly - il*ldy, 1, 18); ++il;
    il = 0; lx += 0.27;
    drawText("|v_{z}| < 60 cm",             lx, ly - il*ldy, 1, 18); ++il;
    drawText("#Delta#phi < 0.3 matching",      lx, ly - il*ldy, 1, 18); ++il;

    c->SaveAs("plots_jes/jes_sigma_truth.pdf");
    std::cout << "draw_jes: done -> plots_jes/jes_sigma_truth.pdf\n";
    delete c;
  }

  // -------------------------------------------------------------------------
  // Histogram-mean graphs: no fitting, just h->GetMean()
  // Reco-pt binned
  TGraphErrors* ghmean60  = new TGraphErrors();
  ghmean60->SetName("g_jes_histmean_vz60");
  ghmean60->SetTitle(";p_{T}^{reco raw} [GeV];"
                     "#LTp_{T}^{reco raw} / p_{T}^{truth}#GT (hist. mean)");

  TGraphErrors* ghmean100 = new TGraphErrors();
  ghmean100->SetName("g_jes_histmean_vz100");
  ghmean100->SetTitle(";p_{T}^{reco raw} [GeV];"
                      "#LTp_{T}^{reco raw} / p_{T}^{truth}#GT (hist. mean)");

  TGraphErrors* ghmean_novtx = new TGraphErrors();
  ghmean_novtx->SetName("g_jes_histmean_novtx");
  ghmean_novtx->SetTitle(";p_{T}^{reco raw} [GeV];"
                         "#LTp_{T}^{reco raw} / p_{T}^{truth}#GT (hist. mean)");

  // Truth-pt binned
  TGraphErrors* ghtmean60  = new TGraphErrors();
  ghtmean60->SetName("g_jes_histmean_truth_vz60");
  ghtmean60->SetTitle(";p_{T}^{truth} [GeV];"
                      "#LTp_{T}^{reco raw} / p_{T}^{truth}#GT (hist. mean)");

  TGraphErrors* ghtmean100 = new TGraphErrors();
  ghtmean100->SetName("g_jes_histmean_truth_vz100");
  ghtmean100->SetTitle(";p_{T}^{truth} [GeV];"
                       "#LTp_{T}^{reco raw} / p_{T}^{truth}#GT (hist. mean)");

  for (int ip = 0; ip < kNJESBins; ++ip) {
    const double ptcen = kJESPtLo + ip + 0.5;
    if (h60[ip] && h60[ip]->GetEntries() >= kMinEntries) {
      const int n = ghmean60->GetN();
      ghmean60->SetPoint(n, ptcen, h60[ip]->GetMean());
      ghmean60->SetPointError(n, 0.5, h60[ip]->GetMeanError());
    }
    if (h100[ip] && h100[ip]->GetEntries() >= kMinEntries) {
      const int n = ghmean100->GetN();
      ghmean100->SetPoint(n, ptcen, h100[ip]->GetMean());
      ghmean100->SetPointError(n, 0.5, h100[ip]->GetMeanError());
    }
    if (hnovtx[ip] && hnovtx[ip]->GetEntries() >= kMinEntries) {
      const int n = ghmean_novtx->GetN();
      ghmean_novtx->SetPoint(n, ptcen, hnovtx[ip]->GetMean());
      ghmean_novtx->SetPointError(n, 0.5, hnovtx[ip]->GetMeanError());
    }
    if (ht60[ip] && ht60[ip]->GetEntries() >= kMinEntries) {
      const int n = ghtmean60->GetN();
      ghtmean60->SetPoint(n, ptcen, ht60[ip]->GetMean());
      ghtmean60->SetPointError(n, 0.5, ht60[ip]->GetMeanError());
    }
    if (ht100[ip] && ht100[ip]->GetEntries() >= kMinEntries) {
      const int n = ghtmean100->GetN();
      ghtmean100->SetPoint(n, ptcen, ht100[ip]->GetMean());
      ghtmean100->SetPointError(n, 0.5, ht100[ip]->GetMeanError());
    }
  }

  // -- Histogram mean: overlay of vz60 and vz100 --
  {
    TCanvas* c = make_canvas("c_jes_histmean");

    TH1D* hframe = new TH1D("hfr_jes_histmean", "", 1, kJESPtLo, kJESPtLo + kNJESBins);
    hframe->GetXaxis()->SetTitle("p_{T}^{reco raw} [GeV]");
    hframe->GetYaxis()->SetTitle("#LTp_{T}^{reco raw} / p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.045);
    hframe->GetYaxis()->SetTitleSize(0.042);
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1);
    hframe->GetYaxis()->SetTitleOffset(1.5);
    hframe->GetYaxis()->SetRangeUser(0.50, 2.0);
    hframe->Draw("axis");

    TLine* l1 = new TLine(kJESPtLo, 1.0, kJESPtLo + kNJESBins, 1.0);
    l1->SetLineColor(kGray + 1);
    l1->SetLineStyle(2);
    l1->Draw();

    ghmean60->SetMarkerStyle(20);
    ghmean60->SetMarkerSize(0.8);
    ghmean60->SetMarkerColor(kBlue + 1);
    ghmean60->SetLineColor(kBlue + 1);
    ghmean60->Draw("P same");

    ghmean100->SetMarkerStyle(24);
    ghmean100->SetMarkerSize(0.8);
    ghmean100->SetMarkerColor(kRed + 1);
    ghmean100->SetLineColor(kRed + 1);
    ghmean100->Draw("P same");

    ghmean_novtx->SetMarkerStyle(21);
    ghmean_novtx->SetMarkerSize(0.9);
    ghmean_novtx->SetMarkerColor(kGreen + 2);
    ghmean_novtx->SetLineColor(kGreen + 2);
    ghmean_novtx->Draw("P same");

    TLegend* leg = new TLegend(0.19, 0.50, 0.44, 0.62);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.030);
    leg->AddEntry(ghmean60,    "|v_{z}| < 60 cm",       "p");
    leg->AddEntry(ghmean100,   "|v_{z}| < 100 cm",      "p");
    leg->AddEntry(ghmean_novtx,"No reconstructed v_{z}",        "p");
    leg->Draw();

    double lx = 0.18, ly = 0.84, ldy = 0.062;
    int il = 0;
    drawText("#it{#bf{sPHENIX}} Internal", lx, ly - il*ldy, 1, 20); ++il;
    drawText("p+p #sqrt{s} = 200 GeV",     lx, ly - il*ldy, 1, 20); ++il;
    drawText("|#eta^{jet}| < 1.1",          lx, ly - il*ldy, 1, 18); ++il;
    drawText("anti-k_{T} R=0.4",            lx, ly - il*ldy, 1, 18); ++il;
    il = 0; lx += 0.27;
    drawText("#Delta#phi < 0.3 matching",      lx, ly - il*ldy, 1, 18); ++il;

    c->SaveAs("plots_jes/jes_histmean.pdf");
    std::cout << "draw_jes: done -> plots_jes/jes_histmean.pdf\n";
    delete c;
  }

  // -- Histogram mean vs pTtruth: overlay of vz60 and vz100 --
  {
    TCanvas* c = make_canvas("c_jes_histmean_truth");

    TH1D* hframe = new TH1D("hfr_jes_histmean_truth", "", 1, kJESPtLo, kJESPtLo + kNJESBins);
    hframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hframe->GetYaxis()->SetTitle("#LTp_{T}^{reco raw} / p_{T}^{truth}#GT");
    hframe->GetXaxis()->SetTitleSize(0.045);
    hframe->GetYaxis()->SetTitleSize(0.042);
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetTitleOffset(1.1);
    hframe->GetYaxis()->SetTitleOffset(1.5);
    hframe->GetYaxis()->SetRangeUser(0.50, 1.50);
    hframe->Draw("axis");

    TLine* l1 = new TLine(kJESPtLo, 1.0, kJESPtLo + kNJESBins, 1.0);
    l1->SetLineColor(kGray + 1);
    l1->SetLineStyle(2);
    l1->Draw();

    ghtmean60->SetMarkerStyle(20);
    ghtmean60->SetMarkerSize(0.8);
    ghtmean60->SetMarkerColor(kBlue + 1);
    ghtmean60->SetLineColor(kBlue + 1);
    ghtmean60->Draw("P same");

    ghtmean100->SetMarkerStyle(24);
    ghtmean100->SetMarkerSize(0.8);
    ghtmean100->SetMarkerColor(kRed + 1);
    ghtmean100->SetLineColor(kRed + 1);
    ghtmean100->Draw("P same");

    TLegend* leg = new TLegend(0.55, 0.52, 0.92, 0.62);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.033);
    leg->AddEntry(ghtmean60,  "|v_{z}| < 60 cm",  "p");
    leg->AddEntry(ghtmean100, "|v_{z}| < 100 cm", "p");
    leg->Draw();

    double lx = 0.18, ly = 0.84, ldy = 0.062;
    int il = 0;
    drawText("#it{#bf{sPHENIX}} Internal", lx, ly - il*ldy, 1, 20); ++il;
    drawText("p+p #sqrt{s} = 200 GeV",     lx, ly - il*ldy, 1, 20); ++il;
    drawText("|#eta^{jet}| < 1.1",          lx, ly - il*ldy, 1, 18); ++il;
    drawText("anti-k_{T} R=0.4",            lx, ly - il*ldy, 1, 18); ++il;
    il = 0; lx += 0.27;
    drawText("#Delta#phi < 0.3 matching",      lx, ly - il*ldy, 1, 18); ++il;

    c->SaveAs("plots_jes/jes_histmean_truth.pdf");
    std::cout << "draw_jes: done -> plots_jes/jes_histmean_truth.pdf\n";
    delete c;
  }

  // -------------------------------------------------------------------------
  // Save to ROOT file
  TFile* fout = TFile::Open(outroot, "RECREATE");
  if (!fout || fout->IsZombie()) { std::cerr << "Cannot create " << outroot << "\n"; return; }
  gmean        ->Write();
  gsigma       ->Write();
  gtmean       ->Write();
  gtsigma      ->Write();
  ghmean60     ->Write();
  ghmean100    ->Write();
  ghmean_novtx ->Write();
  ghtmean60    ->Write();
  ghtmean100   ->Write();
  tres      ->Write();
  trest     ->Write();
  fout->Close();
  std::cout << "draw_jes: done -> " << outroot << "\n";
}
