// draw_spectraQA.C
// Reads spectraQA_hists.root and produces one PDF per configuration and selection.

#include <algorithm>
#include <vector>

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

static const int         kNSamples   = 7;
static const char* const kSampleName[kNSamples + 1] = {
  "all", "jet5", "jet12", "jet20", "jet30", "jet40", "jet50", "jet60"
};

static const int kColor[kNSamples + 1] = {
  kBlack, kRed+1, kOrange+7, kGreen+2, kBlue+1, kViolet+1, kMagenta+1, kCyan+2
};

static const int kMarkerArr[kNSamples + 1] = {
  0, kOpenCircle, kOpenSquare, kOpenDiamond, kOpenCross, kOpenStar, kOpenCircle, kOpenSquare
};

static const int kNConfigs = 8;
struct SpecConfig {
  const char* tag;
  bool        doVzCut;
  bool        doTrim;
  const char* rwLabel;
};
static const SpecConfig kConfigs[kNConfigs] = {
  { "0mrad_noVzCut_noTrim",            false, false, "v_{z} 0mrad weight"   },
  { "0mrad_noVzCut_trim",              false, true,  "v_{z} 0mrad weight"   },
  { "0mrad_vzCut_noTrim",              true,  false, "v_{z} 0mrad weight"   },
  { "1p5mrad_noVzCut_noTrim",          false, false, "v_{z} 1.5mrad weight" },
  { "1p5mrad_noVzCut_trim",            false, true,  "v_{z} 1.5mrad weight" },
  { "1p5mrad_vzCut_noTrim",            true,  false, "v_{z} 1.5mrad weight" },
  { "0mrad_noVzCut_noTrim_emfrac09",   false, false, "v_{z} 0mrad weight"   },
  { "1p5mrad_noVzCut_noTrim_emfrac09", false, false, "v_{z} 1.5mrad weight" },
};

static const int kNSelections = 6;
struct SelConfig {
  const char* tag;
  const char* histTag;
  const char* fileTag;
  const char* label;
};
static const SelConfig kSelections[kNSelections] = {
  { "evtE",   "",         "",         "Event-level E_{sublead}/E_{lead} > 0.3 cut" },
  { "evtPtE", "evtPtE_",  "evtPtE_",  "Event-level x_{j}>0.3 cut (energy based)"   },
  { "evtPt",  "evtPt_",   "evtPt_",   "Event-level x_{j}>0.3 cut (p_{T} based)"    },
  { "jetE",   "jetE_",    "jetE_",    "E_{sublead}/E_{lead} > 0.3 dijet cut"       },
  { "jetPt",  "jetPt_",   "jetPt_",   "x_{j} > 0.3 dijet cut"                       },
  { "nocut",  "nocut_",   "nocut_",   "No selection"                                 },
};

void draw_spectraQA()
{
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);

  auto styleSampleSet = [&](TH1D* h[]) {
    h[0]->SetLineColor(kBlack);
    h[0]->SetLineWidth(3);
    h[0]->SetFillStyle(0);
    h[0]->SetMarkerSize(0);
    for (int i = 1; i <= kNSamples; ++i) {
      h[i]->SetMarkerStyle(kMarkerArr[i]);
      h[i]->SetMarkerColor(kColor[i]);
      h[i]->SetMarkerSize(0.9);
      h[i]->SetLineColor(kColor[i]);
      h[i]->SetLineWidth(1);
      h[i]->SetFillStyle(0);
    }
  };

  auto setLogYRange = [&](TH1D* h[]) {
    double ymax = 0.0, ymin = 1e99;
    for (int i = 0; i <= kNSamples; ++i) {
      h[i]->GetXaxis()->SetRangeUser(10.0, 100.0);
      ymax = std::max(ymax, h[i]->GetMaximum());
      for (int b = h[i]->FindBin(10.0); b <= h[i]->FindBin(99.9); ++b) {
        const double v = h[i]->GetBinContent(b);
        if (v > 0.0 && v < ymin) ymin = v;
      }
    }
    if (ymax <= 0.0) ymax = 1.0;
    if (ymin == 1e99) ymin = 1e-6;
    h[0]->SetMaximum(ymax * 1e6);
    h[0]->SetMinimum(ymin * 1e-6);
  };

  auto drawCommonLeft = [&](double x, double y, double dy) {
    int iline = 0;
    drawText("#it{#bf{sPHENIX}} Internal", x, y - iline*dy, 1, 20); ++iline;
    drawText("p+p #sqrt{s} = 200 GeV",     x, y - iline*dy, 1, 20); ++iline;
    drawText("|#eta^{jet}| < 0.7",         x, y - iline*dy, 1, 18); ++iline;
    drawText("anti-k_{t} R=0.4",           x, y - iline*dy, 1, 18); ++iline;
  };

  auto drawSelectionLabel = [&](const SelConfig& sel, double x, double y) {
    drawText(sel.label, x, y, 1, 16);
  };

  auto drawSpecRight = [&](const SpecConfig& cfg, const SelConfig& sel, double x, double y, double dy, bool raw) {
    int iline = 0;
    drawText(cfg.rwLabel, x, y - iline*dy, 1, 18); ++iline;
    if (cfg.doVzCut) drawText("|v_{z}^{reco}| < 60 cm", x, y - iline*dy, 1, 18);
    else             drawText("no v_{z} cut",           x, y - iline*dy, 1, 18);
    ++iline;
    if (cfg.doTrim)  drawText("p_{T} trimmed",          x, y - iline*dy, 1, 18);
    else             drawText("no p_{T} trim",          x, y - iline*dy, 1, 18);
    ++iline;
    if (raw) drawText("uncalib. jet p_{T}", x, y - iline*dy, 1, 18);
  };

  auto styleHist = [&](TH1D* h, int col, int lstyle = 1) {
    h->SetLineColor(col);
    h->SetLineWidth(2);
    h->SetLineStyle(lstyle);
    h->SetFillStyle(0);
    h->SetMarkerSize(0);
  };

  auto makePad = [&](const char* cname) -> TCanvas* {
    TCanvas* c = new TCanvas(cname, cname, 800, 700);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTicks(1, 1);
    return c;
  };

  TFile* fin = TFile::Open("spectraQA_hists.root", "READ");
  if (!fin || fin->IsZombie()) { std::cerr << "Cannot open spectraQA_hists.root\n"; return; }

  TH1D* hVzNocutInvalidJet20 = static_cast<TH1D*>(fin->Get("h_jet20_vzInvalid_nocut"));
  TH1D* hVzNocutValidJet20   = static_cast<TH1D*>(fin->Get("h_jet20_vzValid_nocut"));
  TH1D* hPtFracNocutValidHi   = static_cast<TH1D*>(fin->Get("h_jet20_ptFrac_nocut_valid_hi"));
  TH1D* hPtFracNocutInvalidHi = static_cast<TH1D*>(fin->Get("h_jet20_ptFrac_nocut_invalid_hi"));
  TH1D* hPtFracNocutValidLo   = static_cast<TH1D*>(fin->Get("h_jet20_ptFrac_nocut_valid_lo"));
  TH1D* hPtFracNocutInvalidLo = static_cast<TH1D*>(fin->Get("h_jet20_ptFrac_nocut_invalid_lo"));
  if (!hVzNocutInvalidJet20 || !hVzNocutValidJet20 ||
      !hPtFracNocutValidHi || !hPtFracNocutInvalidHi ||
      !hPtFracNocutValidLo || !hPtFracNocutInvalidLo) {
    std::cerr << "Missing no-cut jet20 vzValidity QA histograms\n";
    return;
  }
  hVzNocutInvalidJet20->SetDirectory(nullptr);
  hVzNocutValidJet20  ->SetDirectory(nullptr);
  hPtFracNocutValidHi  ->SetDirectory(nullptr);
  hPtFracNocutInvalidHi->SetDirectory(nullptr);
  hPtFracNocutValidLo  ->SetDirectory(nullptr);
  hPtFracNocutInvalidLo->SetDirectory(nullptr);

  {
    TH1D* hAll = static_cast<TH1D*>(hVzNocutValidJet20->Clone("h_jet20_vzAll_nocut_draw"));
    hAll->SetDirectory(nullptr);
    hAll->Add(hVzNocutInvalidJet20);

    hAll->SetLineColor(kBlack); hAll->SetLineWidth(3); hAll->SetFillStyle(0); hAll->SetMarkerSize(0);
    hVzNocutInvalidJet20->SetLineColor(kRed+1); hVzNocutInvalidJet20->SetLineWidth(2); hVzNocutInvalidJet20->SetFillStyle(0); hVzNocutInvalidJet20->SetMarkerSize(0);
    hVzNocutValidJet20  ->SetLineColor(kBlue+1); hVzNocutValidJet20  ->SetLineWidth(2); hVzNocutValidJet20  ->SetFillStyle(0); hVzNocutValidJet20  ->SetMarkerSize(0);

    TH1D* htmp[3] = { hAll, hVzNocutInvalidJet20, hVzNocutValidJet20 };
    double ymax = 0.0, ymin = 1e99;
    for (TH1D* hh : htmp) {
      hh->GetXaxis()->SetRangeUser(10.0, 100.0);
      ymax = std::max(ymax, hh->GetMaximum());
      for (int b = hh->FindBin(10.0); b <= hh->FindBin(99.9); ++b) {
        const double v = hh->GetBinContent(b);
        if (v > 0.0 && v < ymin) ymin = v;
      }
    }
    if (ymax <= 0.0) ymax = 1.0;
    if (ymin == 1e99) ymin = 1e-6;

    TCanvas* c = new TCanvas("cvz_nocut", "vzValidity_nocut", 800, 700);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTicks(1, 1);
    c->SetLogy();

    hAll->SetMaximum(ymax * 1e2);
    hAll->SetMinimum(ymin * 1e-2);
    hAll->GetXaxis()->SetTitle("p_{T}^{reco calib.} [GeV]");
    hAll->GetXaxis()->SetTitleOffset(1.15);
    hAll->GetXaxis()->CenterTitle();
    hAll->GetYaxis()->SetTitle("Counts");
    hAll->GetYaxis()->CenterTitle();
    hAll->Draw("HIST");
    hVzNocutInvalidJet20->Draw("HIST same");
    hVzNocutValidJet20->Draw("HIST same");
    hAll->Draw("HIST same");

    TLegend* leg = new TLegend(0.55, 0.55, 0.83, 0.64);
    SetLegendStyle(leg);
    leg->SetTextSize(0.025);
    leg->AddEntry(hAll,               "All",                                      "l");
    leg->AddEntry(hVzNocutInvalidJet20, "No reco v_{z} found, forced to v_{z}=0", "l");
    leg->AddEntry(hVzNocutValidJet20,   "Valid reco v_{z}",                       "l");
    leg->Draw("same");

    drawText("No dijet cut", 0.18, 0.84, 1, 16);
    drawCommonLeft(0.50, 0.84, 0.052);
    int iline = 0;
    const double posx = 0.73;
    drawText("v_{z} 0mrad weight", posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("no v_{z} cut",       posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("no p_{T} trim",      posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("jet20",              posx, 0.84 - iline*0.052, 1, 18); ++iline;

    c->SaveAs("spectraQA_vzValidity_nocut_jet20.pdf");
    std::cout << "draw_spectraQA: done -> spectraQA_vzValidity_nocut_jet20.pdf\n";
    delete c;
  }

  {
    TH1D* hCutAll = static_cast<TH1D*>(fin->Get("h_0mrad_noVzCut_noTrim_jet20"));
    if (!hCutAll) {
      std::cerr << "Missing h_0mrad_noVzCut_noTrim_jet20 for vzValidity ratio plot\n";
      return;
    }
    hCutAll->SetDirectory(nullptr);

    TH1D* hNocutAll = static_cast<TH1D*>(hVzNocutValidJet20->Clone("h_jet20_vzAll_nocut_ratio"));
    hNocutAll->SetDirectory(nullptr);
    hNocutAll->Add(hVzNocutInvalidJet20);

    TH1D* hRatio = static_cast<TH1D*>(hCutAll->Clone("h_jet20_vzValidity_ratio"));
    hRatio->SetDirectory(nullptr);
    hRatio->Divide(hNocutAll);
    hRatio->SetLineColor(kBlack);
    hRatio->SetLineWidth(2);
    hRatio->SetFillStyle(0);
    hRatio->SetMarkerSize(0);

    TCanvas* c = makePad("c_vzValidity_ratio");
    hRatio->GetXaxis()->SetRangeUser(10.0, 100.0);
    hRatio->GetXaxis()->SetTitle("p_{T}^{reco calib.} [GeV]");
    hRatio->GetXaxis()->SetTitleOffset(1.15);
    hRatio->GetXaxis()->CenterTitle();
    hRatio->GetYaxis()->SetTitle("Ratio");
    hRatio->GetYaxis()->CenterTitle();
    hRatio->SetMinimum(0.0);
    hRatio->SetMaximum(2.0);
    hRatio->Draw("HIST");

    drawCommonLeft(0.18, 0.84, 0.052);
    int iline = 0;
    const double posx = 0.53;
    drawText("v_{z} 0mrad weight",           posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("jet20",                        posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("Event-level #frac{E_{sublead}}{E_{lead}}>0.3 vs all jets",  posx, 0.84 - iline*0.052, 1, 18); ++iline;

    c->SaveAs("spectraQA_vzValidity_ratio_jet20.pdf");
    std::cout << "draw_spectraQA: done -> spectraQA_vzValidity_ratio_jet20.pdf\n";
    delete c;
  }

  {
    TH1D* hJetPtAll = static_cast<TH1D*>(fin->Get("h_jetPt_0mrad_noVzCut_noTrim_jet20"));
    if (!hJetPtAll) {
      std::cerr << "Missing h_jetPt_0mrad_noVzCut_noTrim_jet20 for jetPt/nocut vzValidity ratio plot\n";
      return;
    }
    hJetPtAll->SetDirectory(nullptr);

    TH1D* hNocutAll = static_cast<TH1D*>(hVzNocutValidJet20->Clone("h_jet20_vzAll_nocut_ratio_jetPt"));
    hNocutAll->SetDirectory(nullptr);
    hNocutAll->Add(hVzNocutInvalidJet20);

    TH1D* hRatio = static_cast<TH1D*>(hJetPtAll->Clone("h_jet20_vzValidity_ratio_jetPt"));
    hRatio->SetDirectory(nullptr);
    hRatio->Divide(hNocutAll);
    hRatio->SetLineColor(kBlack);
    hRatio->SetLineWidth(2);
    hRatio->SetFillStyle(0);
    hRatio->SetMarkerSize(0);

    TCanvas* c = makePad("c_vzValidity_ratio_jetPt");
    hRatio->GetXaxis()->SetRangeUser(10.0, 100.0);
    hRatio->GetXaxis()->SetTitle("p_{T}^{reco calib.} [GeV]");
    hRatio->GetXaxis()->SetTitleOffset(1.15);
    hRatio->GetXaxis()->CenterTitle();
    hRatio->GetYaxis()->SetTitle("Ratio");
    hRatio->GetYaxis()->CenterTitle();
    hRatio->SetMinimum(0.0);
    hRatio->SetMaximum(2.0);
    hRatio->Draw("HIST");

    drawCommonLeft(0.18, 0.84, 0.052);
    int iline = 0;
    const double posx = 0.53;
    drawText("v_{z} 0mrad weight",            posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("jet20",                         posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("x_{j} > 0.3 vs all jets",       posx, 0.84 - iline*0.052, 1, 18); ++iline;

    c->SaveAs("spectraQA_vzValidity_ratio_jetPt_jet20.pdf");
    std::cout << "draw_spectraQA: done -> spectraQA_vzValidity_ratio_jetPt_jet20.pdf\n";
    delete c;
  }

  {
    TH1D* hJetPtAllEm = static_cast<TH1D*>(fin->Get("h_jetPt_0mrad_noVzCut_noTrim_emfrac09_jet20"));
    if (!hJetPtAllEm) {
      std::cerr << "Missing emfrac09 histogram for ratio plot\n";
      return;
    }
    hJetPtAllEm->SetDirectory(nullptr);

    // Denominator is the same all-jets nocut as the original ratio (no emfrac cut),
    // so the emfrac09 ratio is guaranteed to be <= the original ratio.
    TH1D* hNocutAllEm = static_cast<TH1D*>(hVzNocutValidJet20->Clone("h_jet20_vzAll_nocut_ratio_jetPt_emfrac09"));
    hNocutAllEm->SetDirectory(nullptr);
    hNocutAllEm->Add(hVzNocutInvalidJet20);

    TH1D* hRatioEm = static_cast<TH1D*>(hJetPtAllEm->Clone("h_jet20_vzValidity_ratio_jetPt_emfrac09"));
    hRatioEm->SetDirectory(nullptr);
    hRatioEm->Divide(hNocutAllEm);
    hRatioEm->SetLineColor(kBlack);
    hRatioEm->SetLineWidth(2);
    hRatioEm->SetFillStyle(0);
    hRatioEm->SetMarkerSize(0);

    TCanvas* c = makePad("c_vzValidity_ratio_jetPt_emfrac09");
    hRatioEm->GetXaxis()->SetRangeUser(10.0, 100.0);
    hRatioEm->GetXaxis()->SetTitle("p_{T}^{reco calib.} [GeV]");
    hRatioEm->GetXaxis()->SetTitleOffset(1.15);
    hRatioEm->GetXaxis()->CenterTitle();
    hRatioEm->GetYaxis()->SetTitle("Ratio");
    hRatioEm->GetYaxis()->CenterTitle();
    hRatioEm->SetMinimum(0.0);
    hRatioEm->SetMaximum(2.0);
    hRatioEm->Draw("HIST");

    drawCommonLeft(0.18, 0.84, 0.052);
    int iline = 0;
    const double posx = 0.53;
    drawText("v_{z} 0mrad weight",          posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("jet20",                       posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("x_{j} > 0.3 vs all jets",     posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("EMCal frac. < 0.9",           posx, 0.84 - iline*0.052, 1, 16); ++iline;

    c->SaveAs("spectraQA_vzValidity_ratio_jetPt_emfrac09_jet20.pdf");
    std::cout << "draw_spectraQA: done -> spectraQA_vzValidity_ratio_jetPt_emfrac09_jet20.pdf\n";
    delete c;
  }

  {
    std::vector<TH1D*> qh = {
      hPtFracNocutValidHi, hPtFracNocutInvalidHi, hPtFracNocutValidLo, hPtFracNocutInvalidLo
    };
    for (TH1D* h : qh) {
      const double intg = h->Integral();
      if (intg > 0.0) h->Scale(1.0 / intg);
    }

    styleHist(hPtFracNocutValidHi,   kBlue+1);
    styleHist(hPtFracNocutInvalidHi, kRed+1);
    styleHist(hPtFracNocutValidLo,   kBlue+1, 2);
    styleHist(hPtFracNocutInvalidLo, kRed+1, 2);

    TCanvas* c = makePad("c_ptFrac_nocut");
    hPtFracNocutValidHi->SetMaximum(std::max({hPtFracNocutValidHi->GetMaximum(), hPtFracNocutInvalidHi->GetMaximum(),
                                              hPtFracNocutValidLo->GetMaximum(), hPtFracNocutInvalidLo->GetMaximum()}) * 1.4);
    hPtFracNocutValidHi->SetMinimum(0.0);
    hPtFracNocutValidHi->GetXaxis()->SetRangeUser(0.0, 1.2);
    hPtFracNocutValidHi->GetXaxis()->SetTitle("p_{T}^{low} / p_{T}^{high}");
    hPtFracNocutValidHi->GetXaxis()->SetTitleOffset(1.15);
    hPtFracNocutValidHi->GetXaxis()->CenterTitle();
    hPtFracNocutValidHi->GetYaxis()->SetTitle("Normalized counts");
    hPtFracNocutValidHi->GetYaxis()->CenterTitle();
    hPtFracNocutValidHi->Draw("HIST");
    hPtFracNocutInvalidHi->Draw("HIST same");
    hPtFracNocutValidLo->Draw("HIST same");
    hPtFracNocutInvalidLo->Draw("HIST same");

    TLegend* leg = new TLegend(0.49, 0.48, 0.92, 0.66);
    SetLegendStyle(leg);
    leg->AddEntry(hPtFracNocutValidHi,   "Valid v_{z},    p_{T}^{high} > 50 GeV", "l");
    leg->AddEntry(hPtFracNocutInvalidHi, "No reco v_{z},  p_{T}^{high} > 50 GeV", "l");
    leg->AddEntry(hPtFracNocutValidLo,   "Valid v_{z},    p_{T}^{high} < 40 GeV", "l");
    leg->AddEntry(hPtFracNocutInvalidLo, "No reco v_{z},  p_{T}^{high} < 40 GeV", "l");
    leg->Draw("same");

    drawCommonLeft(0.18, 0.84, 0.052);
    int iline = 0;
    const double posx = 0.50;
    //drawText("No dijet cut",                    0.82, 0.84, 1, 16);
    drawText("v_{z} 0mrad weight",              posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("jet20",                           posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("|#eta^{high}| < 0.7",             posx, 0.84 - iline*0.052, 1, 18); ++iline;
    drawText("#Delta#phi > 3#pi/4",     posx, 0.84 - iline*0.052, 1, 18); ++iline;

    c->SaveAs("spectraQA_xj_jet20.pdf");
    std::cout << "draw_spectraQA: done -> " << c->GetName() << "\n";
    delete c;
  }

  for (int iv = 0; iv < kNSelections; ++iv) {
    const SelConfig& sel = kSelections[iv];

    // Pre-compute a single global y-range across ALL configs for this selection
    // so every overlay plot in this selection shares the same y-axis.
    double global_ymax = 0.0, global_ymin = 1e99;
    for (int ic = 0; ic < kNConfigs; ++ic) {
      const SpecConfig& cfg = kConfigs[ic];
      for (int i = 0; i <= kNSamples; ++i) {
        TH1D* htmp = static_cast<TH1D*>(fin->Get(Form("h_%s%s_%s", sel.histTag, cfg.tag, kSampleName[i])));
        if (!htmp) continue;
        htmp->GetXaxis()->SetRangeUser(10.0, 100.0);
        global_ymax = std::max(global_ymax, htmp->GetMaximum());
        for (int b = htmp->FindBin(10.0); b <= htmp->FindBin(99.9); ++b) {
          const double v = htmp->GetBinContent(b);
          if (v > 0.0 && v < global_ymin) global_ymin = v;
        }
      }
    }
    if (global_ymax <= 0.0) global_ymax = 1.0;
    if (global_ymin == 1e99) global_ymin = 1e-6;
    const double kFixedYMax = global_ymax * 1e6;
    const double kFixedYMin = global_ymin * 1e-6;

    for (int ic = 0; ic < kNConfigs; ++ic) {
      const SpecConfig& cfg = kConfigs[ic];

      TH1D* h[kNSamples + 1];
      bool missing = false;
      for (int i = 0; i <= kNSamples; ++i) {
        h[i] = static_cast<TH1D*>(fin->Get(Form("h_%s%s_%s", sel.histTag, cfg.tag, kSampleName[i])));
        if (!h[i]) { std::cerr << "Missing histogram h_" << sel.histTag << cfg.tag << "_" << kSampleName[i] << "\n"; missing = true; break; }
        h[i]->SetDirectory(nullptr);
      }
      if (missing) continue;

      styleSampleSet(h);
      h[0]->SetMaximum(kFixedYMax);
      h[0]->SetMinimum(kFixedYMin);

      const double kTopFrac = 0.72, kBotFrac = 0.28;
      const double sf = kTopFrac / kBotFrac;

      TCanvas* c = new TCanvas("c", "spectraQA", 800, 900);
      c->SetFillColor(0);

      TPad* pTop = new TPad("pTop", "", 0.0, kBotFrac, 1.0, 1.0);
      pTop->SetLeftMargin(0.13); pTop->SetRightMargin(0.05);
      pTop->SetBottomMargin(0.02); pTop->SetTopMargin(0.06);
      pTop->SetTicks(1, 1); pTop->SetLogy();
      pTop->Draw(); pTop->cd();

      h[0]->GetXaxis()->SetRangeUser(10.0, 100.0);
      h[0]->GetXaxis()->SetLabelSize(0);
      h[0]->GetXaxis()->SetTitleSize(0);
      h[0]->GetYaxis()->SetTitle("Counts");
      h[0]->GetYaxis()->SetTitleSize(0.055);
      h[0]->GetYaxis()->SetTitleOffset(1.0);
      h[0]->GetYaxis()->CenterTitle();
      h[0]->Draw("HIST");
      for (int i = 1; i <= kNSamples; ++i) h[i]->Draw("PE same");
      h[0]->Draw("HIST same");

      TLegend* leg = new TLegend(0.74, 0.48, 0.99, 0.88);
      SetLegendStyle(leg);
      leg->AddEntry(h[0], "All", "l");
      for (int i = 1; i <= kNSamples; ++i) leg->AddEntry(h[i], kSampleName[i], "lp");
      leg->Draw("same");

      drawCommonLeft(0.25, 0.84, 0.052);
      drawSelectionLabel(sel, 0.25, 0.84 - 4*0.052);
      drawSpecRight(cfg, sel, 0.51, 0.84, 0.052, false);
      if (std::string(cfg.tag).find("emfrac09") != std::string::npos)
        drawText("EMCal frac. < 0.9", 0.51, 0.84 - 3*0.052, 1, 16);

      c->cd();
      TPad* pBot = new TPad("pBot", "", 0.0, 0.0, 1.0, kBotFrac);
      pBot->SetLeftMargin(0.13); pBot->SetRightMargin(0.05);
      pBot->SetTopMargin(0.02); pBot->SetBottomMargin(0.32);
      pBot->SetTicks(1, 1);
      pBot->Draw(); pBot->cd();

      bool firstRat = true;
      for (int i = 1; i <= kNSamples; ++i) {
        TH1D* hRat = static_cast<TH1D*>(h[i]->Clone(Form("hRat%d_%d", ic, i)));
        hRat->SetDirectory(nullptr);
        hRat->Divide(h[0]);
        hRat->SetLineWidth(2); hRat->SetMarkerSize(0); hRat->SetFillStyle(0);
        if (firstRat) {
          hRat->GetXaxis()->SetRangeUser(10.0, 100.0);
          hRat->GetXaxis()->SetTitle("p_{T}^{reco calib.} [GeV]");
          hRat->GetXaxis()->SetTitleOffset(0.95);
          hRat->GetXaxis()->SetTitleSize(0.04 * sf);
          hRat->GetXaxis()->SetLabelSize(0.035 * sf);
          hRat->GetXaxis()->CenterTitle();
          hRat->GetYaxis()->SetTitle("Fraction");
          hRat->GetYaxis()->SetTitleOffset(0.4);
          hRat->GetYaxis()->SetTitleSize(0.04 * sf);
          hRat->GetYaxis()->SetLabelSize(0.035 * sf);
          hRat->GetYaxis()->SetNdivisions(505);
          hRat->GetYaxis()->CenterTitle();
          hRat->SetMinimum(0.0); hRat->SetMaximum(1.1);
          hRat->Draw("HIST");
          firstRat = false;
        } else {
          hRat->Draw("HIST same");
        }
      }
      dashedLine(10.0, 1.0, 100.0, 1.0, kBlack, 1);

      const char* outpdf = Form("spectraQA_%s%s.pdf", sel.fileTag, cfg.tag);
      c->SaveAs(outpdf);
      std::cout << "draw_spectraQA: done -> " << outpdf << "\n";
      delete c;
    }

    const SpecConfig kRawDraw[4] = {
      { "0mrad_noVzCut_noTrim",   false, false, "v_{z} 0mrad weight"   },
      { "0mrad_vzCut_noTrim",     true,  false, "v_{z} 0mrad weight"   },
      { "1p5mrad_noVzCut_noTrim", false, false, "v_{z} 1.5mrad weight" },
      { "1p5mrad_vzCut_noTrim",   true,  false, "v_{z} 1.5mrad weight" },
    };
    for (int ic = 0; ic < 4; ++ic) {
      const SpecConfig& cfg = kRawDraw[ic];

      TH1D* h[kNSamples + 1];
      for (int i = 0; i <= kNSamples; ++i) {
        h[i] = static_cast<TH1D*>(fin->Get(Form("h_%s%s_raw_%s", sel.histTag, cfg.tag, kSampleName[i])));
        if (!h[i]) { std::cerr << "Missing raw histogram h_" << sel.histTag << cfg.tag << "_raw_" << kSampleName[i] << "\n"; return; }
        h[i]->SetDirectory(nullptr);
      }

      styleSampleSet(h);
      setLogYRange(h);

      const double kTopFracR = 0.72, kBotFracR = 0.28;
      const double sfR = kTopFracR / kBotFracR;

      TCanvas* c = new TCanvas("c", "spectraQA_raw", 800, 900);
      c->SetFillColor(0);

      TPad* pTopR = new TPad("pTopR", "", 0.0, kBotFracR, 1.0, 1.0);
      pTopR->SetLeftMargin(0.13); pTopR->SetRightMargin(0.05);
      pTopR->SetBottomMargin(0.02); pTopR->SetTopMargin(0.06);
      pTopR->SetTicks(1, 1); pTopR->SetLogy();
      pTopR->Draw(); pTopR->cd();

      h[0]->GetXaxis()->SetRangeUser(10.0, 100.0);
      h[0]->GetXaxis()->SetLabelSize(0);
      h[0]->GetXaxis()->SetTitleSize(0);
      h[0]->GetYaxis()->SetTitle("Counts");
      h[0]->GetYaxis()->SetTitleSize(0.055);
      h[0]->GetYaxis()->SetTitleOffset(1.0);
      h[0]->GetYaxis()->CenterTitle();
      h[0]->Draw("HIST");
      for (int i = 1; i <= kNSamples; ++i) h[i]->Draw("PE same");
      h[0]->Draw("HIST same");

      TLegend* leg = new TLegend(0.74, 0.48, 0.99, 0.88);
      SetLegendStyle(leg);
      leg->AddEntry(h[0], "All", "l");
      for (int i = 1; i <= kNSamples; ++i) leg->AddEntry(h[i], kSampleName[i], "lp");
      leg->Draw("same");

      drawCommonLeft(0.25, 0.84, 0.052);
      drawSelectionLabel(sel, 0.25, 0.84 - 4*0.052);
      drawSpecRight(cfg, sel, 0.51, 0.84, 0.052, true);

      c->cd();
      TPad* pBotR = new TPad("pBotR", "", 0.0, 0.0, 1.0, kBotFracR);
      pBotR->SetLeftMargin(0.13); pBotR->SetRightMargin(0.05);
      pBotR->SetTopMargin(0.02); pBotR->SetBottomMargin(0.32);
      pBotR->SetTicks(1, 1);
      pBotR->Draw(); pBotR->cd();

      bool firstRatR = true;
      for (int i = 1; i <= kNSamples; ++i) {
        TH1D* hRat = static_cast<TH1D*>(h[i]->Clone(Form("hRatR%d_%d", ic, i)));
        hRat->SetDirectory(nullptr);
        hRat->Divide(h[0]);
        hRat->SetLineWidth(2); hRat->SetMarkerSize(0); hRat->SetFillStyle(0);
        if (firstRatR) {
          hRat->GetXaxis()->SetRangeUser(10.0, 100.0);
          hRat->GetXaxis()->SetTitle("p_{T}^{reco} [GeV]");
          hRat->GetXaxis()->SetTitleOffset(0.95);
          hRat->GetXaxis()->SetTitleSize(0.04 * sfR);
          hRat->GetXaxis()->SetLabelSize(0.035 * sfR);
          hRat->GetXaxis()->CenterTitle();
          hRat->GetYaxis()->SetTitle("Fraction");
          hRat->GetYaxis()->SetTitleOffset(0.4);
          hRat->GetYaxis()->SetTitleSize(0.04 * sfR);
          hRat->GetYaxis()->SetLabelSize(0.035 * sfR);
          hRat->GetYaxis()->SetNdivisions(505);
          hRat->GetYaxis()->CenterTitle();
          hRat->SetMinimum(0.0); hRat->SetMaximum(1.1);
          hRat->Draw("HIST");
          firstRatR = false;
        } else {
          hRat->Draw("HIST same");
        }
      }
      dashedLine(10.0, 1.0, 100.0, 1.0, kBlack, 1);

      const char* outpdf = Form("spectraQA_%s%s_raw.pdf", sel.fileTag, cfg.tag);
      c->SaveAs(outpdf);
      std::cout << "draw_spectraQA: done -> " << outpdf << "\n";
      delete c;
    }

    const char* vzSamples[] = { "jet20", "jet30", "jet40" };
    for (int is = 0; is < 3; ++is) {
      const char* sname = vzSamples[is];
      TH1D* hAll     = static_cast<TH1D*>(fin->Get(Form("h_%s0mrad_noVzCut_noTrim_%s",   sel.histTag, sname)));
      TH1D* hInvalid = static_cast<TH1D*>(fin->Get(Form("h_%s0mrad_vzInvalid_noTrim_%s", sel.histTag, sname)));
      TH1D* hValid   = static_cast<TH1D*>(fin->Get(Form("h_%s0mrad_vzValid_noTrim_%s",   sel.histTag, sname)));
      if (!hAll || !hInvalid || !hValid) { std::cerr << "Missing histograms for vz comparison (" << sel.tag << ", " << sname << ")\n"; continue; }
      hAll->SetDirectory(nullptr);
      hInvalid->SetDirectory(nullptr);
      hValid->SetDirectory(nullptr);

      hAll->SetLineColor(kBlack);  hAll->SetLineWidth(3); hAll->SetFillStyle(0); hAll->SetMarkerSize(0);
      hInvalid->SetLineColor(kRed+1); hInvalid->SetLineWidth(2); hInvalid->SetFillStyle(0); hInvalid->SetMarkerSize(0);
      hValid->SetLineColor(kBlue+1); hValid->SetLineWidth(2); hValid->SetFillStyle(0); hValid->SetMarkerSize(0);

      TH1D* htmp[3] = { hAll, hInvalid, hValid };
      double ymax = 0.0, ymin = 1e99;
      for (TH1D* hh : htmp) {
        hh->GetXaxis()->SetRangeUser(10.0, 100.0);
        ymax = std::max(ymax, hh->GetMaximum());
        for (int b = hh->FindBin(10.0); b <= hh->FindBin(99.9); ++b) {
          const double v = hh->GetBinContent(b);
          if (v > 0.0 && v < ymin) ymin = v;
        }
      }
      if (ymax <= 0.0) ymax = 1.0;
      if (ymin == 1e99) ymin = 1e-6;

      TCanvas* c = new TCanvas("cvz", "vzValidity", 800, 700);
      c->SetLeftMargin(0.13);
      c->SetRightMargin(0.05);
      c->SetTicks(1, 1);
      c->SetLogy();

      hAll->SetMaximum(ymax * 1e2);
      hAll->SetMinimum(ymin * 1e-2);
      hAll->GetXaxis()->SetTitle("p_{T}^{reco calib.} [GeV]");
      hAll->GetXaxis()->SetTitleOffset(1.15);
      hAll->GetXaxis()->CenterTitle();
      hAll->GetYaxis()->SetTitle("Counts");
      hAll->GetYaxis()->CenterTitle();
      hAll->Draw("HIST");
      hInvalid->Draw("HIST same");
      hValid->Draw("HIST same");
      hAll->Draw("HIST same");

      TLegend* leg = new TLegend(0.55, 0.55, 0.83, 0.64);
      SetLegendStyle(leg);
      leg->SetTextSize(0.025);
      leg->AddEntry(hAll,     "All",                                      "l");
      leg->AddEntry(hInvalid, "No reco v_{z} found, forced to v_{z}=0",   "l");
      leg->AddEntry(hValid,   "Valid reco v_{z}",                         "l");
      leg->Draw("same");

      drawSelectionLabel(sel, 0.18, 0.84);
      drawCommonLeft(0.50, 0.84, 0.052);
      int iline = 0;
      double posx = 0.73;
      drawText("v_{z} 0mrad weight", posx, 0.84 - iline*0.052, 1, 18); ++iline;
      drawText("no v_{z} cut",        posx, 0.84 - iline*0.052, 1, 18); ++iline;
      drawText("no p_{T} trim",       posx, 0.84 - iline*0.052, 1, 18); ++iline;
      drawText(Form("%s", sname),     posx, 0.84 - iline*0.052, 1, 18); ++iline;

      const char* outpdf = Form("spectraQA_%svzValidity_%s.pdf", sel.fileTag, sname);
      c->SaveAs(outpdf);
      std::cout << "draw_spectraQA: done -> " << outpdf << "\n";
      delete c;
    }

    // vzValidity plots with EMCal fraction < 0.9 cut
    for (int is = 0; is < 3; ++is) {
      const char* sname = vzSamples[is];
      TH1D* hAll     = static_cast<TH1D*>(fin->Get(Form("h_%s0mrad_noVzCut_noTrim_emfrac09_%s",   sel.histTag, sname)));
      TH1D* hInvalid = static_cast<TH1D*>(fin->Get(Form("h_%s0mrad_vzInvalid_noTrim_emfrac09_%s", sel.histTag, sname)));
      TH1D* hValid   = static_cast<TH1D*>(fin->Get(Form("h_%s0mrad_vzValid_noTrim_emfrac09_%s",   sel.histTag, sname)));
      if (!hAll || !hInvalid || !hValid) { std::cerr << "Missing emfrac09 histograms for vz comparison (" << sel.tag << ", " << sname << ")\n"; continue; }
      hAll->SetDirectory(nullptr);
      hInvalid->SetDirectory(nullptr);
      hValid->SetDirectory(nullptr);

      hAll->SetLineColor(kBlack);  hAll->SetLineWidth(3); hAll->SetFillStyle(0); hAll->SetMarkerSize(0);
      hInvalid->SetLineColor(kRed+1); hInvalid->SetLineWidth(2); hInvalid->SetFillStyle(0); hInvalid->SetMarkerSize(0);
      hValid->SetLineColor(kBlue+1); hValid->SetLineWidth(2); hValid->SetFillStyle(0); hValid->SetMarkerSize(0);

      TH1D* htmp[3] = { hAll, hInvalid, hValid };
      double ymax = 0.0, ymin = 1e99;
      for (TH1D* hh : htmp) {
        hh->GetXaxis()->SetRangeUser(10.0, 100.0);
        ymax = std::max(ymax, hh->GetMaximum());
        for (int b = hh->FindBin(10.0); b <= hh->FindBin(99.9); ++b) {
          const double v = hh->GetBinContent(b);
          if (v > 0.0 && v < ymin) ymin = v;
        }
      }
      if (ymax <= 0.0) ymax = 1.0;
      if (ymin == 1e99) ymin = 1e-6;

      TCanvas* c = new TCanvas("cvz_emfrac09", "vzValidity_emfrac09", 800, 700);
      c->SetLeftMargin(0.13);
      c->SetRightMargin(0.05);
      c->SetTicks(1, 1);
      c->SetLogy();

      hAll->SetMaximum(ymax * 1e2);
      hAll->SetMinimum(ymin * 1e-2);
      hAll->GetXaxis()->SetTitle("p_{T}^{reco calib.} [GeV]");
      hAll->GetXaxis()->SetTitleOffset(1.15);
      hAll->GetXaxis()->CenterTitle();
      hAll->GetYaxis()->SetTitle("Counts");
      hAll->GetYaxis()->CenterTitle();
      hAll->Draw("HIST");
      hInvalid->Draw("HIST same");
      hValid->Draw("HIST same");
      hAll->Draw("HIST same");

      TLegend* leg = new TLegend(0.55, 0.55, 0.83, 0.64);
      SetLegendStyle(leg);
      leg->SetTextSize(0.025);
      leg->AddEntry(hAll,     "All",                                      "l");
      leg->AddEntry(hInvalid, "No reco v_{z} found, forced to v_{z}=0",   "l");
      leg->AddEntry(hValid,   "Valid reco v_{z}",                         "l");
      leg->Draw("same");

      drawSelectionLabel(sel, 0.18, 0.84);
      drawCommonLeft(0.50, 0.84, 0.052);
      int iline = 0;
      double posx = 0.73;
      drawText("v_{z} 0mrad weight",    posx, 0.84 - iline*0.052, 1, 18); ++iline;
      drawText("no v_{z} cut",          posx, 0.84 - iline*0.052, 1, 18); ++iline;
      drawText("no p_{T} trim",         posx, 0.84 - iline*0.052, 1, 18); ++iline;
      drawText(Form("%s", sname),       posx, 0.84 - iline*0.052, 1, 18); ++iline;
      drawText("EMCal frac. < 0.9",     posx, 0.84 - iline*0.052, 1, 16); ++iline;

      const char* outpdf = Form("spectraQA_%svzValidity_emfrac09_%s.pdf", sel.fileTag, sname);
      c->SaveAs(outpdf);
      std::cout << "draw_spectraQA: done -> " << outpdf << "\n";
      delete c;
    }

    TH1D* h_ptRatio             = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_ptRatio", sel.histTag)));
    TH1D* h_ptRatio_invalid     = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_ptRatio_invalid", sel.histTag)));
    TH1D* h_ptRatio_lo          = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_ptRatio_lo", sel.histTag)));
    TH1D* h_ptRatio_invalid_lo  = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_ptRatio_invalid_lo", sel.histTag)));
    TH1D* h_vz_default          = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_vz_default", sel.histTag)));
    TH1D* h_vz                  = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_vz", sel.histTag)));
    TH1D* h_vzDiff              = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_vzDiff", sel.histTag)));
    TH1D* h_deta                = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_deta", sel.histTag)));
    TH1D* h_dphi                = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_dphi", sel.histTag)));
    TH1D* h_dR                  = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_dR", sel.histTag)));
    TH1D* h_emfrac              = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_emfrac", sel.histTag)));
    TH1D* h_emfrac_lo           = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_emfrac_lo", sel.histTag)));
    TH1D* h_emfrac_alljet_hi    = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_emfrac_alljet_hi", sel.histTag)));
    TH1D* h_emfrac_alljet_lo    = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_emfrac_alljet_lo", sel.histTag)));
    TH1D* h_emfrac_alljet_novz_hi = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_emfrac_alljet_novz_hi", sel.histTag)));
    TH1D* h_emfrac_alljet_novz_lo = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_emfrac_alljet_novz_lo", sel.histTag)));
    TH1D* h_calibRaw_valid      = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_calibRaw_valid", sel.histTag)));
    TH1D* h_calibRaw_invalid    = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_calibRaw_invalid", sel.histTag)));
    TH1D* h_calibRaw_valid_lo   = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_calibRaw_valid_lo", sel.histTag)));
    TH1D* h_calibRaw_invalid_lo = static_cast<TH1D*>(fin->Get(Form("h_%sjet20_calibRaw_invalid_lo", sel.histTag)));
    if (!h_ptRatio || !h_ptRatio_invalid || !h_ptRatio_lo || !h_ptRatio_invalid_lo ||
        !h_vz_default || !h_vz || !h_vzDiff || !h_deta || !h_dphi || !h_dR ||
        !h_emfrac || !h_emfrac_lo || !h_emfrac_alljet_hi || !h_emfrac_alljet_lo ||
        !h_emfrac_alljet_novz_hi || !h_emfrac_alljet_novz_lo ||
        !h_calibRaw_valid || !h_calibRaw_invalid || !h_calibRaw_valid_lo || !h_calibRaw_invalid_lo) {
      std::cerr << "Missing jet QA histograms for " << sel.tag << "\n";
      return;
    }

    std::vector<TH1D*> qh = {
      h_ptRatio, h_ptRatio_invalid, h_ptRatio_lo, h_ptRatio_invalid_lo, h_vz_default, h_vz, h_vzDiff, h_deta,
      h_dphi, h_dR, h_emfrac, h_emfrac_lo, h_emfrac_alljet_hi, h_emfrac_alljet_lo,
      h_emfrac_alljet_novz_hi, h_emfrac_alljet_novz_lo, h_calibRaw_valid, h_calibRaw_invalid,
      h_calibRaw_valid_lo, h_calibRaw_invalid_lo
    };
    for (TH1D* h : qh) {
      h->SetDirectory(nullptr);
      const double intg = h->Integral();
      if (intg > 0.0) h->Scale(1.0 / intg);
    }

    const double posx_l = 0.18;
    const double posx_r = posx_l + 0.26;
    const double posy   = 0.84;
    const double ydiff  = 0.052;
    auto drawQaLeft = [&]() {
      int iline = 0;
      drawText("#it{#bf{sPHENIX}} Internal", posx_l, posy - iline*ydiff, 1, 20); ++iline;
      drawText("p+p #sqrt{s} = 200 GeV",     posx_l, posy - iline*ydiff, 1, 20); ++iline;
      drawText("|#eta^{jet}| < 0.7",         posx_l, posy - iline*ydiff, 1, 18); ++iline;
      drawText("anti-k_{t} R=0.4",           posx_l, posy - iline*ydiff, 1, 18); ++iline;
    };
    auto drawQaSelection = [&]() {
      drawSelectionLabel(sel, posx_l, posy - 4*ydiff);
    };
    auto drawQaRight = [&](const char* line2, const char* line3, const char* line4 = nullptr) {
      int iline = 0;
      drawText("v_{z} 0mrad weight", posx_r, posy - iline*ydiff, 1, 18); ++iline;
      drawText(line2,                posx_r, posy - iline*ydiff, 1, 18); ++iline;
      drawText(line3,                posx_r, posy - iline*ydiff, 1, 18); ++iline;
      if (line4) drawText(line4,     posx_r, posy - iline*ydiff, 1, 18);
    };

    styleHist(h_ptRatio,            kBlue+1);
    styleHist(h_ptRatio_invalid,    kRed+1);
    styleHist(h_ptRatio_lo,         kBlue+1, 2);
    styleHist(h_ptRatio_invalid_lo, kRed+1, 2);
    {
      TCanvas* c = makePad("c_ptRatio");
      h_ptRatio->SetMaximum(std::max({h_ptRatio->GetMaximum(), h_ptRatio_invalid->GetMaximum(),
                                      h_ptRatio_lo->GetMaximum(), h_ptRatio_invalid_lo->GetMaximum()}) * 1.4);
      h_ptRatio->SetMinimum(0.0);
      h_ptRatio->GetXaxis()->SetRangeUser(0.0, 4.0);
      h_ptRatio->GetXaxis()->SetTitle("p_{T}^{reco calib.} / p_{T}^{truth}");
      h_ptRatio->GetXaxis()->SetTitleOffset(1.15);
      h_ptRatio->GetXaxis()->CenterTitle();
      h_ptRatio->GetYaxis()->SetTitle("Normalized counts");
      h_ptRatio->GetYaxis()->CenterTitle();
      h_ptRatio->Draw("HIST");
      h_ptRatio_invalid->Draw("HIST same");
      h_ptRatio_lo->Draw("HIST same");
      h_ptRatio_invalid_lo->Draw("HIST same");
      TLegend* leg = new TLegend(0.58, 0.60, 0.92, 0.78);
      SetLegendStyle(leg);
      leg->AddEntry(h_ptRatio,            "Valid v_{z},    p_{T}^{calib.} > 50 GeV", "l");
      leg->AddEntry(h_ptRatio_invalid,    "No reco v_{z},  p_{T}^{calib.} > 50 GeV", "l");
      leg->AddEntry(h_ptRatio_lo,         "Valid v_{z},    p_{T}^{calib.} < 40 GeV", "l");
      leg->AddEntry(h_ptRatio_invalid_lo, "No reco v_{z},  p_{T}^{calib.} < 40 GeV", "l");
      leg->Draw("same");
      drawQaLeft();
      drawQaSelection();
      drawQaRight("jet20, leading jet", "", nullptr);
      c->SaveAs(Form("spectraQA_%sptRatio_jet20.pdf", sel.fileTag));
      delete c;
    }

    styleHist(h_vzDiff, kRed+1);
    {
      TCanvas* c = makePad("c_vzDiff");
      h_vzDiff->SetMaximum(h_vzDiff->GetMaximum() * 1.4);
      h_vzDiff->SetMinimum(0.0);
      h_vzDiff->GetXaxis()->SetRangeUser(-100.0, 100.0);
      h_vzDiff->GetXaxis()->SetTitle("v_{z}^{reco} - v_{z}^{truth} [cm]");
      h_vzDiff->GetXaxis()->SetTitleOffset(1.15);
      h_vzDiff->GetXaxis()->CenterTitle();
      h_vzDiff->GetYaxis()->SetTitle("Normalized counts");
      h_vzDiff->GetYaxis()->CenterTitle();
      h_vzDiff->Draw("HIST");
      drawQaLeft();
      drawQaSelection();
      drawQaRight("valid reco v_{z}", "jet20", "p_{T}^{reco calib.} > 50 GeV");
      c->SaveAs(Form("spectraQA_%svzDiff_jet20.pdf", sel.fileTag));
      delete c;
    }

    styleHist(h_vz_default, kBlack);
    styleHist(h_vz, kRed+1);
    h_vz->Rebin(6);
    { double w = h_vz_default->Integral("width"); if (w > 0.0) h_vz_default->Scale(1.0/w); }
    { double w = h_vz->Integral("width");         if (w > 0.0) h_vz->Scale(1.0/w); }
    {
      TCanvas* c = makePad("c_vz");
      h_vz_default->SetMaximum(std::max(h_vz_default->GetMaximum(), h_vz->GetMaximum()) * 1.4);
      h_vz_default->SetMinimum(0.0);
      h_vz_default->GetXaxis()->SetRangeUser(-150.0, 150.0);
      h_vz_default->GetXaxis()->SetTitle("v_{z}^{reco} [cm]");
      h_vz_default->GetXaxis()->SetTitleOffset(1.15);
      h_vz_default->GetXaxis()->CenterTitle();
      h_vz_default->GetYaxis()->SetTitle("Normalized counts");
      h_vz_default->GetYaxis()->CenterTitle();
      h_vz_default->Draw("HIST");
      h_vz->Draw("HIST same");
      TLegend* leg = new TLegend(0.59, 0.72, 0.93, 0.82);
      SetLegendStyle(leg);
      leg->AddEntry(h_vz_default, "All",                           "l");
      leg->AddEntry(h_vz,         "p_{T}^{reco calib.} > 50 GeV", "l");
      leg->Draw("same");
      drawQaLeft();
      drawQaSelection();
      drawQaRight("valid reco v_{z}", "jet20");
      c->SaveAs(Form("spectraQA_%svz_jet20.pdf", sel.fileTag));
      delete c;
    }

    auto drawQaLabels = [&]() {
      drawQaLeft();
      drawQaSelection();
      drawQaRight("valid reco v_{z}", "jet20", "p_{T}^{reco calib.} > 50 GeV");
    };
    auto drawQaLabelsNoPt = [&]() {
      drawQaLeft();
      drawQaSelection();
      drawQaRight("valid reco v_{z}", "jet20");
    };

    styleHist(h_deta, kGreen+2);
    { TCanvas* c = makePad("c_deta"); h_deta->SetMaximum(h_deta->GetMaximum()*1.4); h_deta->SetMinimum(0.0); h_deta->GetXaxis()->SetTitle("#eta^{reco} - #eta^{truth}"); h_deta->GetXaxis()->SetTitleOffset(1.15); h_deta->GetXaxis()->CenterTitle(); h_deta->GetYaxis()->SetTitle("Normalized counts"); h_deta->GetYaxis()->CenterTitle(); h_deta->Draw("HIST"); drawQaLabels(); c->SaveAs(Form("spectraQA_%sdeta_jet20.pdf", sel.fileTag)); delete c; }
    styleHist(h_dphi, kOrange+7);
    { TCanvas* c = makePad("c_dphi"); h_dphi->SetMaximum(h_dphi->GetMaximum()*1.4); h_dphi->SetMinimum(0.0); h_dphi->GetXaxis()->SetTitle("#phi^{reco} - #phi^{truth}"); h_dphi->GetXaxis()->SetTitleOffset(1.15); h_dphi->GetXaxis()->CenterTitle(); h_dphi->GetYaxis()->SetTitle("Normalized counts"); h_dphi->GetYaxis()->CenterTitle(); h_dphi->Draw("HIST"); drawQaLabels(); c->SaveAs(Form("spectraQA_%sdphi_jet20.pdf", sel.fileTag)); delete c; }
    styleHist(h_dR, kViolet+1);
    { TCanvas* c = makePad("c_dR"); h_dR->SetMaximum(h_dR->GetMaximum()*1.4); h_dR->SetMinimum(0.0); h_dR->GetXaxis()->SetTitle("#DeltaR(reco, truth)"); h_dR->GetXaxis()->SetTitleOffset(1.15); h_dR->GetXaxis()->CenterTitle(); h_dR->GetYaxis()->SetTitle("Normalized counts"); h_dR->GetYaxis()->CenterTitle(); h_dR->Draw("HIST"); drawQaLabels(); c->SaveAs(Form("spectraQA_%sdR_jet20.pdf", sel.fileTag)); delete c; }

    styleHist(h_emfrac, kBlue+1);
    styleHist(h_emfrac_lo, kRed+1);
    {
      TCanvas* c = makePad("c_emfrac");
      h_emfrac->SetMaximum(std::max(h_emfrac->GetMaximum(), h_emfrac_lo->GetMaximum()) * 1.4);
      h_emfrac->SetMinimum(0.0);
      h_emfrac->GetXaxis()->SetTitle("EMCal fraction");
      h_emfrac->GetXaxis()->SetTitleOffset(1.15);
      h_emfrac->GetXaxis()->CenterTitle();
      h_emfrac->GetYaxis()->SetTitle("Normalized counts");
      h_emfrac->GetYaxis()->CenterTitle();
      h_emfrac->Draw("HIST");
      h_emfrac_lo->Draw("HIST same");
      TLegend* leg = new TLegend(0.44, 0.52, 0.63, 0.62);
      SetLegendStyle(leg);
      leg->AddEntry(h_emfrac,    "p_{T}^{reco calib.} > 50 GeV", "l");
      leg->AddEntry(h_emfrac_lo, "p_{T}^{reco calib.} < 40 GeV", "l");
      leg->Draw("same");
      drawQaLabelsNoPt();
      c->SaveAs(Form("spectraQA_%semfrac_jet20.pdf", sel.fileTag));
      delete c;
    }

    styleHist(h_emfrac_alljet_hi, kBlue+1);
    styleHist(h_emfrac_alljet_lo, kRed+1);
    {
      TCanvas* c = makePad("c_emfrac_alljet");
      h_emfrac_alljet_hi->SetMaximum(std::max(h_emfrac_alljet_hi->GetMaximum(), h_emfrac_alljet_lo->GetMaximum()) * 1.4);
      h_emfrac_alljet_hi->SetMinimum(0.0);
      h_emfrac_alljet_hi->GetXaxis()->SetTitle("EMCal fraction");
      h_emfrac_alljet_hi->GetXaxis()->SetTitleOffset(1.15);
      h_emfrac_alljet_hi->GetXaxis()->CenterTitle();
      h_emfrac_alljet_hi->GetYaxis()->SetTitle("Normalized counts");
      h_emfrac_alljet_hi->GetYaxis()->CenterTitle();
      h_emfrac_alljet_hi->Draw("HIST");
      h_emfrac_alljet_lo->Draw("HIST same");
      TLegend* leg = new TLegend(0.44, 0.52, 0.63, 0.62);
      SetLegendStyle(leg);
      leg->AddEntry(h_emfrac_alljet_hi, "p_{T}^{reco calib.} > 50 GeV", "l");
      leg->AddEntry(h_emfrac_alljet_lo, "p_{T}^{reco calib.} < 40 GeV", "l");
      leg->Draw("same");
      drawQaLabelsNoPt();
      c->SaveAs(Form("spectraQA_%semfrac_alljet_jet20.pdf", sel.fileTag));
      delete c;
    }

    styleHist(h_emfrac_alljet_novz_hi, kBlue+1);
    styleHist(h_emfrac_alljet_novz_lo, kRed+1);
    {
      TCanvas* c = makePad("c_emfrac_alljet_novz");
      h_emfrac_alljet_novz_hi->SetMaximum(std::max(h_emfrac_alljet_novz_hi->GetMaximum(), h_emfrac_alljet_novz_lo->GetMaximum()) * 1.4);
      h_emfrac_alljet_novz_hi->SetMinimum(0.0);
      h_emfrac_alljet_novz_hi->GetXaxis()->SetTitle("EMCal fraction");
      h_emfrac_alljet_novz_hi->GetXaxis()->SetTitleOffset(1.15);
      h_emfrac_alljet_novz_hi->GetXaxis()->CenterTitle();
      h_emfrac_alljet_novz_hi->GetYaxis()->SetTitle("Normalized counts");
      h_emfrac_alljet_novz_hi->GetYaxis()->CenterTitle();
      h_emfrac_alljet_novz_hi->Draw("HIST");
      h_emfrac_alljet_novz_lo->Draw("HIST same");
      TLegend* leg = new TLegend(0.44, 0.52, 0.63, 0.62);
      SetLegendStyle(leg);
      leg->AddEntry(h_emfrac_alljet_novz_hi, "p_{T}^{reco calib.} > 50 GeV", "l");
      leg->AddEntry(h_emfrac_alljet_novz_lo, "p_{T}^{reco calib.} < 40 GeV", "l");
      leg->Draw("same");
      drawQaLeft();
      drawQaSelection();
      drawQaRight("no reco v_{z} found", "jet20");
      c->SaveAs(Form("spectraQA_%semfrac_alljet_novz_jet20.pdf", sel.fileTag));
      delete c;
    }

    for (const char* sname : { "jet30", "jet40" }) {
      TH1D* hhi    = static_cast<TH1D*>(fin->Get(Form("h_%s%s_emfrac_alljet_hi",       sel.histTag, sname)));
      TH1D* hlo    = static_cast<TH1D*>(fin->Get(Form("h_%s%s_emfrac_alljet_lo",       sel.histTag, sname)));
      TH1D* hnvhi  = static_cast<TH1D*>(fin->Get(Form("h_%s%s_emfrac_alljet_novz_hi",  sel.histTag, sname)));
      TH1D* hnvlo  = static_cast<TH1D*>(fin->Get(Form("h_%s%s_emfrac_alljet_novz_lo",  sel.histTag, sname)));
      if (!hhi || !hlo || !hnvhi || !hnvlo) {
        std::cerr << "Missing emfrac_alljet histograms for " << sname << "\n"; continue;
      }
      const char* hiLabel = (strcmp(sname, "jet30") == 0) ? "p_{T}^{reco calib.} > 65 GeV"
                                                           : "p_{T}^{reco calib.} > 70 GeV";
      for (TH1D* h : {hhi, hlo, hnvhi, hnvlo}) { h->SetDirectory(nullptr); const double intg = h->Integral(); if (intg > 0.0) h->Scale(1.0/intg); }
      styleHist(hhi,   kBlue+1); styleHist(hlo,   kRed+1);
      styleHist(hnvhi, kBlue+1); styleHist(hnvlo, kRed+1);
      {
        TCanvas* c = makePad(Form("c_emfrac_alljet_%s", sname));
        hhi->SetMaximum(std::max(hhi->GetMaximum(), hlo->GetMaximum()) * 1.4);
        hhi->SetMinimum(0.0);
        hhi->GetXaxis()->SetTitle("EMCal fraction"); hhi->GetXaxis()->SetTitleOffset(1.15); hhi->GetXaxis()->CenterTitle();
        hhi->GetYaxis()->SetTitle("Normalized counts"); hhi->GetYaxis()->CenterTitle();
        hhi->Draw("HIST"); hlo->Draw("HIST same");
        TLegend* leg = new TLegend(0.44, 0.52, 0.63, 0.62); SetLegendStyle(leg);
        leg->AddEntry(hhi, hiLabel, "l");
        leg->AddEntry(hlo, "p_{T}^{reco calib.} < 40 GeV", "l");
        leg->Draw("same");
        drawQaLeft(); drawQaSelection(); drawQaRight("valid reco v_{z}", sname);
        c->SaveAs(Form("spectraQA_%semfrac_alljet_%s.pdf", sel.fileTag, sname));
        std::cout << "draw_spectraQA: done -> spectraQA_" << sel.fileTag << "emfrac_alljet_" << sname << ".pdf\n";
        delete c;
      }
      {
        TCanvas* c = makePad(Form("c_emfrac_alljet_novz_%s", sname));
        hnvhi->SetMaximum(std::max(hnvhi->GetMaximum(), hnvlo->GetMaximum()) * 1.4);
        hnvhi->SetMinimum(0.0);
        hnvhi->GetXaxis()->SetTitle("EMCal fraction"); hnvhi->GetXaxis()->SetTitleOffset(1.15); hnvhi->GetXaxis()->CenterTitle();
        hnvhi->GetYaxis()->SetTitle("Normalized counts"); hnvhi->GetYaxis()->CenterTitle();
        hnvhi->Draw("HIST"); hnvlo->Draw("HIST same");
        TLegend* leg = new TLegend(0.44, 0.52, 0.63, 0.62); SetLegendStyle(leg);
        leg->AddEntry(hnvhi, hiLabel, "l");
        leg->AddEntry(hnvlo, "p_{T}^{reco calib.} < 40 GeV", "l");
        leg->Draw("same");
        drawQaLeft(); drawQaSelection(); drawQaRight("no reco v_{z} found", sname);
        c->SaveAs(Form("spectraQA_%semfrac_alljet_novz_%s.pdf", sel.fileTag, sname));
        std::cout << "draw_spectraQA: done -> spectraQA_" << sel.fileTag << "emfrac_alljet_novz_" << sname << ".pdf\n";
        delete c;
      }
    }

    styleHist(h_calibRaw_valid, kBlue+1);
    styleHist(h_calibRaw_invalid, kRed+1);
    styleHist(h_calibRaw_valid_lo, kBlue+1, 2);
    styleHist(h_calibRaw_invalid_lo, kRed+1, 2);
    {
      TCanvas* c = makePad("c_calibRaw");
      h_calibRaw_valid->SetMaximum(std::max({h_calibRaw_valid->GetMaximum(), h_calibRaw_invalid->GetMaximum(),
                                             h_calibRaw_valid_lo->GetMaximum(), h_calibRaw_invalid_lo->GetMaximum()}) * 1.4);
      h_calibRaw_valid->SetMinimum(0.0);
      h_calibRaw_valid->GetXaxis()->SetTitle("p_{T}^{reco calib.} / p_{T}^{reco raw}");
      h_calibRaw_valid->GetXaxis()->SetTitleOffset(1.15);
      h_calibRaw_valid->GetXaxis()->CenterTitle();
      h_calibRaw_valid->GetYaxis()->SetTitle("Normalized counts");
      h_calibRaw_valid->GetYaxis()->CenterTitle();
      h_calibRaw_valid->Draw("HIST");
      h_calibRaw_invalid->Draw("HIST same");
      h_calibRaw_valid_lo->Draw("HIST same");
      h_calibRaw_invalid_lo->Draw("HIST same");
      TLegend* leg = new TLegend(0.45, 0.54, 0.92, 0.72);
      SetLegendStyle(leg);
      leg->AddEntry(h_calibRaw_valid,      "Valid v_{z},    p_{T}^{calib.} > 50 GeV", "l");
      leg->AddEntry(h_calibRaw_invalid,    "No reco v_{z},  p_{T}^{calib.} > 50 GeV", "l");
      leg->AddEntry(h_calibRaw_valid_lo,   "Valid v_{z},    p_{T}^{calib.} < 40 GeV", "l");
      leg->AddEntry(h_calibRaw_invalid_lo, "No reco v_{z},  p_{T}^{calib.} < 40 GeV", "l");
      leg->Draw("same");
      drawQaLeft();
      drawQaSelection();
      drawQaRight("jet20", "", nullptr);
      c->SaveAs(Form("spectraQA_%scalibRaw_jet20.pdf", sel.fileTag));
      delete c;
    }
  }

  fin->Close();
}
