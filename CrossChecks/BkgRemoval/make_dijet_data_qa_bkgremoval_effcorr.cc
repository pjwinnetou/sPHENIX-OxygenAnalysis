#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TKey.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TPad.h"
#include "TStyle.h"
#include "TTree.h"

#include "../../Headers/basicplotutils.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"


static const int kNQaSelections = nCentBins + 1;

static const char* qa_label_br(const int isel)
{
  return (isel == 0) ? "all" : Form("cent%d", isel - 1);
}

static const char* eff_suffix_br(const int isel)
{
  return (isel == 0) ? "" : Form("_cent%d", isel - 1);
}

// Returns the centrality row index used by the window-method purity grid for a
// given selection index in this macro: isel=0 -> inclusive ("all", row 4),
// isel=1..4 -> cent0..cent3 (rows 0..3). This matches the convention in
// make_bkgremoved_input.cc.
static int bkg_cent_row_for(const int isel)
{
  if (isel == 0) return 4;          // all
  return isel - 1;                  // cent0..cent3 -> 0..3
}

static TH1D* get_clone_br(TFile* fin, const char* name, const char* clone_name)
{
  if (!fin) return nullptr;
  TH1D* h = static_cast<TH1D*>(fin->Get(name));
  if (!h) return nullptr;
  TH1D* out = static_cast<TH1D*>(h->Clone(clone_name));
  out->SetDirectory(nullptr);
  return out;
}

static void multiply_by_purity_br(TH1D* h, TH1D* hpurity)
{
  if (!h || !hpurity) return;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
    const double x = h->GetBinCenter(ib);
    const int pbin = hpurity->FindBin(x);
    const double y = h->GetBinContent(ib);
    const double ey = h->GetBinError(ib);
    const double p = hpurity->GetBinContent(pbin);
    const double ep = hpurity->GetBinError(pbin);
    h->SetBinContent(ib, y * p);
    h->SetBinError(ib, std::hypot(ey * p, y * ep));
  }
}

// Apply the window-method (subtrac) purity row as a multiplicative bkg-removal
// factor, using the same pt-binning mapping as make_bkgremoved_input.cc.
static void multiply_by_bkgremoval_br(TH1D* h,
                                      const std::vector<double>& pur_row,
                                      const std::vector<double>& pur_err_row)
{
  if (!h) return;
  if (h->GetSumw2N() == 0) h->Sumw2();
  const int n_pt = n_ptbinjet_jettrig_calib;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
    const double xc = h->GetBinCenter(ib);
    int ip = -1;
    for (int p = 0; p < n_pt; ++p) {
      if (xc >= ptbinjet_calib_jettrig[p] && xc < ptbinjet_calib_jettrig[p + 1]) { ip = p; break; }
    }
    if (ip < 0) continue;
    const double f  = pur_row[ip];
    const double ef = pur_err_row[ip];
    const double y  = h->GetBinContent(ib);
    const double ey = h->GetBinError(ib);
    h->SetBinContent(ib, y * f);
    h->SetBinError(ib, std::hypot(ey * f, y * ef));
  }
}

static void divide_by_efficiency_br(TH1D* h, TH1D* heff)
{
  if (!h || !heff) return;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
    const double x = h->GetBinCenter(ib);
    const int ebin = heff->FindBin(x);
    const double y = h->GetBinContent(ib);
    const double ey = h->GetBinError(ib);
    const double e = heff->GetBinContent(ebin);
    const double ee = heff->GetBinError(ebin);
    if (e <= 0.0) {
      h->SetBinContent(ib, 0.0);
      h->SetBinError(ib, 0.0);
      continue;
    }
    const double yc = y / e;
    const double rel = std::hypot(ey > 0.0 ? ey / y : 0.0, ee / e);
    h->SetBinContent(ib, yc);
    h->SetBinError(ib, std::abs(yc) * rel);
  }
}

static void style_hist_br(TH1D* h, int color_, int marker)
{
  h->SetLineColor(color_);
  h->SetMarkerColor(color_);
  h->SetMarkerStyle(marker);
  h->SetMarkerSize(0.95);
  h->SetLineWidth(2);
}

static void draw_compare_pdf_br(const char* pdf_name,
                                const char* title_text,
                                TH1D* h0,
                                TH1D* h1,
                                const bool use_logy,
                                const char* ytitle,
                                int icent)
{
  TCanvas* c = new TCanvas("c_compare_bkgremoval_effcorr", "", 700, 800);
  TPad* pad1 = new TPad("pad1_br", "", 0.0, 0.30, 1.0, 1.0);
  TPad* pad2 = new TPad("pad2_br", "", 0.0, 0.0, 1.0, 0.30);
  pad1->SetLeftMargin(0.13);
  pad1->SetRightMargin(0.05);
  pad1->SetBottomMargin(0.02);
  pad1->SetTopMargin(0.08);
  pad1->SetTicks(1, 1);
  if (use_logy) pad1->SetLogy();
  pad2->SetLeftMargin(0.13);
  pad2->SetRightMargin(0.05);
  pad2->SetBottomMargin(0.30);
  pad2->SetTopMargin(0.02);
  pad2->SetTicks(1, 1);
  pad2->SetGridy();
  pad1->Draw();
  pad2->Draw();

  TH1D* hnodijet = static_cast<TH1D*>(h0->Clone("draw_br_dijet0"));
  TH1D* hdijet   = static_cast<TH1D*>(h1->Clone("draw_br_dijet1"));
  TH1D* ratio    = static_cast<TH1D*>(h1->Clone("draw_br_ratio"));
  hnodijet->SetDirectory(nullptr);
  hdijet->SetDirectory(nullptr);
  ratio->SetDirectory(nullptr);
  style_hist_br(hnodijet, kBlack,   kFullCircle);
  style_hist_br(hdijet,   kRed + 1, kFullSquare);
  style_hist_br(ratio,    kBlack,   kFullCircle);
  hnodijet->SetStats(0);
  hdijet->SetStats(0);
  ratio->SetStats(0);

  pad1->cd();
  hnodijet->SetTitle("");
  hnodijet->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  hnodijet->GetYaxis()->SetTitle(ytitle);
  hnodijet->GetXaxis()->CenterTitle();
  hnodijet->GetYaxis()->CenterTitle();
  hnodijet->GetXaxis()->SetLabelSize(0.0);
  hnodijet->GetXaxis()->SetTitleSize(0.0);

  double ymax = std::max(hnodijet->GetMaximum(), hdijet->GetMaximum());
  double ymin = 1e30;
  for (TH1D* h : {hnodijet, hdijet}) {
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double y = h->GetBinContent(ib);
      if (y > 0.0) ymin = std::min(ymin, y);
    }
  }
  if (ymax <= 0.0) ymax = 1.0;
  if (ymin > 1e20) ymin = 1e-3;
  if (use_logy) hnodijet->GetYaxis()->SetRangeUser(std::max(1e-6, 0.5 * ymin), 30.0 * ymax);
  else hnodijet->GetYaxis()->SetRangeUser(0.0, 1.35 * ymax);

  hnodijet->Draw("EP");
  hdijet->Draw("EP SAME");

  TLegend* leg = new TLegend(0.34, 0.72, 0.68, 0.87);
  SetLegendStyle(leg);
  leg->AddEntry(hnodijet, "No dijet cut", "EP");
  leg->AddEntry(hdijet,   "Dijet cut",    "EP");
  leg->Draw("same");

  double sphenixposx = 0.63;
  double sphenixposy = 0.87;
  double sphenix_ydiff = 0.07;
  double xpos2d = 0.63;
  double ypos2d = 0.70;
  double ydiff2d = 0.06;

  drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
  drawText(title_text, xpos2d, ypos2d, 1, 18);
  const char* cent_text = (icent == 0) ? "0-100%" : cent_str[icent - 1].c_str();
  drawText(cent_text, xpos2d, ypos2d - ydiff2d, 1, 18);
  drawText("|#eta^{jet}| < 0.7",  xpos2d, ypos2d - ydiff2d * 2, 1, 18);
  drawText("anti-k_{t} R=0.4",    xpos2d, ypos2d - ydiff2d * 3, 1, 18);
  drawText("no dijet bkg. removed", xpos2d, ypos2d - ydiff2d * 4, 1, 18);

  pad2->cd();
  ratio->Divide(hnodijet);
  ratio->SetTitle("");
  ratio->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  ratio->GetYaxis()->SetTitle("Dijet / No dijet");
  ratio->GetXaxis()->CenterTitle();
  ratio->GetYaxis()->CenterTitle();
  ratio->GetXaxis()->SetTitleSize(0.11);
  ratio->GetXaxis()->SetLabelSize(0.10);
  ratio->GetYaxis()->SetTitleSize(0.09);
  ratio->GetYaxis()->SetLabelSize(0.08);
  ratio->GetYaxis()->SetTitleOffset(0.7);
  ratio->GetYaxis()->SetNdivisions(505);
  ratio->GetYaxis()->SetRangeUser(0.6, 1.4);
  ratio->Draw("EP");

  TLine* line = new TLine(ratio->GetXaxis()->GetXmin(), 1.0, ratio->GetXaxis()->GetXmax(), 1.0);
  line->SetLineStyle(2);
  line->Draw("same");

  c->SaveAs(pdf_name);
  delete line;
  delete leg;
  delete hnodijet;
  delete hdijet;
  delete ratio;
  delete pad1;
  delete pad2;
  delete c;
}

void make_dijet_data_qa_bkgremoval_effcorr()
{
  gStyle->SetOptStat(0);

  // ---- Load window-method (subtrac) purity grid from BkgPurity ----
  const char* pur_path = "../../BkgPurity/bkgpurity_fit_isMB0.root";
  TFile* fpur = TFile::Open(pur_path, "READ");
  if (!fpur || fpur->IsZombie()) {
    std::cerr << "make_dijet_data_qa_bkgremoval_effcorr: cannot open " << pur_path << std::endl;
    return;
  }
  TTree* tw = static_cast<TTree*>(fpur->Get("t_method_window"));
  if (!tw) {
    std::cerr << "make_dijet_data_qa_bkgremoval_effcorr: no t_method_window in " << pur_path << std::endl;
    return;
  }

  // icent: 0..3 = cent0..cent3, 4 = inclusive (all). ipt: 0..n_pt-1.
  const int n_cent = nCentBins + 1;
  const int n_pt   = n_ptbinjet_jettrig_calib;
  std::vector<std::vector<double>> br_purity    (n_cent, std::vector<double>(n_pt, 1.0));
  std::vector<std::vector<double>> br_purity_err(n_cent, std::vector<double>(n_pt, 0.0));

  {
    int   ipt = 0, icent = 0, ok = 0;
    float pt_lo = 0.f, pt_hi = 0.f, pur = 0.f, pur_err = 0.f;
    tw->SetBranchAddress("ipt",        &ipt);
    tw->SetBranchAddress("icent",      &icent);
    tw->SetBranchAddress("pt_lo",      &pt_lo);
    tw->SetBranchAddress("pt_hi",      &pt_hi);
    tw->SetBranchAddress("purity",     &pur);
    tw->SetBranchAddress("purity_err", &pur_err);
    tw->SetBranchAddress("fit_ok",     &ok);
    for (Long64_t i = 0; i < tw->GetEntries(); ++i) {
      tw->GetEntry(i);
      if (!ok) continue;
      if (icent < 0 || icent >= n_cent) continue;
      if (ipt   < 0 || ipt   >= n_pt)   continue;
      br_purity    [icent][ipt] = pur;
      br_purity_err[icent][ipt] = pur_err;
    }
  }

  // ---- Open efficiency file (shared by both dijet selections) ----
  TFile* feff = TFile::Open("../../Corrections/comparison_dijet_eff.root", "READ");
  if (!feff || feff->IsZombie()) {
    std::cerr << "make_dijet_data_qa_bkgremoval_effcorr: failed to open ../../Corrections/comparison_dijet_eff.root" << std::endl;
    return;
  }

  TH1D* hpur_br_corr        [2][kNQaSelections] = {};
  TH1D* heffreco            [2][kNQaSelections] = {};
  TH1D* hpur_br_corr_effcorr[2][kNQaSelections] = {};

  for (int dijet = 0; dijet < 2; ++dijet) {
    TFile* fdata = TFile::Open(
        Form("../../HistMaker/inputdatarecohist_jet_isMB0_dijet%d.root", dijet), "READ");
    TFile* funfold = TFile::Open(
        Form("../../Unfolding/unfolding_output_dijet%d_ptrecoweight0.root", dijet), "READ");
    if (!fdata || fdata->IsZombie() || !funfold || funfold->IsZombie()) {
      std::cerr << "make_dijet_data_qa_bkgremoval_effcorr: failed to open dijet" << dijet
                << " inputs" << std::endl;
      return;
    }

    const char* eff_base = (dijet == 0) ? "h_efficiency_reco_inclusive" : "h_efficiency_reco_dijet";

    for (int isel = 0; isel < kNQaSelections; ++isel) {
      const std::string raw_name    = (isel == 0)
          ? "h_sub_jet_pt_calib_cent_all_raw"
          : Form("h_sub_jet_pt_calib_cent_%d_raw", isel - 1);
      const std::string purity_name = (isel == 0)
          ? "h_purity_nominal"
          : Form("h_purity_cent%d_nominal", isel - 1);
      const std::string eff_name    = Form("%s%s", eff_base, eff_suffix_br(isel));

      TH1D* hraw    = get_clone_br(fdata,   raw_name.c_str(),
                                   Form("hraw_br_dijet%d_%s",    dijet, qa_label_br(isel)));
      TH1D* hpurity = get_clone_br(funfold, purity_name.c_str(),
                                   Form("hpurity_br_dijet%d_%s", dijet, qa_label_br(isel)));
      heffreco[dijet][isel] = get_clone_br(
          feff, eff_name.c_str(),
          Form("heffreco_br_dijet%d_%s", dijet, qa_label_br(isel)));

      if (!hraw || !hpurity || !heffreco[dijet][isel]) {
        std::cerr << "make_dijet_data_qa_bkgremoval_effcorr: missing input for dijet" << dijet
                  << " " << qa_label_br(isel) << " (raw/purity/eff)" << std::endl;
        return;
      }

      // Step 1: raw x nominal purity.
      hpur_br_corr[dijet][isel] = static_cast<TH1D*>(
          hraw->Clone(Form("hpur_br_corr_dijet%d_%s", dijet, qa_label_br(isel))));
      hpur_br_corr[dijet][isel]->SetDirectory(nullptr);
      multiply_by_purity_br(hpur_br_corr[dijet][isel], hpurity);

      // Step 2: multiply by window-method bkg-removal purity row.
      // Only the no-dijet (dijet==0) leg gets bkg removal; the dijet leg is
      // left unchanged (matches the nominal pipeline where make_bkgremoved_input.cc
      // only produces a bkg-removed dijet0 file).
      if (dijet == 0) {
        const int ic_row = bkg_cent_row_for(isel);
        multiply_by_bkgremoval_br(hpur_br_corr[dijet][isel],
                                  br_purity[ic_row], br_purity_err[ic_row]);
      }

      // Step 3: divide by reco-level efficiency.
      hpur_br_corr_effcorr[dijet][isel] = static_cast<TH1D*>(
          hpur_br_corr[dijet][isel]->Clone(
              Form("hpur_br_corr_effcorr_dijet%d_%s", dijet, qa_label_br(isel))));
      hpur_br_corr_effcorr[dijet][isel]->SetDirectory(nullptr);
      divide_by_efficiency_br(hpur_br_corr_effcorr[dijet][isel], heffreco[dijet][isel]);

      delete hraw;
      delete hpurity;
    }

    funfold->Close();
    fdata->Close();
  }
  feff->Close();
  fpur->Close();

  TFile* fout = TFile::Open("dijet_data_qa_bkgremoval_effcorr.root", "RECREATE");
  for (int dijet = 0; dijet < 2; ++dijet) {
    for (int isel = 0; isel < kNQaSelections; ++isel) {
      hpur_br_corr[dijet][isel]->Write();
      heffreco[dijet][isel]->Write();
      hpur_br_corr_effcorr[dijet][isel]->Write();
    }
  }
  fout->Close();

  for (int isel = 0; isel < kNQaSelections; ++isel) {
    draw_compare_pdf_br(
        Form("c_dijet_data_compare_purity_bkgremoval_effcorr_%d.pdf", isel),
        "Raw #kern[-0.64]{#times} purity / efficiency",
        hpur_br_corr_effcorr[0][isel],
        hpur_br_corr_effcorr[1][isel],
        true,
        "Counts",
        isel);
  }

  std::cout << "Wrote dijet_data_qa_bkgremoval_effcorr.root and per-selection QA PDFs" << std::endl;
}
