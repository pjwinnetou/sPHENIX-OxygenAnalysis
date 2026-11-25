#include <cmath>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TPad.h"
#include "TStyle.h"

#include "../Headers/basicplotutils.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"


static const int kNQaSelections = nCentBins + 1;

// Multi-radius scope, local to this TU.
static const int   kNR_ec           = 6;
static const char* kJetRSuffix_ec[kNR_ec] = { "r03","r04","r05","r06","r07","r08" };
static const char* kJetRLabel_ec [kNR_ec] = { "0.3","0.4","0.5","0.6","0.7","0.8" };

static const char* qa_label_ec(const int isel)
{
  return (isel == 0) ? "all" : Form("cent%d", isel - 1);
}

static const char* eff_suffix_ec(const int isel)
{
  return (isel == 0) ? "" : Form("_cent%d", isel - 1);
}


static TH1D* get_clone_ec(TFile* fin, const char* name, const char* clone_name)
{
  if (!fin) return nullptr;
  TH1D* h = static_cast<TH1D*>(fin->Get(name));
  if (!h) return nullptr;
  TH1D* out = static_cast<TH1D*>(h->Clone(clone_name));
  out->SetDirectory(nullptr);
  return out;
}

static void multiply_by_purity_ec(TH1D* h, TH1D* hpurity)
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

static void divide_by_efficiency_ec(TH1D* h, TH1D* heff)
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

static void style_hist_ec(TH1D* h, int color_, int marker)
{
  h->SetLineColor(color_);
  h->SetMarkerColor(color_);
  h->SetMarkerStyle(marker);
  h->SetMarkerSize(0.95);
  h->SetLineWidth(2);
}

static void draw_compare_pdf_ec(const char* pdf_name,
                                const char* title_text,
                                TH1D* h0,
                                TH1D* h1,
                                const bool use_logy,
                                const char* ytitle,
                                int icent,
                                const char* r_label)
{
  TCanvas* c = new TCanvas("c_compare_effcorr", "", 700, 800);
  TPad* pad1 = new TPad("pad1_ec", "", 0.0, 0.30, 1.0, 1.0);
  TPad* pad2 = new TPad("pad2_ec", "", 0.0, 0.0, 1.0, 0.30);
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

  TH1D* hnodijet = static_cast<TH1D*>(h0->Clone("draw_ec_dijet0"));
  TH1D* hdijet = static_cast<TH1D*>(h1->Clone("draw_ec_dijet1"));
  TH1D* ratio = static_cast<TH1D*>(h1->Clone("draw_ec_ratio"));
  hnodijet->SetDirectory(nullptr);
  hdijet->SetDirectory(nullptr);
  ratio->SetDirectory(nullptr);
  style_hist_ec(hnodijet, kBlack, kFullCircle);
  style_hist_ec(hdijet, kRed + 1, kFullSquare);
  style_hist_ec(ratio, kBlack, kFullCircle);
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
  leg->AddEntry(hdijet, "Dijet cut", "EP");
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
  drawText("|#eta^{jet}| < 0.7", xpos2d, ypos2d - ydiff2d * 2, 1, 18);
  drawText(Form("R=%s", r_label), xpos2d, ypos2d - ydiff2d * 3, 1, 18);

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
  ratio->GetYaxis()->SetRangeUser(0.0, 1.2);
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

void make_dijet_data_qa_effcorr()
{
  gStyle->SetOptStat(0);

  // [R][dijet][isel]
  TH1D* hpuritycorr[kNR_ec][2][kNQaSelections] = {};
  TH1D* heffreco[kNR_ec][2][kNQaSelections] = {};
  TH1D* hpuritycorr_effcorr[kNR_ec][2][kNQaSelections] = {};

  TFile* feff = TFile::Open("../Corrections/comparison_dijet_eff.root", "READ");
  if (!feff || feff->IsZombie()) {
    std::cerr << "make_dijet_data_qa_effcorr: failed to open ../Corrections/comparison_dijet_eff.root" << std::endl;
    return;
  }

  for (int dijet = 0; dijet < 2; ++dijet) {
    TFile* fdata = TFile::Open(Form("../HistMaker/inputdatarecohist_jet_isMB0_dijet%d.root", dijet), "READ");
    TFile* funfold = TFile::Open(Form("../Unfolding/unfolding_output_dijet%d_ptrecoweight0.root", dijet), "READ");
    if (!fdata || fdata->IsZombie() || !funfold || funfold->IsZombie()) {
      std::cerr << "make_dijet_data_qa_effcorr: failed to open dijet" << dijet << " inputs" << std::endl;
      return;
    }

    const char* eff_base = (dijet == 0) ? "h_efficiency_reco_inclusive" : "h_efficiency_reco_dijet";

    for (int ir = 0; ir < kNR_ec; ++ir) {
      const char* rs = kJetRSuffix_ec[ir];
      for (int isel = 0; isel < kNQaSelections; ++isel) {
        const std::string raw_name = (isel == 0)
            ? Form("h_sub_jet_pt_calib_cent_all_raw_%s", rs)
            : Form("h_sub_jet_pt_calib_cent_%d_raw_%s", isel - 1, rs);
        const std::string purity_name = (isel == 0)
            ? Form("h_purity_nominal_%s", rs)
            : Form("h_purity_cent%d_nominal_%s", isel - 1, rs);
        const std::string eff_name = Form("%s%s_%s", eff_base, eff_suffix_ec(isel), rs);

        TH1D* hraw = get_clone_ec(fdata, raw_name.c_str(),
                                  Form("hraw_ec_dijet%d_%s_%s", dijet, qa_label_ec(isel), rs));
        TH1D* hpurity = get_clone_ec(funfold, purity_name.c_str(),
                                     Form("hpurity_ec_dijet%d_%s_%s", dijet, qa_label_ec(isel), rs));
        heffreco[ir][dijet][isel] = get_clone_ec(feff, eff_name.c_str(),
                                                 Form("heffreco_dijet%d_%s_%s", dijet, qa_label_ec(isel), rs));

        if (!hraw || !hpurity || !heffreco[ir][dijet][isel]) {
          std::cerr << "make_dijet_data_qa_effcorr: missing input for dijet" << dijet
                    << " " << qa_label_ec(isel) << " " << rs
                    << " (raw/purity/eff)" << std::endl;
          return;
        }

        hpuritycorr[ir][dijet][isel] = static_cast<TH1D*>(
            hraw->Clone(Form("hpuritycorr_dijet%d_%s_%s", dijet, qa_label_ec(isel), rs)));
        hpuritycorr[ir][dijet][isel]->SetDirectory(nullptr);
        multiply_by_purity_ec(hpuritycorr[ir][dijet][isel], hpurity);

        hpuritycorr_effcorr[ir][dijet][isel] = static_cast<TH1D*>(
            hpuritycorr[ir][dijet][isel]->Clone(
                Form("hpuritycorr_effcorr_dijet%d_%s_%s", dijet, qa_label_ec(isel), rs)));
        hpuritycorr_effcorr[ir][dijet][isel]->SetDirectory(nullptr);
        divide_by_efficiency_ec(hpuritycorr_effcorr[ir][dijet][isel], heffreco[ir][dijet][isel]);

        delete hraw;
        delete hpurity;
      }
    }

    funfold->Close();
    fdata->Close();
  }
  feff->Close();

  TFile* fout = TFile::Open("dijet_data_qa_effcorr.root", "RECREATE");
  for (int ir = 0; ir < kNR_ec; ++ir) {
    for (int dijet = 0; dijet < 2; ++dijet) {
      for (int isel = 0; isel < kNQaSelections; ++isel) {
        hpuritycorr[ir][dijet][isel]->Write();
        heffreco[ir][dijet][isel]->Write();
        hpuritycorr_effcorr[ir][dijet][isel]->Write();
      }
    }
  }
  fout->Close();

  for (int ir = 0; ir < kNR_ec; ++ir) {
    const char* rs = kJetRSuffix_ec[ir];
    const char* rl = kJetRLabel_ec[ir];
    for (int isel = 0; isel < kNQaSelections; ++isel) {
      draw_compare_pdf_ec(
          Form("c_dijet_data_compare_purity_effcorr_%d_%s.pdf", isel, rs),
          "Raw #kern[-0.64]{#times} purity / efficiency",
          hpuritycorr_effcorr[ir][0][isel],
          hpuritycorr_effcorr[ir][1][isel],
          true,
          "Counts",
          isel,
          rl);
    }
  }

  std::cout << "Wrote dijet_data_qa_effcorr.root and per-R/per-selection QA PDFs" << std::endl;
}
