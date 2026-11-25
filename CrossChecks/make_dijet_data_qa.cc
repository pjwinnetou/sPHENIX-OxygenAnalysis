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

static const int   kNR_qa           = 6;
static const char* kJetRSuffix_qa[kNR_qa] = { "r03","r04","r05","r06","r07","r08" };
static const char* kJetRLabel_qa [kNR_qa] = { "0.3","0.4","0.5","0.6","0.7","0.8" };

const char* qa_label(const int isel)
{
  return (isel == 0) ? "all" : Form("cent%d", isel - 1);
}

const char* qa_text(const int isel)
{
  return (isel == 0) ? "0-100%" : cent_str[isel - 1].c_str();
}


TH1D* get_clone(TFile* fin, const char* name, const char* clone_name)
{
  if (!fin) return nullptr;
  TH1D* h = static_cast<TH1D*>(fin->Get(name));
  if (!h) return nullptr;
  TH1D* out = static_cast<TH1D*>(h->Clone(clone_name));
  out->SetDirectory(nullptr);
  return out;
}

void multiply_reco_hist_by_purity(TH1D* h, TH1D* hpurity)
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

void style_hist(TH1D* h, int color, int marker)
{
  h->SetLineColor(color);
  h->SetMarkerColor(color);
  h->SetMarkerStyle(marker);
  h->SetMarkerSize(0.95);
  h->SetLineWidth(2);
}

void draw_compare_pdf(const char* pdf_name,
                      const char* title_text,
                      TH1D* h0,
                      TH1D* h1,
                      const bool use_logy,
                      const char* ytitle,
                      int icent,
                      const char* r_label)
{
  TCanvas* c = new TCanvas("c_compare", "", 700, 800);
  TPad* pad1 = new TPad("pad1", "", 0.0, 0.30, 1.0, 1.0);
  TPad* pad2 = new TPad("pad2", "", 0.0, 0.0, 1.0, 0.30);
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

  TH1D* hnodijet = static_cast<TH1D*>(h0->Clone("draw_dijet0"));
  TH1D* hdijet = static_cast<TH1D*>(h1->Clone("draw_dijet1"));
  TH1D* ratio = static_cast<TH1D*>(h1->Clone("draw_ratio"));
  hnodijet->SetDirectory(nullptr);
  hdijet->SetDirectory(nullptr);
  ratio->SetDirectory(nullptr);
  style_hist(hnodijet, kBlack, kFullCircle);
  style_hist(hdijet, kRed + 1, kFullSquare);
  style_hist(ratio, kBlack, kFullCircle);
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
  if(icent==0) drawText(Form("%s, 0-100%%", title_text), xpos2d, ypos2d, 1, 18);
  else drawText(Form("%s, %s", title_text, cent_str[icent-1].c_str()), xpos2d, ypos2d, 1, 18);
  drawText("|#eta^{jet}| < 0.7", xpos2d, ypos2d - ydiff2d, 1, 18);
  drawText(Form("R=%s", r_label), xpos2d, ypos2d - ydiff2d*2, 1, 18);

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

void make_dijet_data_qa()
{
  gStyle->SetOptStat(0);

  // [R][dijet][isel] triply-indexed
  TH1D* hraw[kNR_qa][2][kNQaSelections] = {};
  TH1D* hpuritycorr[kNR_qa][2][kNQaSelections] = {};
  TH1D* heff[kNR_qa][2][kNQaSelections] = {};

  for (int dijet = 0; dijet < 2; ++dijet) {
    TFile* fdata = TFile::Open(Form("../HistMaker/inputdatarecohist_jet_isMB0_dijet%d.root", dijet), "READ");
    TFile* funfold = TFile::Open(Form("../Unfolding/unfolding_output_dijet%d_ptrecoweight1.root", dijet), "READ");
    if (!fdata || fdata->IsZombie() || !funfold || funfold->IsZombie()) {
      std::cerr << "Failed to open dijet" << dijet << " inputs" << std::endl;
      return;
    }

    for (int ir = 0; ir < kNR_qa; ++ir) {
      const char* rs = kJetRSuffix_qa[ir];
      for (int isel = 0; isel < kNQaSelections; ++isel) {
        const std::string raw_name = (isel == 0) ? Form("h_sub_jet_pt_calib_cent_all_raw_%s", rs)
                                                 : Form("h_sub_jet_pt_calib_cent_%d_raw_%s", isel - 1, rs);
        const std::string purity_name = (isel == 0) ? Form("h_purity_nominal_%s", rs)
                                                    : Form("h_purity_cent%d_nominal_%s", isel - 1, rs);
        const std::string eff_name = (isel == 0) ? Form("h_efficiency_nominal_%s", rs)
                                                 : Form("h_efficiency_cent%d_nominal_%s", isel - 1, rs);

        hraw[ir][dijet][isel] = get_clone(fdata, raw_name.c_str(),
                                          Form("hraw_dijet%d_%s_%s", dijet, qa_label(isel), rs));
        TH1D* hpurity = get_clone(funfold, purity_name.c_str(),
                                  Form("hpurity_dijet%d_%s_%s", dijet, qa_label(isel), rs));
        heff[ir][dijet][isel] = get_clone(funfold, eff_name.c_str(),
                                          Form("heff_dijet%d_%s_%s", dijet, qa_label(isel), rs));

        if (!hraw[ir][dijet][isel] || !hpurity || !heff[ir][dijet][isel]) {
          std::cerr << "Missing histogram for dijet" << dijet << " " << qa_label(isel)
                    << " " << rs << std::endl;
          return;
        }

        hpuritycorr[ir][dijet][isel] = static_cast<TH1D*>(
            hraw[ir][dijet][isel]->Clone(Form("hpuritycorr_dijet%d_%s_%s", dijet, qa_label(isel), rs)));
        hpuritycorr[ir][dijet][isel]->SetDirectory(nullptr);
        multiply_reco_hist_by_purity(hpuritycorr[ir][dijet][isel], hpurity);
        delete hpurity;
      }
    }

    funfold->Close();
    fdata->Close();
  }

  TFile* fout = TFile::Open("dijet_data_qa.root", "RECREATE");
  for (int ir = 0; ir < kNR_qa; ++ir) {
    for (int dijet = 0; dijet < 2; ++dijet) {
      for (int isel = 0; isel < kNQaSelections; ++isel) {
        hraw[ir][dijet][isel]->Write();
        hpuritycorr[ir][dijet][isel]->Write();
        heff[ir][dijet][isel]->Write();
      }
    }
  }
  fout->Close();

  for (int ir = 0; ir < kNR_qa; ++ir) {
    const char* rs = kJetRSuffix_qa[ir];
    const char* rl = kJetRLabel_qa[ir];
    for (int isel = 0; isel < kNQaSelections; ++isel) {
      draw_compare_pdf(Form("c_dijet_data_compare_raw_%d_%s.pdf", isel, rs),
                       "Raw data",
                       hraw[ir][0][isel], hraw[ir][1][isel], true, "Counts", isel, rl);
      draw_compare_pdf(Form("c_dijet_data_compare_purity_%d_%s.pdf", isel, rs),
                       "Raw x purity",
                       hpuritycorr[ir][0][isel], hpuritycorr[ir][1][isel], true, "Counts", isel, rl);
      draw_compare_pdf(Form("c_dijet_efficiency_compare_%d_%s.pdf", isel, rs),
                       "Efficiency",
                       heff[ir][0][isel], heff[ir][1][isel], false, "Efficiency", isel, rl);
    }
  }

  std::cout << "Wrote dijet_data_qa.root and per-R/per-selection QA PDFs" << std::endl;
}
