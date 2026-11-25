#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace {
const char* kCentLabels[4] = {"0-20%", "20-40%", "40-60%", "60-80%"};

void draw_one(TFile* fin, TFile* fratio, int ipt, int ic, int r,
              const std::string& out_dir, const std::string& emfrac_tag)
{
  const char* rs = kJetRSuffix[r];
  const std::string suf = Form("pt%d_cent%d_%s", ipt, ic, rs);

  TH1D* h_nodijet   = static_cast<TH1D*>(fin->Get(Form("h_nodijet_%s",   suf.c_str())));
  TH1D* h_dijet     = static_cast<TH1D*>(fin->Get(Form("h_dijet_%s",     suf.c_str())));
  TH1D* h_diff_corr = static_cast<TH1D*>(fin->Get(Form("h_diff_corr_%s", suf.c_str())));
  TH1D* h_ratio     = static_cast<TH1D*>(fratio->Get(Form("h_efficiency_reco_ratio_cent%d_%s", ic, rs)));

  if (!h_nodijet || !h_dijet || !h_diff_corr || !h_ratio) {
    std::cerr << "[skip] missing hist for " << suf << "\n";
    return;
  }

  const double pt_lo = ptbinjet_calib_jettrig[ipt];
  const double pt_hi = ptbinjet_calib_jettrig[ipt + 1];
  const double pt_center = 0.5 * (pt_lo + pt_hi);
  const int ratio_bin = h_ratio->FindBin(pt_center);
  const double ratio = h_ratio->GetBinContent(ratio_bin);
  const double scale = (ratio > 0.0) ? 1.0 / ratio : 0.0;
  const double xlo = -10.0;
  const double xhi = 10.0;
  const double twin_lo = -kSubJetMbdTimeCut;
  const double twin_hi =  kSubJetMbdTimeCut;

  TH1D* h_dijet_scaled = static_cast<TH1D*>(h_dijet->Clone(Form("h_dijet_%s_scaled", suf.c_str())));
  h_dijet_scaled->SetDirectory(nullptr);
  h_dijet_scaled->Scale(scale);

  const int b1 = h_nodijet->FindBin(twin_lo + 1e-6);
  const int b2 = h_nodijet->FindBin(twin_hi - 1e-6);
  const double n_nodijet_win = h_nodijet->Integral(b1, b2);
  const double n_sig_win = h_dijet_scaled->Integral(b1, b2);
  const double purity_win = (n_nodijet_win > 0.0) ? n_sig_win / n_nodijet_win : 0.0;

  TH1D* h_nodijet_draw   = static_cast<TH1D*>(h_nodijet->Clone(Form("h_nodijet_%s_draw",   suf.c_str())));
  TH1D* h_dijet_draw     = static_cast<TH1D*>(h_dijet->Clone(Form("h_dijet_%s_draw",       suf.c_str())));
  TH1D* h_diff_corr_draw = static_cast<TH1D*>(h_diff_corr->Clone(Form("h_diff_corr_%s_draw", suf.c_str())));
  h_nodijet_draw->SetDirectory(nullptr);
  h_dijet_draw->SetDirectory(nullptr);
  h_diff_corr_draw->SetDirectory(nullptr);

  h_nodijet_draw->SetLineColor(kBlack);
  h_nodijet_draw->SetMarkerColor(kBlack);
  h_nodijet_draw->SetMarkerStyle(kFullCircle);
  h_nodijet_draw->SetLineWidth(2);

  h_dijet_draw->SetLineColor(kBlue + 1);
  h_dijet_draw->SetMarkerColor(kBlue + 1);
  h_dijet_draw->SetMarkerStyle(kOpenSquare);
  h_dijet_draw->SetLineWidth(2);

  h_dijet_scaled->SetLineColor(kRed + 1);
  h_dijet_scaled->SetMarkerColor(kRed + 1);
  h_dijet_scaled->SetMarkerStyle(kOpenSquare);
  h_dijet_scaled->SetLineWidth(2);

  double ymax = h_nodijet_draw->GetMaximum();
  if (h_dijet_draw->GetMaximum() > ymax) ymax = h_dijet_draw->GetMaximum();
  if (h_dijet_scaled->GetMaximum() > ymax) ymax = h_dijet_scaled->GetMaximum();

  TCanvas* c_overlay = new TCanvas(Form("c_overlay_%s", suf.c_str()), "", 900, 700);
  c_overlay->SetLogy();
  c_overlay->SetTicks(1,1);
  h_nodijet_draw->SetTitle("");
  h_nodijet_draw->GetXaxis()->SetTitle("jet time - MBD time");
  h_nodijet_draw->GetYaxis()->SetTitle("Counts");
  h_nodijet_draw->GetXaxis()->SetRangeUser(xlo, xhi);
  h_nodijet_draw->GetYaxis()->SetRangeUser(1.0, 1.50 * ymax);
  h_nodijet_draw->Draw("E");
  h_dijet_draw->Draw("E SAME");
  h_dijet_scaled->Draw("E SAME");

  TLine* lwin_l = new TLine(twin_lo, 1.0, twin_lo, 1.50 * ymax);
  TLine* lwin_r = new TLine(twin_hi, 1.0, twin_hi, 1.50 * ymax);
  lwin_l->SetLineStyle(2);
  lwin_r->SetLineStyle(2);
  lwin_l->SetLineColor(kGray + 2);
  lwin_r->SetLineColor(kGray + 2);
  lwin_l->Draw("SAME");
  lwin_r->Draw("SAME");

  TLegend* leg = new TLegend(0.15, 0.62, 0.38, 0.82);
  SetLegendStyle(leg);
  leg->AddEntry(h_nodijet_draw, "no dijet", "lep");
  leg->AddEntry(h_dijet_draw, "dijet", "lep");
  leg->AddEntry(h_dijet_scaled,"(1/eff_{ratio}) dijet scaled", "lep");
  leg->Draw("same");

  double xpos = 0.65, ypos = 0.85, ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos,       1, 21);
  drawText("O+O #sqrt{s_{NN}} = 200 GeV", xpos, ypos-ydiff, 1, 21);
  drawText(Form("p_{T} : %.0f-%.0f GeV", pt_lo, pt_hi), xpos, ypos-ydiff*2, 1, 16);
  drawText(kCentLabels[ic], xpos, ypos-ydiff*3, 1, 16);
  drawText(Form("R = %.1f", kJetR[r]), xpos, ypos-ydiff*4, 1, 16);
  drawText(Form("|t_{corr}| < %.0f ns: scaled dijet / nodijet = %.3f", kSubJetMbdTimeCut, purity_win),0.14,0.85,1,15);
  c_overlay->SaveAs(Form("%s/c_%s_components%s.pdf", out_dir.c_str(), suf.c_str(), emfrac_tag.c_str()));

  TCanvas* c_diff = new TCanvas(Form("c_diffcorr_%s", suf.c_str()), "", 900, 700);
  h_diff_corr_draw->SetTitle("");
  h_diff_corr_draw->SetLineColor(kBlack);
  h_diff_corr_draw->SetMarkerColor(kBlack);
  h_diff_corr_draw->SetMarkerStyle(kFullCircle);
  h_diff_corr_draw->SetLineWidth(2);
  h_diff_corr_draw->GetXaxis()->SetTitle("jet sub MBD time");
  h_diff_corr_draw->GetYaxis()->SetTitle("Counts");
  h_diff_corr_draw->GetXaxis()->SetRangeUser(xlo, xhi);
  h_diff_corr_draw->Draw("E");
  TLine* line0 = new TLine(h_diff_corr_draw->GetXaxis()->GetXmin(), 0.0,
                           h_diff_corr_draw->GetXaxis()->GetXmax(), 0.0);
  TLine* ldiff_l = new TLine(twin_lo, h_diff_corr_draw->GetMinimum(), twin_lo, h_diff_corr_draw->GetMaximum());
  TLine* ldiff_r = new TLine(twin_hi, h_diff_corr_draw->GetMinimum(), twin_hi, h_diff_corr_draw->GetMaximum());
  line0->SetLineStyle(2);
  line0->SetLineColor(kGray + 2);
  ldiff_l->SetLineStyle(2);
  ldiff_r->SetLineStyle(2);
  ldiff_l->SetLineColor(kBlue + 1);
  ldiff_r->SetLineColor(kBlue + 1);
  line0->Draw("SAME");
  ldiff_l->Draw("SAME");
  ldiff_r->Draw("SAME");
  c_diff->SaveAs(Form("%s/c_%s_diffcorr%s.pdf", out_dir.c_str(), suf.c_str(), emfrac_tag.c_str()));

  delete ldiff_r;
  delete ldiff_l;
  delete lwin_r;
  delete lwin_l;
  delete line0;
  delete leg;
  delete c_diff;
  delete c_overlay;
  delete h_diff_corr_draw;
  delete h_dijet_draw;
  delete h_nodijet_draw;
  delete h_dijet_scaled;
}
} // anonymous namespace

void draw_pt0_cent0_components(bool applyEmcalFracCut = false)
{
  gStyle->SetOptStat(0);

  const std::string emfrac_tag = applyEmcalFracCut ? "_emfraccut" : "";
  const std::string input_file = Form("bkgpurity_timing_isMB0%s.root", emfrac_tag.c_str());
  const std::string ratio_file = Form("../Corrections/comparison_dijet_eff_ratios%s.root", emfrac_tag.c_str());
  const std::string out_dir = applyEmcalFracCut ? "plots_bkgpurity_emfraccut" : "plots_bkgpurity";

  TFile* fin = TFile::Open(input_file.c_str(), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open " << input_file << "\n";
    return;
  }

  TFile* fratio = TFile::Open(ratio_file.c_str(), "READ");
  if (!fratio || fratio->IsZombie()) {
    std::cerr << "Cannot open " << ratio_file << "\n";
    fin->Close();
    return;
  }

  const int nptbins = n_ptbinjet_jettrig_calib;
  for (int r = 0; r < kNR; ++r) {
    for (int ipt = 0; ipt < nptbins; ++ipt) {
      for (int ic = 0; ic < nCentBins; ++ic) {
        draw_one(fin, fratio, ipt, ic, r, out_dir, emfrac_tag);
      }
    }
  }

  fratio->Close();
  fin->Close();
}
