// Reco-level RCP overlay drawer for InputDataReco jet pT histograms.
// Produces two PDFs per (isMB, applyDijetCut):
//   - c_sub_jet_pt_cent_overlay_isMB{X}_dijet{Y}_raw_rcp.pdf
//   - c_sub_jet_pt_cent_overlay_isMB{X}_dijet{Y}_preunfold_rcp.pdf
// RCP(i) = (Ncoll[ref]/Ncoll[i]) * h_cent_i / h_cent_ref, ref = 60-80% (cent 3).
#include "TROOT.h"
#include "TFile.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TLine.h"
#include <algorithm>
#include <iostream>
#include <string>
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"

namespace {

const int kRefCent = 3; // 60-80%

TH1D* MakeRCP(TH1D* hNum, TH1D* hDen, int iCent, const std::string& tag)
{
  if(!hNum || !hDen) return nullptr;
  TH1D* hR = (TH1D*)hNum->Clone(Form("h_rcp_%s_cent_%d", tag.c_str(), iCent));
  hR->SetDirectory(nullptr);
  hR->Divide(hDen);
  const double scale = Ncoll[kRefCent] / Ncoll[iCent];
  hR->Scale(scale);
  return hR;
}

void DrawRCPOverlay(TH1D* hRCP[nCentBins],
                    const std::string& outpdf, const std::string& version_label,
                    bool isMB, bool applyDijetCut, double yMin, double yMax)
{
  TCanvas* c = new TCanvas("c_sub_jet_pt_cent_overlay_rcp", "", 760, 620);
  c->cd();
  c->SetTicks(1,1);
  c->SetLeftMargin(0.14);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.06);
  c->SetBottomMargin(0.11);

  // Frame from the first non-null RCP (any cent < kRefCent).
  TH1D* hFrame = nullptr;
  for(int ic=0; ic<kRefCent; ++ic){
    if(hRCP[ic]){ hFrame = (TH1D*)hRCP[ic]->Clone("h_rcp_frame"); break; }
  }
  if(!hFrame){ std::cerr<<"No RCP hists for "<<outpdf<<std::endl; delete c; return; }
  hFrame->SetDirectory(nullptr);
  hFrame->Reset();
  hFrame->GetXaxis()->SetTitle("Calib. subtracted jet p_{T} (GeV)");
  hFrame->GetYaxis()->SetTitle("R_{CP} (60-80%)");
  hFrame->GetXaxis()->CenterTitle();
  hFrame->GetYaxis()->CenterTitle();
  hFrame->GetXaxis()->SetRangeUser(19., 60.);
  hFrame->GetYaxis()->SetRangeUser(yMin, yMax);
  hFrame->Draw("hist");

  TLine* l1 = new TLine(19., 1.0, 60., 1.0);
  l1->SetLineStyle(2);
  l1->SetLineColor(kGray+2);
  l1->Draw("same");

  TLegend* leg = new TLegend(0.48, 0.66, 0.69, 0.90);
  SetLegendStyle(leg);
  leg->SetTextSize(0.028);
  leg->AddEntry((TObject*)nullptr,
                Form("Ref: %s", cent_str[kRefCent].c_str()), "");
  for(int ic=0; ic<kRefCent; ++ic){
    if(!hRCP[ic]) continue;
    hRCP[ic]->SetMarkerColor(color[ic]);
    hRCP[ic]->SetLineColor(color[ic]);
    hRCP[ic]->SetLineWidth(2);
    hRCP[ic]->SetMarkerStyle(kFullCircle);
    hRCP[ic]->SetMarkerSize(1.0);
    hRCP[ic]->Draw("PE same");
    leg->AddEntry(hRCP[ic],
                  Form("%s / %s", cent_str[ic].c_str(), cent_str[kRefCent].c_str()),
                  "pe");
  }
  leg->Draw("same");

  const std::string trigger_str = isMB ? "MBD N&S>=1 & |vz|<10 cm" : "Jet 12 GeV + MBD N&S>=1";
  drawText("#bf{#it{sPHENIX}} Internal", 0.71, 0.89, 1, 21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.71, 0.83, 1, 21);
  drawText(trigger_str.c_str(), 0.71, 0.75, 1, 14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), 0.71, 0.69, 1, 14);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut), 0.71, 0.63, 1, 14);
  drawText(CorrTimingCutLabel().c_str(), 0.71, 0.57, 1, 14);
  drawText(applyDijetCut ? "Dijet cut" : "No dijet cut", 0.71, 0.51, 1, 14);
  drawText(version_label.c_str(), 0.18, 0.89, 1, 14);

  c->SaveAs(outpdf.c_str());
  delete c;
}

double GlobalMaxInRange(TH1D* arr[nCentBins])
{
  double m = 0.0;
  for(int ic=0; ic<kRefCent; ++ic){
    if(!arr[ic]) continue;
    const int b1 = arr[ic]->FindBin(19.0 + 1e-6);
    const int b2 = arr[ic]->FindBin(60.0 - 1e-6);
    for(int b=b1; b<=b2; ++b){
      const double v = arr[ic]->GetBinContent(b);
      if(std::isfinite(v) && v > m) m = v;
    }
  }
  return m;
}

} // namespace

void drawInputDataCalibSubJetPtRCP(bool isMB = false, bool applyDijetCut = false)
{
  gStyle->SetOptStat(0);

  const std::string in_path =
      Form("inputdatarecohist_jet_isMB%d_dijet%d.root",
           isMB ? 1 : 0, applyDijetCut ? 1 : 0);
  TFile* f = TFile::Open(in_path.c_str(), "READ");
  if(!f || f->IsZombie()){
    std::cerr<<"Failed to open "<<in_path<<std::endl;
    return;
  }

  // --- Read raw spectra per centrality ---
  TH1D* hCent_raw[nCentBins];
  for(int ic=0; ic<nCentBins; ++ic){
    hCent_raw[ic] = (TH1D*)f->Get(Form("h_sub_jet_pt_calib_cent_%d_raw", ic));
  }

  // --- Read pre-unfolding spectra per centrality ---
  const bool has_bkgpurity = (!applyDijetCut && !isMB);
  const std::string preunfold_label = has_bkgpurity
      ? "Pre-unfolding RCP (MBDeff #times timingeff #times bkgpurity)"
      : "Pre-unfolding RCP (MBDeff #times timingeff)";
  TH1D* hCent_pre[nCentBins];
  for(int ic=0; ic<nCentBins; ++ic){
    hCent_pre[ic] = (TH1D*)f->Get(Form("h_sub_jet_pt_calib_cent_%d", ic));
  }

  // --- Build RCP(i) = (Ncoll[ref]/Ncoll[i]) * h_i / h_ref ---
  TH1D* hRCP_raw[nCentBins] = {nullptr};
  TH1D* hRCP_pre[nCentBins] = {nullptr};
  for(int ic=0; ic<kRefCent; ++ic){
    hRCP_raw[ic] = MakeRCP(hCent_raw[ic], hCent_raw[kRefCent], ic, "raw");
    hRCP_pre[ic] = MakeRCP(hCent_pre[ic], hCent_pre[kRefCent], ic, "pre");
  }

  // --- Shared y-range: 0 to max across both variants (with 30% headroom) ---
  const double maxR = std::max(GlobalMaxInRange(hRCP_raw),
                               GlobalMaxInRange(hRCP_pre));
  const double yMin = 0.0;
  const double yMax = std::max(1.5, maxR * 1.3);

  DrawRCPOverlay(hRCP_raw,
                 Form("c_sub_jet_pt_cent_overlay_isMB%d_dijet%d_raw_rcp.pdf",
                      isMB ? 1 : 0, applyDijetCut ? 1 : 0),
                 "Raw RCP (no weighting)", isMB, applyDijetCut, yMin, yMax);

  DrawRCPOverlay(hRCP_pre,
                 Form("c_sub_jet_pt_cent_overlay_isMB%d_dijet%d_preunfold_rcp.pdf",
                      isMB ? 1 : 0, applyDijetCut ? 1 : 0),
                 preunfold_label, isMB, applyDijetCut, yMin, yMax);

  f->Close();
}
