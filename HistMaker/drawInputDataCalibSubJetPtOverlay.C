// Overlay drawer for InputDataReco jet pT histograms (dijet0, isMB0).
// Produces five PDFs in the c_sub_jet_pt_cent_overlay_isMB0 style:
//   - c_sub_jet_pt_cent_overlay_isMB0_raw.pdf                     : h_sub_jet_pt_calib_cent_*_raw
//   - c_sub_jet_pt_cent_overlay_isMB0_preunfold.pdf               : h_sub_jet_pt_calib_cent_*
//     (mbdeff x timingeff x bkgpurity for dijet0/isMB0 — fed straight to unfolding)
//   - c_sub_jet_pt_cent_overlay_isMB0_bkgpurityonly.pdf           : raw x bkgpurity (nominal hybrid,
//     built on the fly from raw + ../BkgPurity/bkgpurity_fit_isMB0.root)
//   - c_sub_jet_pt_cent_overlay_isMB0_bkgpurityonly_percentonly.pdf
//     : raw x bkgpurity using per-centrality purity for ALL pT bins (no hybrid replacement
//       above 30 GeV), from ../BkgPurity/bkgpurity_fit_isMB0_nohybrid.root
//   - c_sub_jet_pt_cent_overlay_isMB0_bkgpurityonly_ratio.pdf      : per-centrality ratio
//     bkgpurityonly_hybrid / bkgpurityonly_percentonly (≡ purity_hybrid / purity_percentonly)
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

void DrawOverlay(TH1D* hAll, TH1D* hPerCent[nCentBins],
                 const std::string& outpdf, const std::string& version_label,
                 bool isMB, bool applyDijetCut, double yMin, double yMax)
{
  if(!hAll){ std::cerr<<"Missing all-cent hist for "<<outpdf<<std::endl; return; }
  for(int ic=0; ic<nCentBins; ++ic){
    if(!hPerCent[ic]){ std::cerr<<"Missing cent "<<ic<<" hist for "<<outpdf<<std::endl; return; }
  }

  TCanvas* c = new TCanvas("c_sub_jet_pt_cent_overlay", "", 760, 620);
  c->cd();
  c->SetTicks(1,1);
  c->SetLeftMargin(0.11);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.06);
  c->SetBottomMargin(0.12);
  c->SetLogy();

  TH1D* hAllOv = (TH1D*)hAll->Clone("h_sub_jet_pt_all_overlay");
  hAllOv->SetDirectory(nullptr);
  hAllOv->Scale(1,"width");
  hAllOv->SetLineColor(kBlack);
  hAllOv->SetMarkerColor(kBlack);
  hAllOv->SetLineWidth(3);
  hAllOv->SetMarkerStyle(kFullCircle);
  hAllOv->SetMarkerSize(1.4);
  hAllOv->GetXaxis()->SetTitle("p_{T}^{calib} [GeV]");
  hAllOv->GetYaxis()->SetTitle("Counts / GeV");
  hAllOv->GetXaxis()->CenterTitle();
  hAllOv->GetYaxis()->CenterTitle();
  hAllOv->GetYaxis()->SetTitleOffset(1.23);
  hAllOv->GetXaxis()->SetTitleOffset(1.13);
  hAllOv->GetYaxis()->SetTitleSize(0.042);
  hAllOv->GetXaxis()->SetTitleSize(0.044);
  hAllOv->GetYaxis()->SetLabelSize(0.042);
  hAllOv->GetXaxis()->SetLabelSize(0.041);
  hAllOv->GetXaxis()->SetRangeUser(19., 60.);
  hAllOv->GetYaxis()->SetRangeUser(yMin, yMax);
  hAllOv->Draw("hist");
  hAllOv->Draw("PE same");

  TLegend* leg = new TLegend(0.44, 0.60, 0.69, 0.90);
  SetLegendStyle(leg);
  leg->SetTextSize(0.032);
  leg->AddEntry(hAllOv, "0-100%", "pe");
  for(int ic=0; ic<nCentBins; ++ic){
    hPerCent[ic]->Scale(1,"width");
    hPerCent[ic]->SetMarkerColor(color[ic]);
    hPerCent[ic]->SetLineColor(color[ic]);
    hPerCent[ic]->SetLineWidth(2);
    hPerCent[ic]->SetMarkerStyle(kFullCircle);
    hPerCent[ic]->SetMarkerSize(1.4);
    hPerCent[ic]->Draw("hist same");
    hPerCent[ic]->Draw("PE same");
    leg->AddEntry(hPerCent[ic], cent_str[ic].c_str(), "pe");
  }
  leg->Draw("same");

  const std::string trigger_str = isMB ? "MBD N&S>=1 & |vz|<10 cm" : "Jet 12 GeV + MBD N&S>=1";
  double xpos = 0.64;
  double ypos = 0.88;
  double ydiff= 0.06;
  drawText("#bf{#it{sPHENIX}} Preliminary", xpos, ypos, 1, 24);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos-ydiff, 1, 21);
//  drawText(trigger_str.c_str(), 0.71, 0.75, 1, 14);
  //drawText(Form("|v_{z}| < %.f cm", vzcut), 0.71, 0.69, 1, 14);
  drawText("anti-k_{t} #kern[-0.8]{#it{R}}=0.4", xpos, ypos - ydiff*2, 1, 19);
  drawText(Form("|#eta| < %.1f", jet_eta_cut), xpos, ypos - ydiff*3, 1, 19);
//  drawText(CorrTimingCutLabel().c_str(), 0.71, 0.57, 1, 14);
//  drawText(applyDijetCut ? "Dijet cut" : "No dijet cut", 0.71, 0.51, 1, 14);
//  drawText(version_label.c_str(), 0.18, 0.89, 1, 14);

  c->SaveAs(outpdf.c_str());
  delete c;
}

void DrawRatioOverlay(TH1D* hAll, TH1D* hPerCent[nCentBins],
                      const std::string& outpdf, const std::string& version_label,
                      bool isMB, bool applyDijetCut,
                      double yMin, double yMax)
{
  if(!hAll){ std::cerr<<"Missing all-cent ratio for "<<outpdf<<std::endl; return; }
  for(int ic=0; ic<nCentBins; ++ic){
    if(!hPerCent[ic]){ std::cerr<<"Missing cent "<<ic<<" ratio for "<<outpdf<<std::endl; return; }
  }

  TCanvas* c = new TCanvas("c_sub_jet_pt_cent_overlay_ratio", "", 760, 620);
  c->cd();
  c->SetTicks(1,1);
  c->SetLeftMargin(0.14);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.06);
  c->SetBottomMargin(0.11);

  TH1D* hAllOv = (TH1D*)hAll->Clone("h_sub_jet_pt_all_overlay_ratio");
  hAllOv->SetDirectory(nullptr);
  hAllOv->SetLineColor(kBlack);
  hAllOv->SetMarkerColor(kBlack);
  hAllOv->SetLineWidth(3);
  hAllOv->SetMarkerStyle(kOpenCircle);
  hAllOv->SetMarkerSize(1.1);
  hAllOv->GetXaxis()->SetTitle("Calib. subtracted jet p_{T} (GeV)");
  hAllOv->GetYaxis()->SetTitle("Purity_{hybrid} / Purity_{per-cent}");
  hAllOv->GetXaxis()->CenterTitle();
  hAllOv->GetYaxis()->CenterTitle();
  hAllOv->GetXaxis()->SetRangeUser(19., 60.);
  hAllOv->GetYaxis()->SetRangeUser(yMin, yMax);
  hAllOv->Draw("hist");
  hAllOv->Draw("PE same");

  TLine* l1 = new TLine(19., 1.0, 60., 1.0);
  l1->SetLineStyle(2);
  l1->SetLineColor(kGray+2);
  l1->Draw("same");

  TLegend* leg = new TLegend(0.48, 0.60, 0.69, 0.90);
  SetLegendStyle(leg);
  leg->SetTextSize(0.028);
  leg->AddEntry(hAllOv, "0-100%", "pe");
  for(int ic=0; ic<nCentBins; ++ic){
    hPerCent[ic]->SetMarkerColor(color[ic]);
    hPerCent[ic]->SetLineColor(color[ic]);
    hPerCent[ic]->SetLineWidth(2);
    hPerCent[ic]->SetMarkerStyle(kFullCircle);
    hPerCent[ic]->SetMarkerSize(1.0);
    hPerCent[ic]->Draw("hist same");
    hPerCent[ic]->Draw("PE same");
    leg->AddEntry(hPerCent[ic], cent_str[ic].c_str(), "pe");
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

} // namespace

void drawInputDataCalibSubJetPtOverlay(bool isMB = false, bool applyDijetCut = false)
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

  // --- Prepare V1: raw (no weighting) ---
  TH1D* hAll_raw = (TH1D*)f->Get("h_sub_jet_pt_calib_cent_all_raw");
  TH1D* hCent_raw[nCentBins];
  for(int ic=0; ic<nCentBins; ++ic){
    hCent_raw[ic] = (TH1D*)f->Get(Form("h_sub_jet_pt_calib_cent_%d_raw", ic));
  }

  // --- Prepare V2: pre-unfolding (mbdeff x timingeff [x bkgpurity if dijet0/isMB0]) ---
  const bool has_bkgpurity = (!applyDijetCut && !isMB);
  const std::string preunfold_label = has_bkgpurity
      ? "Pre-unfolding (MBDeff #times timingeff #times bkgpurity)"
      : "Pre-unfolding (MBDeff #times timingeff)";
  TH1D* hAll_pre = (TH1D*)f->Get("h_sub_jet_pt_calib_cent_all");
  TH1D* hCent_pre[nCentBins];
  for(int ic=0; ic<nCentBins; ++ic){
    hCent_pre[ic] = (TH1D*)f->Get(Form("h_sub_jet_pt_calib_cent_%d", ic));
  }

  // --- Prepare V3: bkg-purity only (raw x bkgpurity) — dijet0/isMB0 only ---
  TH1D* hAll_pur = nullptr;
  TH1D* hCent_pur[nCentBins] = {nullptr};
  TFile* fpur = nullptr;
  if(has_bkgpurity){
    const std::string bkgpur_path = "../BkgPurity/bkgpurity_fit_isMB0.root";
    fpur = TFile::Open(bkgpur_path.c_str(), "READ");
    if(!fpur || fpur->IsZombie()){
      std::cerr<<"Failed to open "<<bkgpur_path
               <<"; skipping bkgpurityonly overlay"<<std::endl;
      fpur = nullptr;
    } else {
      TH1D* hp_all = (TH1D*)fpur->Get("h_purity_window_cent_all");
      TH1D* hp_cent[nCentBins];
      for(int ic=0; ic<nCentBins; ++ic){
        hp_cent[ic] = (TH1D*)fpur->Get(Form("h_purity_window_cent_%d", ic));
      }
      if(hAll_raw && hp_all){
        hAll_pur = (TH1D*)hAll_raw->Clone("h_sub_jet_pt_calib_cent_all_bkgpurityonly");
        hAll_pur->SetDirectory(nullptr);
        hAll_pur->Multiply(hp_all);
      }
      for(int ic=0; ic<nCentBins; ++ic){
        if(hCent_raw[ic] && hp_cent[ic]){
          hCent_pur[ic] = (TH1D*)hCent_raw[ic]->Clone(
              Form("h_sub_jet_pt_calib_cent_%d_bkgpurityonly", ic));
          hCent_pur[ic]->SetDirectory(nullptr);
          hCent_pur[ic]->Multiply(hp_cent[ic]);
        }
      }
    }
  }

  // --- Prepare V4: bkg-purity only, PER-CENT purity (no hybrid above 30 GeV) ---
  TH1D* hAll_pur_pc = nullptr;
  TH1D* hCent_pur_pc[nCentBins] = {nullptr};
  TFile* fpur_nh = nullptr;
  if(has_bkgpurity){
    const std::string bkgpur_nh_path = "../BkgPurity/bkgpurity_fit_isMB0_nohybrid.root";
    fpur_nh = TFile::Open(bkgpur_nh_path.c_str(), "READ");
    if(!fpur_nh || fpur_nh->IsZombie()){
      std::cerr<<"Failed to open "<<bkgpur_nh_path
               <<"; skipping per-cent-only overlay/ratio"<<std::endl;
      fpur_nh = nullptr;
    } else {
      TH1D* hp_all_nh = (TH1D*)fpur_nh->Get("h_purity_window_cent_all");
      TH1D* hp_cent_nh[nCentBins];
      for(int ic=0; ic<nCentBins; ++ic){
        hp_cent_nh[ic] = (TH1D*)fpur_nh->Get(Form("h_purity_window_cent_%d", ic));
      }
      if(hAll_raw && hp_all_nh){
        hAll_pur_pc = (TH1D*)hAll_raw->Clone("h_sub_jet_pt_calib_cent_all_bkgpurityonly_pc");
        hAll_pur_pc->SetDirectory(nullptr);
        hAll_pur_pc->Multiply(hp_all_nh);
      }
      for(int ic=0; ic<nCentBins; ++ic){
        if(hCent_raw[ic] && hp_cent_nh[ic]){
          hCent_pur_pc[ic] = (TH1D*)hCent_raw[ic]->Clone(
              Form("h_sub_jet_pt_calib_cent_%d_bkgpurityonly_pc", ic));
          hCent_pur_pc[ic]->SetDirectory(nullptr);
          hCent_pur_pc[ic]->Multiply(hp_cent_nh[ic]);
        }
      }
    }
  }

  // --- Shared y-range: min=1, max=common across all log-overlay versions ---
  auto histsMax = [](TH1D* h, TH1D* arr[nCentBins]) -> double {
    double m = 0.0;
    if(h) m = std::max(m, h->GetMaximum());
    for(int ic=0; ic<nCentBins; ++ic){
      if(arr[ic]) m = std::max(m, arr[ic]->GetMaximum());
    }
    return m;
  };
  double global_max = std::max(histsMax(hAll_raw, hCent_raw),
                               histsMax(hAll_pre, hCent_pre));
  if(has_bkgpurity){
    global_max = std::max(global_max, histsMax(hAll_pur, hCent_pur));
    global_max = std::max(global_max, histsMax(hAll_pur_pc, hCent_pur_pc));
  }
  const double yMin = 1e-01;
  const double yMax = std::max(80.0, global_max * 10.0);

  DrawOverlay(hAll_raw, hCent_raw,
              Form("c_sub_jet_pt_cent_overlay_isMB%d_dijet%d_raw.pdf",
                   isMB ? 1 : 0, applyDijetCut ? 1 : 0),
              "Raw (no weighting)", isMB, applyDijetCut, yMin, yMax);

  DrawOverlay(hAll_pre, hCent_pre,
              Form("c_sub_jet_pt_cent_overlay_isMB%d_dijet%d_preunfold.pdf",
                   isMB ? 1 : 0, applyDijetCut ? 1 : 0),
              preunfold_label, isMB, applyDijetCut, yMin, yMax);

  if(has_bkgpurity && hAll_pur){
    DrawOverlay(hAll_pur, hCent_pur,
                Form("c_sub_jet_pt_cent_overlay_isMB%d_dijet%d_bkgpurityonly.pdf",
                     isMB ? 1 : 0, applyDijetCut ? 1 : 0),
                "Bkg-purity only (raw #times bkgpurity)", isMB, applyDijetCut,
                yMin, yMax);
  }

  if(has_bkgpurity && hAll_pur_pc){
    DrawOverlay(hAll_pur_pc, hCent_pur_pc,
                Form("c_sub_jet_pt_cent_overlay_isMB%d_dijet%d_bkgpurityonly_percentonly.pdf",
                     isMB ? 1 : 0, applyDijetCut ? 1 : 0),
                "Bkg-purity only (per-cent purity, no hybrid)", isMB, applyDijetCut,
                yMin, yMax);
  }

  // --- V5: ratio bkgpurityonly_hybrid / bkgpurityonly_percentonly ---
  if(has_bkgpurity && hAll_pur && hAll_pur_pc){
    TH1D* hAll_ratio = (TH1D*)hAll_pur->Clone("h_bkgpurityonly_ratio_all");
    hAll_ratio->SetDirectory(nullptr);
    hAll_ratio->Divide(hAll_pur_pc);
    TH1D* hCent_ratio[nCentBins] = {nullptr};
    for(int ic=0; ic<nCentBins; ++ic){
      if(!hCent_pur[ic] || !hCent_pur_pc[ic]) continue;
      hCent_ratio[ic] = (TH1D*)hCent_pur[ic]->Clone(
          Form("h_bkgpurityonly_ratio_cent_%d", ic));
      hCent_ratio[ic]->SetDirectory(nullptr);
      hCent_ratio[ic]->Divide(hCent_pur_pc[ic]);
    }

    // Auto y-range around 1.0 from all ratio bins inside 19-60 GeV
    double rmin = 1.0, rmax = 1.0;
    auto scan_range = [&](TH1D* h){
      if(!h) return;
      const int b1 = h->FindBin(19.0 + 1e-6);
      const int b2 = h->FindBin(60.0 - 1e-6);
      for(int b=b1; b<=b2; ++b){
        const double v = h->GetBinContent(b);
        if(v > 0.0 && std::isfinite(v)){
          rmin = std::min(rmin, v);
          rmax = std::max(rmax, v);
        }
      }
    };
    scan_range(hAll_ratio);
    for(int ic=0; ic<nCentBins; ++ic) scan_range(hCent_ratio[ic]);
    const double pad = 0.15 * std::max(rmax - 1.0, 1.0 - rmin);
    const double yRmin = std::max(0.0, rmin - pad - 0.02);
    const double yRmax = rmax + pad + 0.02;

    DrawRatioOverlay(hAll_ratio, hCent_ratio,
                     Form("c_sub_jet_pt_cent_overlay_isMB%d_dijet%d_bkgpurityonly_ratio.pdf",
                          isMB ? 1 : 0, applyDijetCut ? 1 : 0),
                     "Ratio: hybrid / per-cent only", isMB, applyDijetCut,
                     yRmin, yRmax);
  }

  if(fpur) fpur->Close();
  if(fpur_nh) fpur_nh->Close();
  f->Close();
}
