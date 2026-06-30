#include "TROOT.h"
#include "TFile.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TCanvas.h"
#include "TH1D.h"
#include <iostream>
#include <string>
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"
#include "../../Headers/analysiscuts.h"

void remakeMbdTimeCentOverlay(bool applyDijetCut=true, bool applyTimeShiftCorrection=true)
{
  gStyle->SetOptStat(0);
  const bool isMC = false;
  const bool isMB = false;
  const double etacutbkgrm = 0.7;
  const std::string dijet_label = applyDijetCut ? "Dijet cut" : "No dijet cut";
  const std::string trigger_str = "Jet 12 GeV + MBD N&S>=1";
  const std::string plotdir = Form("plots_jets_dijet%d%s", applyDijetCut,
                                   applyTimeShiftCorrection ? "" : "_notimeshift");

  TFile *f = TFile::Open(Form("../histjet_isMC%d_isMB%d_dijet%d%s.root", isMC, isMB, applyDijetCut,
                              applyTimeShiftCorrection ? "" : "_notimeshift"));
  if(!f || f->IsZombie()){ std::cerr << "Error: failed to open input file" << std::endl; return; }

  TH1D *h_sub_jet_mbd_time = (TH1D*)f->Get("h_sub_jet_mbd_time");
  if(!h_sub_jet_mbd_time){ std::cerr << "h_sub_jet_mbd_time not found" << std::endl; return; }
  TH1D *h_sub_jet_mbd_time_cent[nCentBins];
  for(int i=0;i<nCentBins;++i){
    h_sub_jet_mbd_time_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_mbd_time_cent_%d", i));
    if(!h_sub_jet_mbd_time_cent[i]){ std::cerr << "missing cent " << i << std::endl; return; }
  }

  TCanvas *c_sub_jet_mbd_time_cent_overlay = new TCanvas("c_sub_jet_mbd_time_cent_overlay", "", 760, 620);
  c_sub_jet_mbd_time_cent_overlay->cd();
  c_sub_jet_mbd_time_cent_overlay->SetTicks(1,1);
  c_sub_jet_mbd_time_cent_overlay->SetLeftMargin(0.14);
  c_sub_jet_mbd_time_cent_overlay->SetRightMargin(0.05);
  c_sub_jet_mbd_time_cent_overlay->SetTopMargin(0.06);
  c_sub_jet_mbd_time_cent_overlay->SetBottomMargin(0.11);
  c_sub_jet_mbd_time_cent_overlay->SetLogy();

  TH1D* h_sub_jet_mbd_time_all_norm = (TH1D*)h_sub_jet_mbd_time->Clone("h_sub_jet_mbd_time_all_norm");
  h_sub_jet_mbd_time_all_norm->SetDirectory(nullptr);
  if(h_sub_jet_mbd_time_all_norm->Integral() > 0) h_sub_jet_mbd_time_all_norm->Scale(1. / h_sub_jet_mbd_time_all_norm->Integral());
  h_sub_jet_mbd_time_all_norm->SetLineColor(kBlack);
  h_sub_jet_mbd_time_all_norm->SetMarkerColor(kBlack);
  h_sub_jet_mbd_time_all_norm->SetLineWidth(3);
  h_sub_jet_mbd_time_all_norm->SetMarkerStyle(kOpenCircle);
  h_sub_jet_mbd_time_all_norm->SetMarkerSize(1.1);
  h_sub_jet_mbd_time_all_norm->GetXaxis()->SetTitle("Jet time - MBD mean time (ns)");
  h_sub_jet_mbd_time_all_norm->GetYaxis()->SetTitle("Normalized counts");
  h_sub_jet_mbd_time_all_norm->GetXaxis()->CenterTitle();
  h_sub_jet_mbd_time_all_norm->GetYaxis()->CenterTitle();
  h_sub_jet_mbd_time_all_norm->GetXaxis()->SetRangeUser(-60., 60.);

  double mbd_time_overlay_max = h_sub_jet_mbd_time_all_norm->GetMaximum();
  TH1D* h_sub_jet_mbd_time_cent_norm[nCentBins];
  for(int ic = 0; ic < nCentBins; ++ic){
    h_sub_jet_mbd_time_cent_norm[ic] = (TH1D*)h_sub_jet_mbd_time_cent[ic]->Clone(Form("h_sub_jet_mbd_time_cent_norm_%d", ic));
    h_sub_jet_mbd_time_cent_norm[ic]->SetDirectory(nullptr);
    if(h_sub_jet_mbd_time_cent_norm[ic]->Integral() > 0) h_sub_jet_mbd_time_cent_norm[ic]->Scale(1. / h_sub_jet_mbd_time_cent_norm[ic]->Integral());
    mbd_time_overlay_max = std::max(mbd_time_overlay_max, h_sub_jet_mbd_time_cent_norm[ic]->GetMaximum());
  }
  h_sub_jet_mbd_time_all_norm->GetYaxis()->SetRangeUser(1e-7, std::max(0.12, mbd_time_overlay_max * 1.45));
  h_sub_jet_mbd_time_all_norm->Draw("hist");
  h_sub_jet_mbd_time_all_norm->Draw("PE same");

  for(int ic = 0; ic < nCentBins; ++ic){
    h_sub_jet_mbd_time_cent_norm[ic]->SetMarkerColor(color[ic]);
    h_sub_jet_mbd_time_cent_norm[ic]->SetLineColor(color[ic]);
    h_sub_jet_mbd_time_cent_norm[ic]->SetLineWidth(2);
    h_sub_jet_mbd_time_cent_norm[ic]->SetMarkerStyle(kFullCircle);
    h_sub_jet_mbd_time_cent_norm[ic]->SetMarkerSize(1.0);
    h_sub_jet_mbd_time_cent_norm[ic]->Draw("hist same");
    h_sub_jet_mbd_time_cent_norm[ic]->Draw("PE same");
  }

  TLegend *leg_sub_jet_mbd_time_cent = new TLegend(0.18, 0.60, 0.49, 0.88);
  SetLegendStyle(leg_sub_jet_mbd_time_cent);
  leg_sub_jet_mbd_time_cent->SetTextSize(0.028);
  for(int ic = nCentBins - 1; ic >= 0; --ic){
    leg_sub_jet_mbd_time_cent->AddEntry(h_sub_jet_mbd_time_cent_norm[ic], cent_str[ic].c_str(), "pe");
  }
  leg_sub_jet_mbd_time_cent->AddEntry(h_sub_jet_mbd_time_all_norm, "0-100%", "pe");
  leg_sub_jet_mbd_time_cent->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal",0.67, 0.89,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.67, 0.83,1,21);
  drawText(Form("%s", trigger_str.c_str()), 0.67,0.75,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), 0.67,0.69,1,14);
  drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.67,0.63,1,14);
  drawText(dijet_label.c_str(), 0.67,0.57,1,14);
  c_sub_jet_mbd_time_cent_overlay->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_mbd_time_cent_overlay->GetName(), isMB));

  // Corrected overlay (emcal-frac timing shift applied per-jet at fill time)
  TH1D* h_sub_jet_mbd_time_corrected = applyTimeShiftCorrection ? (TH1D*)f->Get("h_sub_jet_mbd_time_corrected") : nullptr;
  if(h_sub_jet_mbd_time_corrected){
    TH1D* h_sub_jet_mbd_time_corrected_cent[nCentBins] = {};
    for(int i = 0; i < nCentBins; ++i){
      h_sub_jet_mbd_time_corrected_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_mbd_time_corrected_cent_%d", i));
      if(!h_sub_jet_mbd_time_corrected_cent[i]){
        std::cerr << "missing corrected cent " << i << std::endl;
        f->Close();
        return;
      }
    }

    TCanvas *c_sub_jet_mbd_time_corrected_cent_overlay = new TCanvas("c_sub_jet_mbd_time_corrected_cent_overlay", "", 760, 620);
    c_sub_jet_mbd_time_corrected_cent_overlay->cd();
    c_sub_jet_mbd_time_corrected_cent_overlay->SetTicks(1,1);
    c_sub_jet_mbd_time_corrected_cent_overlay->SetLeftMargin(0.14);
    c_sub_jet_mbd_time_corrected_cent_overlay->SetRightMargin(0.05);
    c_sub_jet_mbd_time_corrected_cent_overlay->SetTopMargin(0.06);
    c_sub_jet_mbd_time_corrected_cent_overlay->SetBottomMargin(0.11);
    c_sub_jet_mbd_time_corrected_cent_overlay->SetLogy();

    TH1D* h_corr_all_norm = (TH1D*)h_sub_jet_mbd_time_corrected->Clone("h_sub_jet_mbd_time_corrected_all_norm");
    h_corr_all_norm->SetDirectory(nullptr);
    if(h_corr_all_norm->Integral() > 0) h_corr_all_norm->Scale(1. / h_corr_all_norm->Integral());
    h_corr_all_norm->SetLineColor(kBlack);
    h_corr_all_norm->SetMarkerColor(kBlack);
    h_corr_all_norm->SetLineWidth(3);
    h_corr_all_norm->SetMarkerStyle(kOpenCircle);
    h_corr_all_norm->SetMarkerSize(1.1);
    h_corr_all_norm->GetXaxis()->SetTitle("Jet time - MBD mean time - shift(f_{EM}) (ns)");
    h_corr_all_norm->GetYaxis()->SetTitle("Normalized counts");
    h_corr_all_norm->GetXaxis()->CenterTitle();
    h_corr_all_norm->GetYaxis()->CenterTitle();
    h_corr_all_norm->GetXaxis()->SetRangeUser(-60., 60.);

    double corr_overlay_max = h_corr_all_norm->GetMaximum();
    TH1D* h_corr_cent_norm[nCentBins];
    for(int ic = 0; ic < nCentBins; ++ic){
      h_corr_cent_norm[ic] = (TH1D*)h_sub_jet_mbd_time_corrected_cent[ic]->Clone(Form("h_sub_jet_mbd_time_corrected_cent_norm_%d", ic));
      h_corr_cent_norm[ic]->SetDirectory(nullptr);
      if(h_corr_cent_norm[ic]->Integral() > 0) h_corr_cent_norm[ic]->Scale(1. / h_corr_cent_norm[ic]->Integral());
      corr_overlay_max = std::max(corr_overlay_max, h_corr_cent_norm[ic]->GetMaximum());
    }
    h_corr_all_norm->GetYaxis()->SetRangeUser(1e-7, std::max(0.12, corr_overlay_max * 1.45));
    h_corr_all_norm->Draw("hist");
    h_corr_all_norm->Draw("PE same");

    for(int ic = 0; ic < nCentBins; ++ic){
      h_corr_cent_norm[ic]->SetMarkerColor(color[ic]);
      h_corr_cent_norm[ic]->SetLineColor(color[ic]);
      h_corr_cent_norm[ic]->SetLineWidth(2);
      h_corr_cent_norm[ic]->SetMarkerStyle(kFullCircle);
      h_corr_cent_norm[ic]->SetMarkerSize(1.0);
      h_corr_cent_norm[ic]->Draw("hist same");
      h_corr_cent_norm[ic]->Draw("PE same");
    }

    TLegend *leg_corr = new TLegend(0.18, 0.60, 0.49, 0.88);
    SetLegendStyle(leg_corr);
    leg_corr->SetTextSize(0.028);
    for(int ic = nCentBins - 1; ic >= 0; --ic){
      leg_corr->AddEntry(h_corr_cent_norm[ic], cent_str[ic].c_str(), "pe");
    }
    leg_corr->AddEntry(h_corr_all_norm, "0-100%", "pe");
    leg_corr->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal",0.67, 0.89,1,21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.67, 0.83,1,21);
    drawText(Form("%s", trigger_str.c_str()), 0.67,0.75,1,14);
    drawText(Form("|v_{z}| < %.f cm", vzcut), 0.67,0.69,1,14);
    drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.67,0.63,1,14);
    drawText(dijet_label.c_str(), 0.67,0.57,1,14);
    drawText("EMCal time-shift corrected", 0.67,0.51,1,14);
    c_sub_jet_mbd_time_corrected_cent_overlay->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_mbd_time_corrected_cent_overlay->GetName(), isMB));
  } else if(applyTimeShiftCorrection){
    std::cerr << "h_sub_jet_mbd_time_corrected not found in input file; skipping corrected overlay" << std::endl;
  }

  f->Close();
}
