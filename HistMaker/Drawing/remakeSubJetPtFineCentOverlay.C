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

void remakeSubJetPtFineCentOverlay(bool applyDijetCut=false, bool applyTimeShiftCorrection=true)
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

  TH1D *h_sub_jet_pt_calib_fine_cent_all = (TH1D*)f->Get("h_sub_jet_pt_calib_fine_cent_all");
  TH1D *h_sub_jet_pt_calib_fine_cent[nCentBins];
  for(int i=0;i<nCentBins;++i){
    h_sub_jet_pt_calib_fine_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_pt_calib_fine_cent_%d", i));
    if(!h_sub_jet_pt_calib_fine_cent[i]){ std::cerr << "missing cent " << i << std::endl; return; }
  }

  TCanvas* c_sub_jet_pt_fine_cent_overlay = new TCanvas("c_sub_jet_pt_fine_cent_overlay", "", 760, 620);
  c_sub_jet_pt_fine_cent_overlay->cd();
  c_sub_jet_pt_fine_cent_overlay->SetTicks(1,1);
  c_sub_jet_pt_fine_cent_overlay->SetLeftMargin(0.14);
  c_sub_jet_pt_fine_cent_overlay->SetRightMargin(0.05);
  c_sub_jet_pt_fine_cent_overlay->SetTopMargin(0.06);
  c_sub_jet_pt_fine_cent_overlay->SetBottomMargin(0.11);
  c_sub_jet_pt_fine_cent_overlay->SetLogy();

  double fine_max = 0, fine_min_pos = 1e9;
  for(int ic = 0; ic < nCentBins; ++ic){
    for(int ib = 1; ib <= h_sub_jet_pt_calib_fine_cent[ic]->GetNbinsX(); ++ib){
      const double val = h_sub_jet_pt_calib_fine_cent[ic]->GetBinContent(ib);
      if(val > fine_max) fine_max = val;
      if(val > 0.0 && val < fine_min_pos) fine_min_pos = val;
    }
  }
  TH1D* h_fine_all = nullptr;
  if(h_sub_jet_pt_calib_fine_cent_all){
    for(int ib = 1; ib <= h_sub_jet_pt_calib_fine_cent_all->GetNbinsX(); ++ib){
      const double val = h_sub_jet_pt_calib_fine_cent_all->GetBinContent(ib);
      if(val > fine_max) fine_max = val;
      if(val > 0.0 && val < fine_min_pos) fine_min_pos = val;
    }
    h_fine_all = (TH1D*)h_sub_jet_pt_calib_fine_cent_all->Clone("h_sub_jet_pt_calib_fine_cent_all_overlay");
    h_fine_all->SetDirectory(nullptr);
    h_fine_all->SetLineColor(kBlack);
    h_fine_all->SetMarkerColor(kBlack);
    h_fine_all->SetLineWidth(3);
    h_fine_all->SetMarkerStyle(kOpenCircle);
    h_fine_all->SetMarkerSize(1.1);
  }
  if(fine_min_pos == 1e9) fine_min_pos = 0.5;
  const double fine_ymin = std::max(0.5, fine_min_pos * 0.3);
  const double fine_ymax = fine_max * 30.0;

  bool fine_first = true;
  if(h_fine_all){
    h_fine_all->GetXaxis()->SetTitle("Calib. subtracted jet p_{T} (GeV)");
    h_fine_all->GetYaxis()->SetTitle("Counts");
    h_fine_all->GetXaxis()->CenterTitle();
    h_fine_all->GetYaxis()->CenterTitle();
    h_fine_all->GetXaxis()->SetRangeUser(19., 71.);
    h_fine_all->GetYaxis()->SetRangeUser(fine_ymin, fine_ymax);
    h_fine_all->Draw("hist");
    h_fine_all->Draw("PE same");
    fine_first = false;
  }
  TLegend *leg_fine = new TLegend(0.48, 0.55, 0.69, 0.88);
  SetLegendStyle(leg_fine);
  leg_fine->SetTextSize(0.028);
  if(h_fine_all) leg_fine->AddEntry(h_fine_all, "0-100%", "pe");
  for(int ic = 0; ic < nCentBins; ++ic){
    h_sub_jet_pt_calib_fine_cent[ic]->SetMarkerColor(color[ic]);
    h_sub_jet_pt_calib_fine_cent[ic]->SetLineColor(color[ic]);
    h_sub_jet_pt_calib_fine_cent[ic]->SetLineWidth(2);
    h_sub_jet_pt_calib_fine_cent[ic]->SetMarkerStyle(kFullCircle);
    h_sub_jet_pt_calib_fine_cent[ic]->SetMarkerSize(0.8);
    if(fine_first){
      h_sub_jet_pt_calib_fine_cent[ic]->GetXaxis()->SetTitle("Calib. subtracted jet p_{T} (GeV)");
      h_sub_jet_pt_calib_fine_cent[ic]->GetYaxis()->SetTitle("Counts");
      h_sub_jet_pt_calib_fine_cent[ic]->GetXaxis()->CenterTitle();
      h_sub_jet_pt_calib_fine_cent[ic]->GetYaxis()->CenterTitle();
      h_sub_jet_pt_calib_fine_cent[ic]->GetXaxis()->SetRangeUser(19., 71.);
      h_sub_jet_pt_calib_fine_cent[ic]->GetYaxis()->SetRangeUser(fine_ymin, fine_ymax);
      h_sub_jet_pt_calib_fine_cent[ic]->Draw("hist");
      h_sub_jet_pt_calib_fine_cent[ic]->Draw("PE same");
      fine_first = false;
    } else {
      h_sub_jet_pt_calib_fine_cent[ic]->Draw("hist same");
      h_sub_jet_pt_calib_fine_cent[ic]->Draw("PE same");
    }
    leg_fine->AddEntry(h_sub_jet_pt_calib_fine_cent[ic], cent_str[ic].c_str(), "pe");
  }
  leg_fine->Draw("same");
  drawText("#bf{#it{sPHENIX}} Internal",0.69, 0.89,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.69, 0.83,1,21);
  drawText(Form("%s", trigger_str.c_str()), 0.69,0.75,1,16);
  drawText(Form("|v_{z}| < %.f cm", vzcut), 0.69,0.69,1,16);
  drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.69,0.63,1,16);
  drawText(CorrTimingCutLabel().c_str(), 0.69,0.57,1,16);
  drawText(dijet_label.c_str(), 0.69,0.51,1,16);

  c_sub_jet_pt_fine_cent_overlay->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_pt_fine_cent_overlay->GetName(), isMB));

  f->Close();
}
