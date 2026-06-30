#include "TROOT.h"
#include "TFile.h"
#include "TStyle.h"
#include "TMath.h"
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TList.h>
#include <iostream>
#include <fstream>
#include <string>
#include <regex>
#include <algorithm>
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"
#include <map>

void drawRcpCombined()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  std::string trigger_str[2] = {"MBD N&S>=1 & |vz|<10 cm", "Jet 12 GeV + MBD N&S>=1"};
  float jet_lead_pt_cut[2] = {jet_lead_pt_cut_MBtrig, jet_lead_pt_cut_jettrig};

  TFile *f1 = TFile::Open("../histjet_isMC0_isMB0.root");
  TFile *f2 = TFile::Open("../histjet_isMC0_isMB1.root");


  TH1D *h_jet_pt_cent[2][nCentBins];
  TH1D *h_jet_pt_calib_cent[2][nCentBins];
  TH1D *h_sub_jet_pt_cent[2][nCentBins];
  TH1D *h_sub_jet_pt_calib_cent[2][nCentBins];
  for(int i=0; i<nCentBins; i++){
      h_jet_pt_cent[0][i] = (TH1D*)f1->Get(Form("h_jet_pt_cent_%d", i));
      h_jet_pt_calib_cent[0][i] = (TH1D*)f1->Get(Form("h_jet_pt_calib_cent_%d", i));
      h_sub_jet_pt_cent[0][i] = (TH1D*)f1->Get(Form("h_sub_jet_pt_cent_%d", i));
      h_sub_jet_pt_calib_cent[0][i] = (TH1D*)f1->Get(Form("h_sub_jet_pt_calib_cent_%d", i));
      h_jet_pt_cent[1][i] = (TH1D*)f2->Get(Form("h_jet_pt_cent_%d", i));
      h_jet_pt_calib_cent[1][i] = (TH1D*)f2->Get(Form("h_jet_pt_calib_cent_%d", i));
      h_sub_jet_pt_cent[1][i] = (TH1D*)f2->Get(Form("h_sub_jet_pt_cent_%d", i));
      h_sub_jet_pt_calib_cent[1][i] = (TH1D*)f2->Get(Form("h_sub_jet_pt_calib_cent_%d", i));
      h_jet_pt_cent[0][i]->Sumw2();
      h_jet_pt_calib_cent[0][i]->Sumw2();
      h_sub_jet_pt_cent[0][i]->Sumw2();
      h_sub_jet_pt_calib_cent[0][i]->Sumw2();
      h_jet_pt_cent[1][i]->Sumw2();
      h_jet_pt_calib_cent[1][i]->Sumw2();
      h_sub_jet_pt_cent[1][i]->Sumw2();
      h_sub_jet_pt_calib_cent[1][i]->Sumw2();
  }

  double sphenixposx = 0.63;
  double sphenixposy = 0.87;
  double sphenixposx2d = 0.14;
  double sphenixposy2d = 0.93;

  double sphenix_xdiff = 0.3;
  double sphenix_ydiff = 0.07;
  double xpos = 0.66;
  double xposbkgrm = 0.61;
  double ypos = 0.71;
  double ydiff =0.06;
  double xpos2d = 0.63;
  double ypos2d = 0.83;
  double ydiff2d =0.06;

  double vzcut = 60;
  double etacut = 0.7;
  double etacutbkgrm = 0.7;
  double ptcut = 10;

  xpos2d = 0.23;
  ypos2d = 0.36;
  TH1D* h_rcp_sub_calib[2][nCentBins-1];
  double maxy = 1.6;
  double leg_rcp_x1 = 0.64;
  double leg_rcp_y1 = 0.55;
  double leg_rcp_x2 = 0.88;
  double leg_rcp_y2 = 0.78;

  TGraphErrors *g_rcp_sub_calib_MB[nCentBins-1];
  TGraphErrors *g_rcp_sub_calib_jettrig[nCentBins-1];
  for(int i=0; i<nCentBins-1; i++){
    g_rcp_sub_calib_MB[i] = new TGraphErrors();
    g_rcp_sub_calib_MB[i]->SetName(Form("g_rcp_sub_calib_MB_centbin%d", i));
    g_rcp_sub_calib_jettrig[i] = new TGraphErrors();
    g_rcp_sub_calib_jettrig[i]->SetName(Form("g_rcp_sub_calib_jettrig_centbin%d", i));
  }
  for(int ic=0; ic<nCentBins-1; ic++){
    h_rcp_sub_calib[0][ic]= (TH1D*) h_sub_jet_pt_calib_cent[0][ic]->Clone(Form("h_rcp0_sub_calib_centbin%d", ic));
    h_rcp_sub_calib[0][ic]->Sumw2();
    h_rcp_sub_calib[0][ic]->Divide(h_sub_jet_pt_calib_cent[0][nCentBins-1]);
    h_rcp_sub_calib[0][ic]->Scale(Ncoll[nCentBins-1]/Ncoll[ic]);
    h_rcp_sub_calib[1][ic]= (TH1D*) h_sub_jet_pt_calib_cent[1][ic]->Clone(Form("h_rcp1_sub_calib_centbin%d", ic));
    h_rcp_sub_calib[1][ic]->Sumw2();
    h_rcp_sub_calib[1][ic]->Divide(h_sub_jet_pt_calib_cent[1][nCentBins-1]);
    h_rcp_sub_calib[1][ic]->Scale(Ncoll[nCentBins-1]/Ncoll[ic]);

    for(int ib=1; ib<=h_rcp_sub_calib[0][ic]->GetNbinsX(); ib++){
      double con = h_rcp_sub_calib[0][ic]->GetBinContent(ib);
      double err = h_rcp_sub_calib[0][ic]->GetBinError(ib);
      double width = h_rcp_sub_calib[0][ic]->GetBinWidth(ib);
      g_rcp_sub_calib_jettrig[ic]->SetPoint(g_rcp_sub_calib_jettrig[ic]->GetN(), h_rcp_sub_calib[0][ic]->GetBinCenter(ib), con);
      g_rcp_sub_calib_jettrig[ic]->SetPointError(g_rcp_sub_calib_jettrig[ic]->GetN()-1, width/2, err);
    }

    for(int ib=1; ib<=h_rcp_sub_calib[1][ic]->GetNbinsX(); ib++){
      double con = h_rcp_sub_calib[1][ic]->GetBinContent(ib);
      double err = h_rcp_sub_calib[1][ic]->GetBinError(ib);
      double width = h_rcp_sub_calib[1][ic]->GetBinWidth(ib);
      if(ib>3) continue;
      g_rcp_sub_calib_MB[ic]->SetPoint(g_rcp_sub_calib_MB[ic]->GetN(), h_rcp_sub_calib[1][ic]->GetBinCenter(ib), con);
      g_rcp_sub_calib_MB[ic]->SetPointError(g_rcp_sub_calib_MB[ic]->GetN()-1, width/2, err);
    }
    g_rcp_sub_calib_jettrig[ic]->SetMarkerColor(color[ic]);
    g_rcp_sub_calib_jettrig[ic]->SetLineColor(color[ic]);
    g_rcp_sub_calib_jettrig[ic]->SetMarkerStyle(kFullCircle);
    g_rcp_sub_calib_jettrig[ic]->SetMarkerSize(1.2);
    g_rcp_sub_calib_jettrig[ic]->SetLineWidth(2);

    g_rcp_sub_calib_MB[ic]->SetMarkerColor(color[ic]);
    g_rcp_sub_calib_MB[ic]->SetLineColor(color[ic]);
    g_rcp_sub_calib_MB[ic]->SetMarkerStyle(kOpenCircle);
    g_rcp_sub_calib_MB[ic]->SetMarkerSize(1.2);
    g_rcp_sub_calib_MB[ic]->SetLineWidth(2);
  } 
  
  TCanvas *c_rcp_sub_calib = new TCanvas("c_rcp_sub_calib", "", 700, 600);
  c_rcp_sub_calib->cd();
  c_rcp_sub_calib->SetTicks(1,1);
  c_rcp_sub_calib->SetLeftMargin(0.13);
  c_rcp_sub_calib->SetRightMargin(0.05);
  c_rcp_sub_calib->SetTopMargin(0.05);
  c_rcp_sub_calib->SetBottomMargin(0.11);
  TH1D* hdummy = new TH1D("hdummy","",100,0,100);
  hdummy->GetYaxis()->SetTitle("R_{CP}");
  hdummy->GetXaxis()->SetTitle("Calib. UE sub. p_{T}^{jet} [GeV]");
  hdummy->GetYaxis()->SetRangeUser(0,maxy);
  hdummy->GetXaxis()->CenterTitle();
  hdummy->GetYaxis()->CenterTitle();
  hdummy->GetXaxis()->SetRangeUser(13,60);
  hdummy->GetXaxis()->SetTitleOffset(1.2);
  hdummy->Draw();

  TLegend *leg_rcp = new TLegend(leg_rcp_x1, leg_rcp_y1, leg_rcp_x2, leg_rcp_y2);
  for(int ic=0; ic<nCentBins-1; ic++){
    g_rcp_sub_calib_jettrig[ic]->Draw("PE same");
    g_rcp_sub_calib_MB[ic]->Draw("PE same");
    leg_rcp->AddEntry(g_rcp_sub_calib_jettrig[ic], Form("%s / %s", cent_str[ic].c_str(), cent_str[nCentBins-1].c_str()), "PE");
  }
  SetLegendStyle(leg_rcp);
  leg_rcp->SetTextSize(0.028);
  leg_rcp->Draw("same");

  TMarker *circle1 = new TMarker(23, 1.36, 20);
  circle1->SetMarkerColor(kBlack);
  circle1->SetMarkerStyle(kFullCircle);
  circle1->SetMarkerSize(1.3);
  circle1->Draw("same");
  TMarker *circle2 = new TMarker(23, 1.19, 20);
  circle2->SetMarkerColor(kBlack);
  circle2->SetMarkerStyle(kOpenCircle);
  circle2->SetMarkerSize(1.3);
  circle2->Draw("same");
  drawText("Jet 12 GeV + MBD N&S>=1", 0.33, 0.816, 1,14);
  drawText("MBD N&S>=1 & |vz|<10 cm", 0.33, 0.726, 1,14);

  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d,1,14);
  drawText(Form("|#eta^{lead jet}| < %.1f",etacutbkgrm),xpos2d,ypos2d-ydiff2d,1,14);
  c_rcp_sub_calib->SaveAs("plots_jets/c_rcp_sub_calib_combined.pdf");

}
