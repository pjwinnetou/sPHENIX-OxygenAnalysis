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
#include "../Headers/basicplotutils.h"
#include <map>

void drawBasicHistsPhoton(bool isMC=false, bool isMB=false)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  std::string trigger_str = (isMB) ? "MBD N&S>=1 & |vz|<10 cm" : "Photon 5 GeV & MBD N&S>=1";

  TFile *f = TFile::Open(Form("../histphoton_isMC%d_isMB%d.root", isMC, isMB));

  TH1D *h_vz = (TH1D*)f->Get("h_vz");
  TH1D *h_mbd_chargesum = (TH1D*)f->Get("h_mbd_charge_sum");
  TH1D *h_mbd_meantime = (TH1D*)f->Get("h_mbd_mean_time");
  TH2D *h_mbd_chargesum_vs_centbin = (TH2D*)f->Get("h_mbd_charge_sum_vs_centbin");

  TH1D *h_cluster_time = (TH1D*)f->Get("h_cluster_time");
  TH1D *h_cluster_pt = (TH1D*)f->Get("h_cluster_pt");
  TH1D *h_cluster_eta = (TH1D*)f->Get("h_cluster_eta");
  TH1D *h_cluster_phi = (TH1D*)f->Get("h_cluster_phi");
  TH2D *h_cluster_eta_phi = (TH2D*)f->Get("h_cluster_eta_phi");
  TH2D *h_cluster_time_vs_mbd_time = (TH2D*)f->Get("h_cluster_time_vs_mbd_time");
  TH2D *h_cluster_time_vs_mbd_time_bkgrm = (TH2D*)f->Get("h_cluster_time_vs_mbd_time_bkgrm");
  TH1D *h_cluster_mbd_time = (TH1D*)f->Get("h_cluster_mbd_time");

  TH1D *h_cluster_time_bkgrm = (TH1D*)f->Get("h_cluster_time_bkgrm");
  TH2D *h_cluster_time_bkgrm_vs_run = (TH2D*)f->Get("h_cluster_time_bkgrm_vs_run");

  TH1D *h_cluster_pt_bkgrm = (TH1D*)f->Get("h_cluster_pt_bkgrm");
  TH2D *h_cluster_eta_phi_bkgrm = (TH2D*)f->Get("h_cluster_eta_phi_bkgrm");
  TH1D *h_cluster_pt_bkgrm_lowtime = (TH1D*)f->Get("h_cluster_pt_bkgrm_lowtime");
  TH2D *h_cluster_eta_phi_bkgrm_lowtime = (TH2D*)f->Get("h_cluster_eta_phi_bkgrm_lowtime");

  TH1D *h_xjg = (TH1D*)f->Get("h_xjg");
  TH1D *h_dphi = (TH1D*)f->Get("h_dphi");
  TH1D *h_xjg_sub = (TH1D*)f->Get("h_xjg_sub");
  TH1D *h_dphi_sub = (TH1D*)f->Get("h_dphi_sub");

  TH1D *h_xjg_cent[nCentBins];
  TH1D *h_xjg_calib_cent[nCentBins];
  TH1D *h_xjg_sub_cent[nCentBins];
  TH1D *h_xjg_sub_calib_cent[nCentBins];

  TGraphErrors *g_xjg_cent[nCentBins];
  TGraphErrors *g_xjg_calib_cent[nCentBins];
  TGraphErrors *g_xjg_sub_cent[nCentBins];
  TGraphErrors *g_xjg_sub_calib_cent[nCentBins];

  for(int ic=0; ic<nCentBins; ic++){
      h_xjg_cent[ic] = (TH1D*)f->Get(Form("h_xjg_cent_%d",ic));
      h_xjg_calib_cent[ic] = (TH1D*)f->Get(Form("h_xjg_calib_cent_%d",ic));
      h_xjg_sub_cent[ic] = (TH1D*)f->Get(Form("h_xjg_sub_cent_%d",ic));
      h_xjg_sub_calib_cent[ic] = (TH1D*)f->Get(Form("h_xjg_sub_calib_cent_%d",ic));
  }
  TGraphErrors *g_xjg_sub_calib_cent_4080;
  TH1D *h_xjg_sub_calib_cent_4080 = (TH1D*) h_xjg_sub_calib_cent[nCentBins-1]->Clone("h_xjg_sub_calib_cent_4080");
  h_xjg_sub_calib_cent_4080->Add(h_xjg_sub_calib_cent[nCentBins-2]);
  h_xjg_sub_calib_cent_4080->Scale(1./h_xjg_sub_calib_cent_4080->Integral());

  g_xjg_sub_calib_cent_4080 = new TGraphErrors(h_xjg_sub_calib_cent_4080);
  g_xjg_sub_calib_cent_4080->SetMarkerStyle(kFullCircle);
  g_xjg_sub_calib_cent_4080->SetMarkerColor(color[nCentBins-1]);
  g_xjg_sub_calib_cent_4080->SetLineColor(color[nCentBins-1]);
  g_xjg_sub_calib_cent_4080->SetLineWidth(2);

  for(int ic=0; ic<nCentBins; ic++){
      h_xjg_cent[ic]->Scale(1./h_xjg_cent[ic]->Integral());
      h_xjg_calib_cent[ic]->Scale(1./h_xjg_calib_cent[ic]->Integral());
      h_xjg_sub_cent[ic]->Scale(1./h_xjg_sub_cent[ic]->Integral());
      h_xjg_sub_calib_cent[ic]->Scale(1./h_xjg_sub_calib_cent[ic]->Integral());

      g_xjg_cent[ic] = new TGraphErrors(h_xjg_cent[ic]);
      g_xjg_calib_cent[ic] = new TGraphErrors(h_xjg_calib_cent[ic]);
      g_xjg_sub_cent[ic] = new TGraphErrors(h_xjg_sub_cent[ic]);
      g_xjg_sub_calib_cent[ic] = new TGraphErrors(h_xjg_sub_calib_cent[ic]);
    
      g_xjg_cent[ic]->SetMarkerStyle(kFullCircle);
      g_xjg_cent[ic]->SetMarkerColor(color[ic]);
      g_xjg_cent[ic]->SetLineColor(color[ic]);
      g_xjg_cent[ic]->SetLineWidth(2);
      g_xjg_cent[ic]->GetXaxis()->SetTitle("x_{J#gamma}=p_{T}^{jet}/p_{T}^{#gamma}");
      g_xjg_cent[ic]->GetYaxis()->SetTitle("Normalized Counts");
      g_xjg_cent[ic]->GetYaxis()->CenterTitle();
      g_xjg_cent[ic]->GetXaxis()->CenterTitle();
      g_xjg_cent[ic]->GetYaxis()->SetRangeUser(0, 0.4);
      g_xjg_cent[ic]->GetXaxis()->SetRangeUser(0,2);

      g_xjg_calib_cent[ic]->SetMarkerStyle(kFullCircle);
      g_xjg_calib_cent[ic]->SetMarkerColor(color[ic]);
      g_xjg_calib_cent[ic]->SetLineColor(color[ic]);
      g_xjg_calib_cent[ic]->SetLineWidth(2);
      g_xjg_calib_cent[ic]->GetXaxis()->SetTitle("x_{J#gamma}=p_{T}^{jet}/p_{T}^{#gamma}");
      g_xjg_calib_cent[ic]->GetYaxis()->SetTitle("Normalized Counts");
      g_xjg_calib_cent[ic]->GetYaxis()->CenterTitle();
      g_xjg_calib_cent[ic]->GetXaxis()->CenterTitle();
      g_xjg_calib_cent[ic]->GetYaxis()->SetRangeUser(0, 0.4);
      g_xjg_calib_cent[ic]->GetXaxis()->SetRangeUser(0,2);
    
      g_xjg_sub_cent[ic]->SetMarkerStyle(kFullCircle);
      g_xjg_sub_cent[ic]->SetMarkerColor(color[ic]);
      g_xjg_sub_cent[ic]->SetLineColor(color[ic]);
      g_xjg_sub_cent[ic]->SetLineWidth(2);
      g_xjg_sub_cent[ic]->GetXaxis()->SetTitle("x_{J#gamma}=p_{T}^{jet}/p_{T}^{#gamma}");
      g_xjg_sub_cent[ic]->GetYaxis()->SetTitle("Normalized Counts");
      g_xjg_sub_cent[ic]->GetYaxis()->CenterTitle();
      g_xjg_sub_cent[ic]->GetXaxis()->CenterTitle();
      g_xjg_sub_cent[ic]->GetYaxis()->SetRangeUser(0, 0.4);
      g_xjg_sub_cent[ic]->GetXaxis()->SetRangeUser(0,2);

      g_xjg_sub_calib_cent[ic]->SetMarkerStyle(kFullCircle);
      g_xjg_sub_calib_cent[ic]->SetMarkerColor(color[ic]);
      g_xjg_sub_calib_cent[ic]->SetLineColor(color[ic]);
      g_xjg_sub_calib_cent[ic]->SetLineWidth(2);
      g_xjg_sub_calib_cent[ic]->GetXaxis()->SetTitle("x_{J#gamma}=p_{T}^{jet}/p_{T}^{#gamma}");
      g_xjg_sub_calib_cent[ic]->GetYaxis()->SetTitle("Normalized Counts");
      g_xjg_sub_calib_cent[ic]->GetYaxis()->CenterTitle();
      g_xjg_sub_calib_cent[ic]->GetXaxis()->CenterTitle();
      g_xjg_sub_calib_cent[ic]->GetYaxis()->SetRangeUser(0, 0.14);
      g_xjg_sub_calib_cent[ic]->GetXaxis()->SetRangeUser(0,2);
  }

  TH1D *h_cluster_pt_bkgrm_recoiljet = (TH1D*)f->Get("h_cluster_pt_bkgrm_recoiljet");
  TH1D *h_cluster_pt_bkgrm_cent = (TH1D*)f->Get("h_cluster_pt_bkgrm_cent");
  TH1D *h_cluster_pt_bkgrm_peri = (TH1D*)f->Get("h_cluster_pt_bkgrm_peri");
  TH1D *h_cluster_pt_bkgrm_recoiljet_cent = (TH1D*)f->Get("h_cluster_pt_bkgrm_recoiljet_cent");
  TH1D *h_cluster_pt_bkgrm_recoiljet_peri = (TH1D*)f->Get("h_cluster_pt_bkgrm_recoiljet_peri");

  TH1D* h_cluster_pt_bkgrm_all = (TH1D*) h_cluster_pt_bkgrm->Clone("h_cluster_pt_bkgrm_all");
  TH1D *h_eff_recoil = (TH1D*) h_cluster_pt_bkgrm_recoiljet->Clone("h_eff_recoil");
  TH1D *h_eff_recoil_cent = (TH1D*) h_cluster_pt_bkgrm_recoiljet_cent->Clone("h_eff_recoil_cent");
  TH1D *h_eff_recoil_peri = (TH1D*) h_cluster_pt_bkgrm_recoiljet_peri->Clone("h_eff_recoil_peri");

  h_cluster_pt_bkgrm_all->Rebin(4);
  h_cluster_pt_bkgrm_cent->Rebin(4);
  h_cluster_pt_bkgrm_peri->Rebin(4);
  h_eff_recoil->Rebin(4);
  h_eff_recoil_cent->Rebin(4);
  h_eff_recoil_peri->Rebin(4);  
  h_eff_recoil->Divide(h_eff_recoil, h_cluster_pt_bkgrm_all, 1, 1, "B");
  h_eff_recoil_cent->Divide(h_eff_recoil_cent, h_cluster_pt_bkgrm_cent, 1, 1, "B");
  h_eff_recoil_peri->Divide(h_eff_recoil_peri, h_cluster_pt_bkgrm_peri, 1, 1, "B");


  TFile *fpp = TFile::Open("histsData.root");
  TH1D *h_xjg_pp = (TH1D*)fpp->Get("hratiosingle");

  double sphenixposx = 0.63;
  double sphenixposy = 0.87;
  double sphenixposx2d = 0.14;
  double sphenixposy2d = 0.93;

  double sphenix_xdiff = 0.3;
  double sphenix_ydiff = 0.07;
  double xpos = 0.63;
  double xposbkgrm = 0.62;
  double ypos = 0.71;
  double ydiff =0.06;
  double xpos2d = 0.58;
  double ypos2d = 0.83;
  double ydiff2d =0.06;

  double vzcut = 60;
  double ptcut = 10;

  auto make1Dcanvasbkgrm = [&](TH1D* h, const char* xname, bool isLogy=false) -> TCanvas*{
      TCanvas* c = new TCanvas(Form("c_%s", h->GetName()), "", 600, 500);
      c->cd();
      c->SetTicks(1,1);
      c->SetLeftMargin(0.13);
      c->SetRightMargin(0.05);
      c->SetTopMargin(0.05);
      c->SetBottomMargin(0.10);
      if(isLogy) c->SetLogy();
      h->Draw("Hist");
      h->GetXaxis()->SetTitle(Form("%s",xname));
      h->GetYaxis()->SetTitle("Counts");
      h->GetXaxis()->CenterTitle();
      h->GetYaxis()->CenterTitle();
      h->SetMarkerStyle(kFullCircle);
      h->SetMarkerColor(kBlack);
      h->SetLineColor(kBlack);
      h->SetMarkerSize(1.2);
      h->SetLineWidth(2);
  
      drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
      drawText(Form("%s", trigger_str.c_str()), xposbkgrm,ypos,1,14);
      drawText(Form("|v_{z}| < %.f cm", vzcut), xposbkgrm,ypos-ydiff,1,14);
      drawText(Form("|#eta^{lead cluster}| < %.1f", cluster_eta_cut),xposbkgrm,ypos-ydiff*2,1,14);
      drawText("Hot #phi region removed",xposbkgrm,ypos-ydiff*3,1,14);
      drawText("p_{T}^{lead cluster} > 10 GeV",xposbkgrm,ypos-ydiff*4,1,14);
      c->SaveAs(Form("plots_photons/%s.pdf", c->GetName()));
      return c;
  };

  auto make1Dcanvas = [&](TH1D* h, const char* xname, bool isLogy=false) -> TCanvas*{
      TCanvas* c = new TCanvas(Form("c_%s", h->GetName()), "", 600, 500);
      c->cd();
      c->SetTicks(1,1);
      c->SetLeftMargin(0.13);
      c->SetRightMargin(0.05);
      c->SetTopMargin(0.05);
      c->SetBottomMargin(0.10);
      if(isLogy) c->SetLogy();
      h->Draw("Hist");
      h->GetXaxis()->SetTitle(Form("%s",xname));
      h->GetYaxis()->SetTitle("Counts");
      h->GetXaxis()->CenterTitle();
      h->GetYaxis()->CenterTitle();
      h->SetMarkerStyle(kFullCircle);
      h->SetMarkerColor(kBlack);
      h->SetLineColor(kBlack);
      h->SetMarkerSize(1.2);
      h->SetLineWidth(2);
  
      drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
      drawText(Form("%s", trigger_str.c_str()), xpos,ypos,1,14);
      drawText(Form("|v_{z}| < %.f cm", vzcut), xpos,ypos-ydiff,1,14);
      drawText(Form("|#eta^{lead cluster}| < %.1f",cluster_eta_cut),xpos,ypos-ydiff*2,1,14);
      drawText("p_{T}^{lead cluster} > 10 GeV",xpos,ypos-ydiff*3,1,14);
      c->SaveAs(Form("plots_photons/%s.pdf", c->GetName()));
      return c;
  };

   auto make1Dcanvasnocut = [&](TH1D* h, const char* xname, bool isLogy=false) -> TCanvas*{
      TCanvas* c = new TCanvas(Form("c_%s", h->GetName()), "", 600, 500);
      c->cd();
      c->SetTicks(1,1);
      c->SetLeftMargin(0.13);
      c->SetRightMargin(0.05);
      c->SetTopMargin(0.05);
      c->SetBottomMargin(0.10);
      if(isLogy) c->SetLogy();
      h->Draw("Hist");
      h->GetXaxis()->SetTitle(Form("%s",xname));
      h->GetYaxis()->SetTitle("Counts");
      h->GetXaxis()->CenterTitle();
      h->GetYaxis()->CenterTitle();
      h->SetMarkerStyle(kFullCircle);
      h->SetMarkerColor(kBlack);
      h->SetLineColor(kBlack);
      h->SetMarkerSize(1.2);
      h->SetLineWidth(2);
  
      drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
      drawText(Form("%s", trigger_str.c_str()), xpos,ypos,1,14);
      drawText(Form("|#eta^{lead cluster}| < %.1f",cluster_eta_cut),xpos,ypos-ydiff,1,14);
      drawText("p_{T}^{lead cluster} > 10 GeV",xpos,ypos-ydiff*2,1,14);
      c->SaveAs(Form("plots_photons/%s.pdf", c->GetName()));
      return c;
  };

  TCanvas* c_vz = make1Dcanvasnocut(h_vz, "v_{z} (cm)");
  TCanvas* c_mbd_chargesum = make1Dcanvas(h_mbd_chargesum, "MBD charge sum",true);
  TCanvas* c_mbd_meantime = make1Dcanvas(h_mbd_meantime, "MBD mean time (ns)",true);
  TCanvas* c_cluster_time = make1Dcanvas(h_cluster_time, "Cluster time (ns)",true);
  TCanvas* c_cluster_pt = make1Dcanvas(h_cluster_pt, "Cluster p_{T} (GeV)",true);
  TCanvas* c_cluster_eta = make1Dcanvas(h_cluster_eta, "Cluster #eta");
  TCanvas* c_cluster_phi = make1Dcanvas(h_cluster_phi, "Cluster #phi");
  TCanvas *c_cluster_mbd_time = make1Dcanvas(h_cluster_mbd_time, "Cluster MBD time (ns)",true);
  TCanvas *c_cluster_time_bkgrm = make1Dcanvasbkgrm(h_cluster_time_bkgrm, "Cluster time (ns)",true);
  TCanvas *c_cluster_pt_bkgrm = make1Dcanvasbkgrm(h_cluster_pt_bkgrm, "Cluster p_{T} (GeV)",true);


  TCanvas* c_dphi = make1Dcanvasbkgrm(h_dphi, "#Delta#phi(jet,cluster)",false);
  c_dphi->cd();
  drawText("anti-k_{t} R=0.4",xposbkgrm,ypos-ydiff*5,1,14);

  c_dphi->SaveAs("plots_photons/c_h_dphi.pdf");
  TCanvas* c_dphi_sub = make1Dcanvasbkgrm(h_dphi_sub, "#Delta#phi(jet,cluster)",false);
  c_dphi_sub->cd();
  drawText("anti-k_{t} R=0.4",xposbkgrm,ypos-ydiff*5,1,14);
  c_dphi_sub->SaveAs("plots_photons/c_h_dphi_sub.pdf");

  TCanvas* c_xjg = make1Dcanvasbkgrm(h_xjg, "p_{T}^{cluster}/p_{T}^{jet}",false);
  c_xjg->cd();
  drawText("#Delta#phi(jet,cluster) > 7/8#pi",xposbkgrm,ypos-ydiff*5,1,14);
  drawText("anti-k_{t} R=0.4",xposbkgrm,ypos-ydiff*6,1,14);
  drawText("p_{T}^{jet} > 3 GeV",xposbkgrm,ypos-ydiff*7,1,14);
  c_xjg->SaveAs("plots_photons/c_h_xjg.pdf");

  TCanvas* c_xjg_sub = make1Dcanvasbkgrm(h_xjg_sub, "p_{T}^{cluster}/p_{T}^{jet}",false);
  c_xjg_sub->cd();
  drawText("#Delta#phi(jet,cluster) > 7/8#pi",xposbkgrm,ypos-ydiff*5,1,14);
  drawText("anti-k_{t} R=0.4",xposbkgrm,ypos-ydiff*6,1,14);
  drawText("p_{T}^{jet} > 3 GeV",xposbkgrm,ypos-ydiff*7,1,14);
  c_xjg_sub->SaveAs("plots_photons/c_h_xjg_sub.pdf");

  TCanvas* c_mbd_chargesum_vs_centbin = new TCanvas("c_mbd_chargesum_vs_centbin", "", 600, 500);
  c_mbd_chargesum_vs_centbin->cd();
  c_mbd_chargesum_vs_centbin->SetTicks(1,1);
  c_mbd_chargesum_vs_centbin->SetLeftMargin(0.10);
  c_mbd_chargesum_vs_centbin->SetRightMargin(0.15);
  c_mbd_chargesum_vs_centbin->SetTopMargin(0.12);
  c_mbd_chargesum_vs_centbin->SetBottomMargin(0.10);
  c_mbd_chargesum_vs_centbin->SetLogz();
  h_mbd_chargesum_vs_centbin->Draw("colz");
  h_mbd_chargesum_vs_centbin->GetXaxis()->SetTitle("Centrality bin");
  h_mbd_chargesum_vs_centbin->GetYaxis()->SetTitle("MBD charge sum");
  h_mbd_chargesum_vs_centbin->GetXaxis()->CenterTitle();
  h_mbd_chargesum_vs_centbin->GetYaxis()->CenterTitle();
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText(Form("|#eta^{lead cluster}| < %.1f",cluster_eta_cut),xpos2d,ypos2d-ydiff2d*2,1,14);
  drawText("p_{T}^{lead cluster} > 10 GeV",xpos2d,ypos2d-ydiff2d*3,1,14);
  c_mbd_chargesum_vs_centbin->SaveAs("plots_photons/c_mbd_chargesum_vs_centbin.pdf");

  TCanvas* c_cluster_eta_phi = new TCanvas("c_cluster_eta_phi", "", 600, 500);
  c_cluster_eta_phi->cd();
  c_cluster_eta_phi->SetLogz();
  c_cluster_eta_phi->SetTicks(1,1);
  c_cluster_eta_phi->SetLeftMargin(0.10);
  c_cluster_eta_phi->SetRightMargin(0.15);
  c_cluster_eta_phi->SetTopMargin(0.12);
  c_cluster_eta_phi->SetBottomMargin(0.10);
  h_cluster_eta_phi->Draw("colz");
  h_cluster_eta_phi->GetXaxis()->SetTitle("Lead Cluster #eta");
  h_cluster_eta_phi->GetYaxis()->SetTitle("Lead Cluster #phi");
  h_cluster_eta_phi->GetXaxis()->CenterTitle();
  h_cluster_eta_phi->GetYaxis()->CenterTitle();
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText(Form("|#eta^{lead cluster}| < %.1f",cluster_eta_cut),xpos2d,ypos2d-ydiff2d*2,1,14);
  drawText("p_{T}^{lead cluster} > 10 GeV",xpos2d,ypos2d-ydiff2d*3,1,14);
  c_cluster_eta_phi->SaveAs("plots_photons/c_cluster_eta_phi.pdf");

  TCanvas* c_cluster_time_vs_mbd_time = new TCanvas("c_cluster_time_vs_mbd_time", "", 600, 500);
  c_cluster_time_vs_mbd_time->cd();
  c_cluster_time_vs_mbd_time->SetLogz();
  c_cluster_time_vs_mbd_time->SetTicks(1,1);
  c_cluster_time_vs_mbd_time->SetLeftMargin(0.10);
  c_cluster_time_vs_mbd_time->SetRightMargin(0.15);
  c_cluster_time_vs_mbd_time->SetTopMargin(0.12);
  c_cluster_time_vs_mbd_time->SetBottomMargin(0.10);
  h_cluster_time_vs_mbd_time->Draw("colz");
  h_cluster_time_vs_mbd_time->GetXaxis()->SetTitle("Mean MBD time (ns)");
  h_cluster_time_vs_mbd_time->GetYaxis()->SetTitle("Lead Cluster time (ns)");
  h_cluster_time_vs_mbd_time->GetXaxis()->CenterTitle();
  h_cluster_time_vs_mbd_time->GetYaxis()->CenterTitle();
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText(Form("|#eta^{lead cluster}| < %.1f",cluster_eta_cut),xpos2d,ypos2d-ydiff2d*2,1,14);
  drawText("p_{T}^{lead cluster} > 10 GeV",xpos2d,ypos2d-ydiff2d*3,1,14);
  c_cluster_time_vs_mbd_time->SaveAs("plots_photons/c_cluster_time_vs_mbd_time.pdf");

  TCanvas* c_cluster_time_vs_mbd_time_bkgrm = new TCanvas("c_cluster_time_vs_mbd_time_bkgrm", "", 600, 500);
  c_cluster_time_vs_mbd_time_bkgrm->cd();
  c_cluster_time_vs_mbd_time_bkgrm->SetLogz();
  c_cluster_time_vs_mbd_time_bkgrm->SetTicks(1,1);
  c_cluster_time_vs_mbd_time_bkgrm->SetLeftMargin(0.10);
  c_cluster_time_vs_mbd_time_bkgrm->SetRightMargin(0.15);
  c_cluster_time_vs_mbd_time_bkgrm->SetTopMargin(0.12);
  c_cluster_time_vs_mbd_time_bkgrm->SetBottomMargin(0.10);
  h_cluster_time_vs_mbd_time_bkgrm->Draw("colz");
  h_cluster_time_vs_mbd_time_bkgrm->GetXaxis()->SetTitle("Mean MBD time (ns)");
  h_cluster_time_vs_mbd_time_bkgrm->GetYaxis()->SetTitle("Lead Cluster time (ns)");
  h_cluster_time_vs_mbd_time_bkgrm->GetXaxis()->CenterTitle();
  h_cluster_time_vs_mbd_time_bkgrm->GetYaxis()->CenterTitle();
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText(Form("|#eta^{lead cluster}| < %.1f", cluster_eta_cut), xpos2d,ypos2d-ydiff2d*2,1,14);
  drawText("Hot #phi region removed",xpos2d,ypos2d-ydiff2d*3,1,14);
  drawText("p_{T}^{lead cluster} > 10 GeV",xpos2d,ypos2d-ydiff2d*4,1,14);
  c_cluster_time_vs_mbd_time_bkgrm->SaveAs("plots_photons/c_cluster_time_vs_mbd_time_bkgrm.pdf");

  TCanvas *c_cluster_eta_phi_bkgrm = new TCanvas("c_cluster_eta_phi_bkgrm", "", 600, 500);
  c_cluster_eta_phi_bkgrm->cd();
  c_cluster_eta_phi_bkgrm->SetTicks(1,1);
  c_cluster_eta_phi_bkgrm->SetLeftMargin(0.10);
  c_cluster_eta_phi_bkgrm->SetRightMargin(0.15);
  c_cluster_eta_phi_bkgrm->SetTopMargin(0.12);
  c_cluster_eta_phi_bkgrm->SetBottomMargin(0.10);
  c_cluster_eta_phi_bkgrm->SetLogz();

  h_cluster_eta_phi_bkgrm->Draw("colz");
  h_cluster_eta_phi_bkgrm->GetXaxis()->SetTitle("Lead Cluster #eta");
  h_cluster_eta_phi_bkgrm->GetYaxis()->SetTitle("Lead Cluster #phi");
  h_cluster_eta_phi_bkgrm->GetXaxis()->CenterTitle();
  h_cluster_eta_phi_bkgrm->GetYaxis()->CenterTitle();
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos,ypos,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos,ypos-ydiff,1,14);
  drawText(Form("|#eta^{lead cluster}| < %.1f", cluster_eta_cut), xpos,ypos-ydiff*2,1,14);
  drawText("Hot #phi region removed",xpos,ypos-ydiff*3,1,14);
  drawText("p_{T}^{lead cluster} > 10 GeV",xpos,ypos-ydiff*4,1,14);
  c_cluster_eta_phi_bkgrm->SaveAs("plots_photons/c_cluster_eta_phi_bkgrm.pdf");

  TCanvas* c_cluster_time_bkgrm_vs_run = new TCanvas("c_cluster_time_bkgrm_vs_run", "", 600, 500);
  c_cluster_time_bkgrm_vs_run->cd();
  c_cluster_time_bkgrm_vs_run->SetLogz();
  c_cluster_time_bkgrm_vs_run->SetTicks(1,1);
  c_cluster_time_bkgrm_vs_run->SetLeftMargin(0.10);
  c_cluster_time_bkgrm_vs_run->SetRightMargin(0.15);
  c_cluster_time_bkgrm_vs_run->SetTopMargin(0.12);
  c_cluster_time_bkgrm_vs_run->SetBottomMargin(0.10);
  h_cluster_time_bkgrm_vs_run->Draw("colz");
  h_cluster_time_bkgrm_vs_run->GetXaxis()->SetTitle("Run Number");
  h_cluster_time_bkgrm_vs_run->GetYaxis()->SetTitle("Lead Cluster time (ns)");
  h_cluster_time_bkgrm_vs_run->GetXaxis()->CenterTitle();
  h_cluster_time_bkgrm_vs_run->GetYaxis()->CenterTitle();
  TProfile* p_cluster_time_bkgrm_vs_run = h_cluster_time_bkgrm_vs_run->ProfileX(Form("%s_profile", h_cluster_time_bkgrm_vs_run->GetName()),1,-1,"s");
  p_cluster_time_bkgrm_vs_run->SetLineColor(kRed);
  p_cluster_time_bkgrm_vs_run->SetMarkerColor(kRed);
  p_cluster_time_bkgrm_vs_run->Draw("same");
  xpos2d -= 0.05;
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText(Form("|#eta^{lead cluster}| < %.1f", cluster_eta_cut), xpos2d,ypos2d-ydiff2d*2,1,14);
  drawText("Hot #phi region removed",xpos2d,ypos2d-ydiff2d*3,1,14);
  drawText("p_{T}^{lead cluster} > 10 GeV",xpos2d,ypos2d-ydiff2d*4,1,14);
  c_cluster_time_bkgrm_vs_run->SaveAs("plots_photons/c_cluster_time_bkgrm_vs_run.pdf");

  //---------------------------------------------------------------------
  TCanvas *c_cluster_pt_bkgrm_lowtime = new TCanvas("c_cluster_pt_bkgrm_lowtime", "", 600, 500);
  c_cluster_pt_bkgrm_lowtime->cd();
  c_cluster_pt_bkgrm_lowtime->SetTicks(1,1);
  c_cluster_pt_bkgrm_lowtime->SetLeftMargin(0.10);
  c_cluster_pt_bkgrm_lowtime->SetRightMargin(0.05);
  c_cluster_pt_bkgrm_lowtime->SetTopMargin(0.05);
  c_cluster_pt_bkgrm_lowtime->SetBottomMargin(0.10);
  c_cluster_pt_bkgrm_lowtime->SetLogy();
  h_cluster_pt_bkgrm->Draw("hist");
  h_cluster_pt_bkgrm_lowtime->SetLineColor(kRed);
  h_cluster_pt_bkgrm_lowtime->SetMarkerColor(kRed);
  h_cluster_pt_bkgrm_lowtime->SetLineWidth(2);
  h_cluster_pt_bkgrm_lowtime->Draw("hist same");
  TLegend *leg = new TLegend(0.4,0.72,0.7,0.87);
  SetLegendStyle(leg);
  leg->AddEntry(h_cluster_pt_bkgrm, "All t_{cluster}", "l");
  leg->AddEntry(h_cluster_pt_bkgrm_lowtime, "t_{cluster} < -11 ns", "l");
  leg->Draw("same");
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
  drawText(Form("%s", trigger_str.c_str()), xpos,ypos,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos,ypos-ydiff,1,14);
  drawText(Form("|#eta^{lead cluster}| < %.1f", cluster_eta_cut), xpos,ypos-ydiff*2,1,14);
  drawText("Hot #phi region removed",xpos,ypos-ydiff*3,1,14);
  drawText("p_{T}^{lead cluster} > 10 GeV",xpos,ypos-ydiff*4,1,14);
  c_cluster_pt_bkgrm_lowtime->SaveAs("plots_photons/c_cluster_pt_bkgrm_lowtime.pdf");

  TCanvas *c_recoil_eff = new TCanvas("c_recoil_eff", "", 600, 500);
  c_recoil_eff->cd();
  c_recoil_eff->SetTicks(1,1);
  c_recoil_eff->SetLeftMargin(0.10);
  c_recoil_eff->SetRightMargin(0.05);
  c_recoil_eff->SetTopMargin(0.05);
  c_recoil_eff->SetBottomMargin(0.10);
  h_eff_recoil->SetMarkerStyle(kFullCircle);
  h_eff_recoil_cent->SetMarkerStyle(kFullCircle);
  h_eff_recoil_peri->SetMarkerStyle(kFullCircle);
  h_eff_recoil->SetMarkerColor(kBlack);
  h_eff_recoil->SetLineColor(kBlack);
  h_eff_recoil->SetLineWidth(2);
  h_eff_recoil_cent->SetMarkerColor(kRed);
  h_eff_recoil_cent->SetLineColor(kRed);
  h_eff_recoil_cent->SetLineWidth(2);
  h_eff_recoil_peri->SetMarkerColor(kBlue);
  h_eff_recoil_peri->SetLineColor(kBlue);
  h_eff_recoil_peri->SetLineWidth(2);
  h_eff_recoil->GetXaxis()->SetTitle("p_{T}^{#gamma} [GeV]");
  h_eff_recoil->GetYaxis()->SetTitle("Efficiency");
  h_eff_recoil->GetYaxis()->CenterTitle();
  h_eff_recoil->GetXaxis()->CenterTitle();
  h_eff_recoil->GetYaxis()->SetRangeUser(0, 1.5);
  h_eff_recoil->GetXaxis()->SetRangeUser(0,40);
  h_eff_recoil->Draw("PE");
  h_eff_recoil_cent->Draw("PE same");
  h_eff_recoil_peri->Draw("PE same");
  TLegend *leg_eff = new TLegend(0.18,0.77,0.48,0.92);
  SetLegendStyle(leg_eff);
  leg_eff->AddEntry(h_eff_recoil, "All", "pe");
  leg_eff->AddEntry(h_eff_recoil_cent, "0-20%", "pe");
  leg_eff->AddEntry(h_eff_recoil_peri, "60-80%", "pe");
  leg_eff->Draw("same");
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
  xpos = 0.15;
  drawText(Form("%s", trigger_str.c_str()), xpos,ypos,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos,ypos-ydiff,1,14);
  drawText(Form("|#eta^{#gamma}| < %.1f",cluster_eta_cut),xpos,ypos-ydiff*2,1,14);
  drawText("BDT>0.05",xpos,ypos-ydiff*3,1,14);
  //drawText("Iso^{R=0.4}_{emcal} < 5 GeV / Iso^{R=0.4}_{hcal} < 5 GeV",xpos,ypos-ydiff*4,1,14);
  drawText("#Delta#phi(J,#gamma) > #frac{3#pi}{4}",xpos,ypos-ydiff*5,1,14);
//  drawText("p_{T}^{jet} > 3 GeV",xpos,ypos-ydiff*6,1,14);
//  drawText("Hot spot removed",xpos2,ypos2-ydiff2*2,1,14);
//  drawText("-15 < t_{jet} < 8 ns",xpos2,ypos2-ydiff2*3,1,14);
  c_recoil_eff->SaveAs("plots_photons/c_eff_recoil.pdf");


  //----------------------------------------------------------------------
  sphenixposx =0.13;
  sphenixposy = 0.93;

  xpos = 0.74;
  ypos = 0.86;

  double xpos2 = xpos;
  double ypos2 = ypos - ydiff*5;
  double ydiff2 = 0.06;

  double xjg_x1 = 0.49, xjg_y1 = 0.62, xjg_x2 = 0.69, xjg_y2 = 0.83;

  TCanvas *c_xjg_comp = new TCanvas("c_xjg_comp", "", 750, 500);
  c_xjg_comp->cd();
  c_xjg_comp->SetTicks(1,1);
  c_xjg_comp->SetLeftMargin(0.10);
  c_xjg_comp->SetRightMargin(0.29);
  c_xjg_comp->SetTopMargin(0.10);
  c_xjg_comp->SetBottomMargin(0.10);
  g_xjg_cent[0]->Draw("APE");
  g_xjg_cent[nCentBins-1]->Draw("PE same");
  TLegend *leg_xjg = new TLegend(xjg_x1, xjg_y1, xjg_x2, xjg_y2);
  SetLegendStyle(leg_xjg);
  leg_xjg->AddEntry(g_xjg_cent[0], Form("%s", cent_str[0].c_str()), "pe");
  leg_xjg->AddEntry(g_xjg_cent[nCentBins-1], Form("%s", cent_str[nCentBins-1].c_str()), "pe");
  leg_xjg->Draw("same");
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx+sphenix_xdiff, sphenixposy,1,21);
  drawText(Form("%s", trigger_str.c_str()), xpos,ypos,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos,ypos-ydiff,1,14);
  drawText(Form("|#eta^{#gamma}| < %.1f",cluster_eta_cut),xpos,ypos-ydiff*2,1,14);
  drawText("p_{T}^{#gamma} > 15 GeV",xpos,ypos-ydiff*3,1,14);
  drawText("BDT>0.05",xpos,ypos-ydiff*4,1,14);
  //drawText("Iso^{R=0.4}_{emcal} < 4 GeV / Iso^{R=0.4}_{hcal} < 2 GeV",xpos,ypos-ydiff*5,1,14);

  drawText("#Delta#phi(J,#gamma) > #frac{3#pi}{4}",xpos2,ypos2,1,14);
  drawText("p_{T}^{jet} > 3 GeV",xpos2,ypos2-ydiff2,1,14);
  drawText("R=0.4, uncalib. UE sub.",xpos2,ypos2-ydiff2*2,1,14);
  drawText("Hot spot removed",xpos2,ypos2-ydiff2*3,1,14);
  drawText("-15 < t_{jet} < 8 ns",xpos2,ypos2-ydiff2*4,1,14);
  c_xjg_comp->SaveAs("plots_photons/c_xjg_cent_peri.pdf");

  TCanvas *c_xjg_comp_sub = new TCanvas("c_xjg_comp_sub", "", 750, 500);
  c_xjg_comp_sub->cd();
  c_xjg_comp_sub->SetTicks(1,1);
  c_xjg_comp_sub->SetLeftMargin(0.10);
  c_xjg_comp_sub->SetRightMargin(0.29);
  c_xjg_comp_sub->SetTopMargin(0.10);
  c_xjg_comp_sub->SetBottomMargin(0.10);
  g_xjg_sub_cent[0]->Draw("APE");
  g_xjg_sub_cent[nCentBins-1]->Draw("PE same");
  TLegend *leg_xjg_sub = new TLegend(xjg_x1, xjg_y1, xjg_x2, xjg_y2);
  SetLegendStyle(leg_xjg_sub);
  leg_xjg_sub->AddEntry(g_xjg_sub_cent[0], Form("%s", cent_str[0].c_str()), "pe");
  leg_xjg_sub->AddEntry(g_xjg_sub_cent[nCentBins-1], Form("%s", cent_str[nCentBins-1].c_str()), "pe");
  leg_xjg_sub->Draw("same");
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx+sphenix_xdiff, sphenixposy,1,21);
  drawText(Form("%s", trigger_str.c_str()), xpos,ypos,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos,ypos-ydiff,1,14);
  drawText(Form("|#eta^{#gamma}| < %.1f",cluster_eta_cut),xpos,ypos-ydiff*2,1,14);
  drawText("p_{T}^{#gamma} > 15 GeV",xpos,ypos-ydiff*3,1,14);
  drawText("BDT>0.05",xpos,ypos-ydiff*4,1,14);
  //drawText("Iso^{R=0.4}_{emcal} < 5 GeV / Iso^{R=0.4}_{hcal} < 5 GeV",xpos,ypos-ydiff*5,1,14);

  drawText("#Delta#phi(J,#gamma) > #frac{3#pi}{4}",xpos2,ypos2,1,14);
  drawText("p_{T}^{jet} > 3 GeV",xpos2,ypos2-ydiff2,1,14);
  drawText("R=0.4, uncalib. UE sub.",xpos2,ypos2-ydiff2*2,1,14);
  drawText("Hot spot removed",xpos2,ypos2-ydiff2*3,1,14);
  drawText("-15 < t_{jet} < 8 ns",xpos2,ypos2-ydiff2*4,1,14);
  c_xjg_comp_sub->SaveAs("plots_photons/c_xjg_cent_peri_sub.pdf");

  TCanvas *c_xjg_comp_sub_calib = new TCanvas("c_xjg_comp_sub_calib", "", 750, 500);
  c_xjg_comp_sub_calib->cd();
  c_xjg_comp_sub_calib->SetTicks(1,1);
  c_xjg_comp_sub_calib->SetLeftMargin(0.10);
  c_xjg_comp_sub_calib->SetRightMargin(0.29);
  c_xjg_comp_sub_calib->SetTopMargin(0.10);
  c_xjg_comp_sub_calib->SetBottomMargin(0.10);
  g_xjg_sub_calib_cent[0]->Draw("APE");
  g_xjg_sub_calib_cent[nCentBins-1]->Draw("PE same");
  h_xjg_pp->Rebin(5);
  h_xjg_pp->Scale(1./h_xjg_pp->Integral());
  h_xjg_pp->SetLineWidth(2);
  h_xjg_pp->SetLineColor(kGreen+2);
  h_xjg_pp->SetMarkerColor(kGreen+2);
  h_xjg_pp->SetMarkerStyle(kFullCircle);
  h_xjg_pp->Draw("hist same");
  TLegend *leg_xjg_sub_calib = new TLegend(xjg_x1, xjg_y1, xjg_x2, xjg_y2);
  SetLegendStyle(leg_xjg_sub_calib);
  leg_xjg_sub_calib->AddEntry(g_xjg_sub_calib_cent[0], Form("%s", cent_str[0].c_str()), "pe");
  leg_xjg_sub_calib->AddEntry(g_xjg_sub_calib_cent[nCentBins-1], Form("%s", cent_str[nCentBins-1].c_str()), "pe");
  leg_xjg_sub_calib->AddEntry(h_xjg_pp, "pp w/ ID & Iso cut", "l");
  leg_xjg_sub_calib->Draw("same");
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx+sphenix_xdiff, sphenixposy,1,21);
  drawText(Form("%s", trigger_str.c_str()), xpos,ypos,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos,ypos-ydiff,1,14);
  drawText(Form("|#eta^{#gamma}| < %.1f",cluster_eta_cut),xpos,ypos-ydiff*2,1,14);
  drawText("p_{T}^{#gamma} > 15 GeV",xpos,ypos-ydiff*3,1,14);
  drawText("BDT>0.05",xpos,ypos-ydiff*4,1,14);
  //drawText("Iso^{R=0.4}_{emcal} < 5 GeV / Iso^{R=0.4}_{hcal} < 5 GeV",xpos,ypos-ydiff*5,1,14);
  drawText("#Delta#phi(J,#gamma) > #frac{3#pi}{4}",xpos2,ypos2,1,14);
  drawText("p_{T}^{jet} > 3 GeV",xpos2,ypos2-ydiff2,1,14);
  drawText("R=0.4, Calib. UE sub.",xpos2,ypos2-ydiff2*2,1,14);
  drawText("Hot spot removed / timing cut",xpos2,ypos2-ydiff2*3,1,14);
  //drawText("-15 < t_{jet} < 8 ns",xpos2,ypos2-ydiff2*4,1,14);
  c_xjg_comp_sub_calib->SaveAs("plots_photons/c_xjg_cent_peri_sub_calib.pdf");

  TCanvas *c_xjg_comp_sub_calib_v2 = new TCanvas("c_xjg_comp_sub_calib_v2", "", 750, 500);
  c_xjg_comp_sub_calib_v2->cd();
  c_xjg_comp_sub_calib_v2->SetTicks(1,1);
  c_xjg_comp_sub_calib_v2->SetLeftMargin(0.10);
  c_xjg_comp_sub_calib_v2->SetRightMargin(0.29);
  c_xjg_comp_sub_calib_v2->SetTopMargin(0.10);
  c_xjg_comp_sub_calib_v2->SetBottomMargin(0.10);
  g_xjg_sub_calib_cent[0]->Draw("APE");
  g_xjg_sub_calib_cent_4080->Draw("PE same");
  TLegend *leg_xjg_sub_calib_v2 = new TLegend(xjg_x1, xjg_y1, xjg_x2, xjg_y2);
  SetLegendStyle(leg_xjg_sub_calib_v2);
  leg_xjg_sub_calib_v2->AddEntry(g_xjg_sub_calib_cent[0], Form("%s", cent_str[0].c_str()), "pe");
  leg_xjg_sub_calib_v2->AddEntry(g_xjg_sub_calib_cent_4080, "40-80\%", "pe");
  leg_xjg_sub_calib_v2->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx+sphenix_xdiff, sphenixposy,1,21);
  drawText(Form("%s", trigger_str.c_str()), xpos,ypos,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos,ypos-ydiff,1,14);
  drawText(Form("|#eta^{#gamma}| < %.1f",cluster_eta_cut),xpos,ypos-ydiff*2,1,14);
  drawText("p_{T}^{#gamma} > 20 GeV",xpos,ypos-ydiff*3,1,14);
  drawText("BDT>0.05",xpos,ypos-ydiff*4,1,14);
  //drawText("Iso^{R=0.4}_{emcal} < 5 GeV / Iso^{R=0.4}_{hcal} < 5 GeV",xpos,ypos-ydiff*5,1,14);

  drawText("#Delta#phi(J,#gamma) > #frac{3#pi}{4}",xpos2,ypos2,1,14);
  drawText("p_{T}^{jet} > 3 GeV",xpos2,ypos2-ydiff2,1,14);
  drawText("R=0.4, Calib. UE sub.",xpos2,ypos2-ydiff2*2,1,14);
  drawText("Hot spot removed / timing cut",xpos2,ypos2-ydiff2*3,1,14);
  //drawText("-15 < t_{jet} < 8 ns",xpos2,ypos2-ydiff2*4,1,14);
  c_xjg_comp_sub_calib_v2->SaveAs("plots_photons/c_xjg_cent_peri_sub_calib_v2.pdf");


}
