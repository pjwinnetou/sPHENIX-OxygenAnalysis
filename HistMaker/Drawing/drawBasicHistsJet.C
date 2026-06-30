#include "TROOT.h"
#include "TFile.h"
#include "TStyle.h"
#include "TMath.h"
#include "TEfficiency.h"
#include "TProfile.h"
#include "TLegend.h"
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
#include "../../Headers/analysiscuts.h"
#include <map>

void drawBasicHistsJet(bool isMC=false, bool isMB=false, bool applyDijetCut=true, bool applyEmcalFracCut=false,
                       bool applyTimeShiftCorrection=true)
{
  gStyle->SetOptStat(0);
  const double timing_frac_pt_bins[] = {19, 25, 30, 40, 50, 60, 70};
  const int n_timing_frac_pt_bins = sizeof(timing_frac_pt_bins)/sizeof(double) - 1;
  const int timing_mbd_rebin_by_ptbin_dijet[]    = {4, 4, 5, 8, 10, 20};
  const int timing_mbd_rebin_by_ptbin_nodijet[]  = {4, 4, 5, 5, 5, 5};
  // emcalfrac: 100 bins [0,1] → rebin more aggressively at high pT where stats are low
  const int emcalfrac_rebin_by_ptbin_dijet[]     = {2, 2, 4, 5, 10, 10};
  const int emcalfrac_rebin_by_ptbin_nodijet[]   = {2, 2, 4, 5, 10, 10};
  const int* emcalfrac_rebin_by_ptbin = applyDijetCut ? emcalfrac_rebin_by_ptbin_dijet
                                                       : emcalfrac_rebin_by_ptbin_nodijet;

  std::string trigger_str = (isMB) ? "MBD N&S>=1 & |vz|<10 cm" : "Jet 12 GeV + MBD N&S>=1";
  const std::string emcal_frac_label =
      Form("%.2f < f_{EM} < %.2f", kJetEmcalMinFractionCut, kJetEmcalMaxFractionCut);
  const std::string dijet_label = applyEmcalFracCut
      ? Form("%s + %s", applyDijetCut ? "Dijet cut" : "No dijet cut", emcal_frac_label.c_str())
      : (applyDijetCut ? "Dijet cut" : "No dijet cut");
  const float plot_jet_pt_cut = isMB ? jet_lead_pt_cut_MBtrig : jet_lead_pt_cut_jettrig;
  const std::string plotdir = Form("plots_jets_dijet%d%s%s", applyDijetCut,
                                   applyEmcalFracCut ? "_emfraccut" : "",
                                   applyTimeShiftCorrection ? "" : "_notimeshift");
  gSystem->mkdir(plotdir.c_str(), true);

  TFile *f = TFile::Open(Form("../histjet_isMC%d_isMB%d_dijet%d%s%s.root", isMC, isMB, applyDijetCut,
                              applyEmcalFracCut ? "_emfraccut" : "",
                              applyTimeShiftCorrection ? "" : "_notimeshift"));
  if(!f || f->IsZombie()){
    std::cerr << "Error: failed to open " << Form("../histjet_isMC%d_isMB%d_dijet%d%s%s.root", isMC, isMB, applyDijetCut,
                                                   applyEmcalFracCut ? "_emfraccut" : "",
                                                   applyTimeShiftCorrection ? "" : "_notimeshift") << std::endl;
    return;
  }
  TFile *f_lowemfrac_source = f;
  if(applyEmcalFracCut){
    f_lowemfrac_source = TFile::Open(Form("../histjet_isMC%d_isMB%d_dijet%d%s.root", isMC, isMB, applyDijetCut,
                                          applyTimeShiftCorrection ? "" : "_notimeshift"));
    if(!f_lowemfrac_source || f_lowemfrac_source->IsZombie()){
      std::cerr << "Warning: failed to open low-emfrac source "
                << Form("../histjet_isMC%d_isMB%d_dijet%d%s.root", isMC, isMB, applyDijetCut,
                        applyTimeShiftCorrection ? "" : "_notimeshift")
                << ", falling back to current file" << std::endl;
      f_lowemfrac_source = f;
    }
  }

  TH1D *h_vz = (TH1D*)f->Get("h_vz");
  TH1D *h_mbd_chargesum = (TH1D*)f->Get("h_mbd_charge_sum");
  TH1D *h_mbd_meantime = (TH1D*)f->Get("h_mbd_mean_time");
  TH2D *h_mbd_mean_time_vs_run = (TH2D*)f->Get("h_mbd_mean_time_vs_run");
  TGraph *g_mbd_charge_sum_bkgrm_fraction_central_vs_run = (TGraph*)f->Get("g_mbd_charge_sum_bkgrm_fraction_central_vs_run");
  TH2D *h_mbd_chargesum_vs_centbin = (TH2D*)f->Get("h_mbd_charge_sum_vs_centbin");

  TH1D *h_jet_time = (TH1D*)f->Get("h_jet_time");
  if(!h_jet_time) { std::cerr << "Error: h_jet_time not found in file!" << std::endl; return; } 
  TH1D *h_jet_pt = (TH1D*)f->Get("h_jet_pt");
  TH2D *h_jet_pt_vs_e = (TH2D*)f->Get("h_jet_pt_vs_e");
  TH1D *h_jet_eta = (TH1D*)f->Get("h_jet_eta");
  TH1D *h_jet_phi = (TH1D*)f->Get("h_jet_phi");
  TH2D *h_jet_eta_phi = (TH2D*)f->Get("h_jet_eta_phi");
  TH2D *h_jet_time_vs_mbd_time = (TH2D*)f->Get("h_jet_time_vs_mbd_time");
  TH2D *h_jet_time_vs_mbd_time_bkgrm = (TH2D*)f->Get("h_jet_time_vs_mbd_time_bkgrm");
  TH1D *h_jet_mbd_time = (TH1D*)f->Get("h_jet_mbd_time");

  TH1D *h_jet_time_bkgrm = (TH1D*)f->Get("h_jet_time_bkgrm");
  h_jet_time_bkgrm->Scale(1./h_jet_time_bkgrm->Integral());

  TH2D *h_jet_time_bkgrm_vs_run = (TH2D*)f->Get("h_jet_time_bkgrm_vs_run");
  TH1D *h_jet_pt_bkgrm = (TH1D*)f->Get("h_jet_pt_bkgrm");
  TH1D *h_jet_pt_bkgrm_timecut = (TH1D*)f->Get("h_jet_pt_bkgrm_timecut");

  TH2D *h_jet_eta_phi_bkgrm = (TH2D*)f->Get("h_jet_eta_phi_bkgrm");
  TH1D *h_jet_pt_bkgrm_lowtime = (TH1D*)f->Get("h_jet_pt_bkgrm_lowtime");
  TH2D *h_jet_eta_phi_bkgrm_lowtime = (TH2D*)f->Get("h_jet_eta_phi_bkgrm_lowtime");

  TH1D *h_sub_jet_time = (TH1D*)f->Get("h_sub_jet_time");
  TH1D *h_sub_jet_mbd_time = (TH1D*)f->Get("h_sub_jet_mbd_time");
  TH1D *h_sub_jet_mbd_time_emcalfracgt015 = (TH1D*)f->Get("h_sub_jet_mbd_time_emcalfracgt015");
  TH1D *h_sub_jet_mbd_time_pt40_nodijet = (TH1D*)f->Get("h_sub_jet_mbd_time_pt40_nodijet");
  TH1D *h_sub_jet_timing_frac_pt_denom = (TH1D*)f->Get("h_sub_jet_timing_frac_pt_denom");
  TH1D *h_sub_jet_timing_frac_pt_num = (TH1D*)f->Get("h_sub_jet_timing_frac_pt_num");
  TH1D *h_sub_jet_timing_frac_pt_denom_emcalfracgt015 = (TH1D*)f->Get("h_sub_jet_timing_frac_pt_denom_emcalfracgt015");
  TH1D *h_sub_jet_timing_frac_pt_num_emcalfracgt015 = (TH1D*)f->Get("h_sub_jet_timing_frac_pt_num_emcalfracgt015");
  TH1D *h_sub_jet_time_bkgrm = (TH1D*)f->Get("h_sub_jet_time_bkgrm");
  TH1D *h_sub_jet_time_bkgrm_mbdtimecut = (TH1D*)f->Get("h_sub_jet_time_bkgrm_mbdtimecut");
  TH1D *h_sub_jet_time_bkgrm_mbdtimeout = (TH1D*)f->Get("h_sub_jet_time_bkgrm_mbdtimeout");
  TH1D *h_sub_jet_mbd_time_bkgrm_mbdtimecut = (TH1D*)f->Get("h_sub_jet_mbd_time_bkgrm_mbdtimecut");
  TH1D *h_sub_jet_mbd_time_bkgrm_mbdtimeout = (TH1D*)f->Get("h_sub_jet_mbd_time_bkgrm_mbdtimeout");
  TH2D *h_sub_jet_time_bkgrm_vs_run = (TH2D*)f->Get("h_sub_jet_time_bkgrm_vs_run");
  TH2D *h_sub_jet_time_vs_run = (TH2D*)f->Get("h_sub_jet_time_vs_run");
  TH2D *h_sub_jet_time_dijet_vs_run = (TH2D*)f->Get("h_sub_jet_time_dijet_vs_run");
  TH2D *h_sub_jet_time_sideband_vs_run = (TH2D*)f->Get("h_sub_jet_time_sideband_vs_run");
  TH2D *h_sub_jet_time_sideband_low_vs_run = (TH2D*)f->Get("h_sub_jet_time_sideband_low_vs_run");
  TH2D *h_sub_jet_time_sideband_high_vs_run = (TH2D*)f->Get("h_sub_jet_time_sideband_high_vs_run");
  TH1D *h_sub_jet_pt_bkgrm = (TH1D*)f->Get("h_sub_jet_pt_bkgrm");
  TH1D *h_sub_jet_pt_bkgrm_timecut = (TH1D*)f->Get("h_sub_jet_pt_bkgrm_timecut");
  TH1D *h_sub_jet_pt_calib_bkgrm_timecut = (TH1D*)f->Get("h_sub_jet_pt_calib_bkgrm_timecut");
  TH2D *h_sub_jet_eta_phi_bkgrm = (TH2D*)f->Get("h_sub_jet_eta_phi_bkgrm");
  TGraphErrors *g_sub_jet_time_mean_vs_run = (TGraphErrors*)f->Get("g_sub_jet_time_mean_vs_run");
  TGraphErrors *g_sub_jet_time_mean_dijet_vs_run = (TGraphErrors*)f->Get("g_sub_jet_time_mean_dijet_vs_run");
  TGraphErrors *g_sub_jet_time_fraction_sideband_vs_run = (TGraphErrors*)f->Get("g_sub_jet_time_fraction_sideband_vs_run");
  TH1D *h_sub_jet_time_cent[nCentBins];
  TH1D *h_sub_jet_mbd_time_cent[nCentBins];
  TH1D *h_sub_jet_mbd_time_emcalfracgt015_cent[nCentBins];
  TH1D *h_sub_jet_mbd_time_pt40_nodijet_cent[nCentBins];
  TH1D *h_sub_jet_mbd_time_nodijet_ptbin[n_timing_frac_pt_bins];
  TH1D *h_sub_jet_mbd_time_nodijet_ptbin_cent[n_timing_frac_pt_bins][nCentBins];
  TH1D *h_sub_jet_mbd_time_lowemfraconly_ptbin[n_timing_frac_pt_bins];
  TH1D *h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[n_timing_frac_pt_bins][nCentBins];
  TH1D *h_sub_jet_emcalfrac_ptbin[n_timing_frac_pt_bins];
  TH1D *h_sub_jet_emcalfrac_ptbin_cent[n_timing_frac_pt_bins][nCentBins];
  TH1D *h_sub_jet_emcalfrac_timecut_ptbin[n_timing_frac_pt_bins];
  TH1D *h_sub_jet_emcalfrac_timecut_ptbin_cent[n_timing_frac_pt_bins][nCentBins];
  TH1D *h_sub_jet_timing_frac_pt_denom_cent[nCentBins];
  TH1D *h_sub_jet_timing_frac_pt_num_cent[nCentBins];
  TH1D *h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[nCentBins];
  TH1D *h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[nCentBins];

  TH1D *h_jet_pt_cent[nCentBins];
  TH1D *h_jet_pt_calib_cent[nCentBins];
  TH1D *h_sub_jet_pt_cent[nCentBins];
  TH1D *h_sub_jet_pt_calib_cent[nCentBins];
  TH1D *h_sub_jet_pt_calib_cent_all = (TH1D*)f->Get("h_sub_jet_pt_calib_cent_all");
  TH1D *h_sub_jet_pt_calib_fine_cent_all = (TH1D*)f->Get("h_sub_jet_pt_calib_fine_cent_all");
  TH1D *h_sub_jet_pt_calib_fine_cent[nCentBins];
  for(int ipt = 0; ipt < n_timing_frac_pt_bins; ++ipt){
      h_sub_jet_mbd_time_nodijet_ptbin[ipt] = (TH1D*)f->Get(Form("h_sub_jet_mbd_time_nodijet_ptbin_%d", ipt));
      h_sub_jet_mbd_time_lowemfraconly_ptbin[ipt] =
        (TH1D*)f_lowemfrac_source->Get(Form("h_sub_jet_mbd_time_lowemfraconly_ptbin_%d", ipt));
      h_sub_jet_emcalfrac_ptbin[ipt] = (TH1D*)f->Get(Form("h_sub_jet_emcalfrac_ptbin_%d", ipt));
      h_sub_jet_emcalfrac_timecut_ptbin[ipt] = (TH1D*)f->Get(Form("h_sub_jet_emcalfrac_timecut_ptbin_%d", ipt));
      for(int ic = 0; ic < nCentBins; ++ic){
          h_sub_jet_mbd_time_nodijet_ptbin_cent[ipt][ic] =
            (TH1D*)f->Get(Form("h_sub_jet_mbd_time_nodijet_ptbin_%d_cent_%d", ipt, ic));
          h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[ipt][ic] =
            (TH1D*)f_lowemfrac_source->Get(Form("h_sub_jet_mbd_time_lowemfraconly_ptbin_%d_cent_%d", ipt, ic));
          h_sub_jet_emcalfrac_ptbin_cent[ipt][ic] =
            (TH1D*)f->Get(Form("h_sub_jet_emcalfrac_ptbin_%d_cent_%d", ipt, ic));
          h_sub_jet_emcalfrac_timecut_ptbin_cent[ipt][ic] =
            (TH1D*)f->Get(Form("h_sub_jet_emcalfrac_timecut_ptbin_%d_cent_%d", ipt, ic));
      }
  }
  for(int i=0; i<nCentBins; i++){
      h_sub_jet_time_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_time_cent_%d", i));
      h_sub_jet_mbd_time_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_mbd_time_cent_%d", i));
      h_sub_jet_mbd_time_emcalfracgt015_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_mbd_time_emcalfracgt015_cent_%d", i));
      h_sub_jet_mbd_time_pt40_nodijet_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_mbd_time_pt40_nodijet_cent_%d", i));
      h_sub_jet_timing_frac_pt_denom_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_timing_frac_pt_denom_cent_%d", i));
      h_sub_jet_timing_frac_pt_num_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_timing_frac_pt_num_cent_%d", i));
      h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent_%d", i));
      h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent_%d", i));
      h_jet_pt_cent[i] = (TH1D*)f->Get(Form("h_jet_pt_cent_%d", i));
      h_jet_pt_calib_cent[i] = (TH1D*)f->Get(Form("h_jet_pt_calib_cent_%d", i));
      h_sub_jet_pt_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_pt_cent_%d", i));
      h_sub_jet_pt_calib_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_pt_calib_cent_%d", i));
      h_sub_jet_pt_calib_fine_cent[i] = (TH1D*)f->Get(Form("h_sub_jet_pt_calib_fine_cent_%d", i));
      h_jet_pt_cent[i]->Sumw2();
      h_jet_pt_calib_cent[i]->Sumw2();
      h_sub_jet_pt_cent[i]->Sumw2();
      h_sub_jet_pt_calib_cent[i]->Sumw2();
      if(h_sub_jet_time_cent[i]) h_sub_jet_time_cent[i]->Sumw2();
      if(h_sub_jet_mbd_time_cent[i]) h_sub_jet_mbd_time_cent[i]->Sumw2();
      if(h_sub_jet_mbd_time_emcalfracgt015_cent[i]) h_sub_jet_mbd_time_emcalfracgt015_cent[i]->Sumw2();
      if(h_sub_jet_mbd_time_pt40_nodijet_cent[i]) h_sub_jet_mbd_time_pt40_nodijet_cent[i]->Sumw2();
      if(h_sub_jet_timing_frac_pt_denom_cent[i]) h_sub_jet_timing_frac_pt_denom_cent[i]->Sumw2();
      if(h_sub_jet_timing_frac_pt_num_cent[i]) h_sub_jet_timing_frac_pt_num_cent[i]->Sumw2();
      if(h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[i]) h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[i]->Sumw2();
      if(h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[i]) h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[i]->Sumw2();
  }
  for(int ipt = 0; ipt < n_timing_frac_pt_bins; ++ipt){
      if(h_sub_jet_mbd_time_nodijet_ptbin[ipt]) h_sub_jet_mbd_time_nodijet_ptbin[ipt]->Sumw2();
      if(h_sub_jet_mbd_time_lowemfraconly_ptbin[ipt]) h_sub_jet_mbd_time_lowemfraconly_ptbin[ipt]->Sumw2();
      if(h_sub_jet_emcalfrac_ptbin[ipt]) h_sub_jet_emcalfrac_ptbin[ipt]->Sumw2();
      if(h_sub_jet_emcalfrac_timecut_ptbin[ipt]) h_sub_jet_emcalfrac_timecut_ptbin[ipt]->Sumw2();
      for(int ic = 0; ic < nCentBins; ++ic){
          if(h_sub_jet_mbd_time_nodijet_ptbin_cent[ipt][ic]) h_sub_jet_mbd_time_nodijet_ptbin_cent[ipt][ic]->Sumw2();
          if(h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[ipt][ic]) h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[ipt][ic]->Sumw2();
          if(h_sub_jet_emcalfrac_ptbin_cent[ipt][ic]) h_sub_jet_emcalfrac_ptbin_cent[ipt][ic]->Sumw2();
          if(h_sub_jet_emcalfrac_timecut_ptbin_cent[ipt][ic]) h_sub_jet_emcalfrac_timecut_ptbin_cent[ipt][ic]->Sumw2();
      }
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

  auto make1Dcanvasbkgrm = [&](TH1D* h, const char* xname, bool isLogy=false,
                               bool show_eta=true, bool show_pt=true,
                               bool show_antikt=true) -> TCanvas*{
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
      int label_line = 2;
      if(show_eta) drawText(Form("|#eta^{jet}| < %.1f",etacutbkgrm),xposbkgrm,ypos-ydiff*label_line++,1,14);
      if(show_pt) drawText(Form("p_{T}^{jet} > %.0f GeV",plot_jet_pt_cut),xposbkgrm,ypos-ydiff*label_line++,1,14);
      if(show_antikt) drawText("anti-k_{t} R=0.4",xposbkgrm,ypos-ydiff*label_line++,1,14);
      c->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c->GetName(), isMB));
      return c;
  };

  auto make1Dcanvas = [&](TH1D* h, const char* xname, bool isLogy=false,
                          bool show_eta=true, bool show_pt=true,
                          bool show_antikt=true) -> TCanvas*{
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
      int label_line = 2;
      if(show_eta) drawText(Form("|#eta^{jet}| < %.1f",etacut),xpos,ypos-ydiff*label_line++,1,14);
      if(show_pt) drawText(Form("p_{T}^{jet} > %.0f GeV",plot_jet_pt_cut),xpos,ypos-ydiff*label_line++,1,14);
      if(show_antikt) drawText("anti-k_{t} R=0.4",xpos,ypos-ydiff*label_line++,1,14);
      c->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c->GetName(), isMB));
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
      drawText(Form("|v_{z}| < %.f cm", vzcut), xpos,ypos-ydiff,1,14);
      c->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c->GetName(), isMB));
      return c;
  };
  auto makeRunProfileCanvas = [&](TH2D* h2, const char* cname, const char* ytitle,
                                  const std::string& extra_text1 = "",
                                  const std::string& extra_text2 = "") -> TCanvas* {
      if(!h2) return nullptr;
      TCanvas* c = new TCanvas(cname, "", 600, 500);
      c->cd();
      c->SetLogz();
      c->SetTicks(1,1);
      c->SetLeftMargin(0.14);
      c->SetRightMargin(0.15);
      c->SetTopMargin(0.12);
      c->SetBottomMargin(0.10);
      h2->Draw("colz");
      h2->GetXaxis()->SetTitle("Run Number");
      h2->GetYaxis()->SetTitle(ytitle);
      h2->GetXaxis()->CenterTitle();
      h2->GetYaxis()->CenterTitle();
      TProfile* prof = h2->ProfileX(Form("%s_pfx", cname),1,-1,"s");
      prof->SetLineColor(kRed);
      prof->SetMarkerColor(kRed);
      prof->SetMarkerStyle(kFullCircle);
      prof->Draw("same");

      drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
      drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
      drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
      if(!extra_text1.empty()) drawText(extra_text1.c_str(), xpos2d,ypos2d-ydiff2d*2,1,14);
      if(!extra_text2.empty()) drawText(extra_text2.c_str(), xpos2d,ypos2d-ydiff2d*3,1,14);
      c->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c->GetName(), isMB));
      return c;
  };
  auto makeRunFractionCanvas = [&](TGraphErrors* g, const char* cname, const char* ytitle,
                                   const std::string& extra_text1 = "") -> TCanvas* {
      if(!g) return nullptr;
      TCanvas* c = new TCanvas(cname, "", 600, 500);
      c->cd();
      c->SetTicks(1,1);
      c->SetLeftMargin(0.10);
      c->SetRightMargin(0.15);
      c->SetTopMargin(0.12);
      c->SetBottomMargin(0.10);
      g->SetMarkerColor(kRed);
      g->SetLineColor(kRed);
      g->SetMarkerStyle(kFullCircle);
      g->SetLineWidth(2);
      g->Draw("APE");
      g->GetXaxis()->SetTitle("Run Number");
      g->GetYaxis()->SetTitle(ytitle);
      g->GetXaxis()->CenterTitle();
      g->GetYaxis()->CenterTitle();
      g->GetYaxis()->SetTitleOffset(1.45);
      double ymax = 0.0;
      for(int i = 0; i < g->GetN(); ++i) {
          double x = 0.0, y = 0.0;
          g->GetPoint(i, x, y);
          ymax = std::max(ymax, y + g->GetErrorY(i));
      }
      g->GetYaxis()->SetRangeUser(0.0, std::max(0.002, 1.2 * ymax));

      drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
      drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
      drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
      if(!extra_text1.empty()) drawText(extra_text1.c_str(), xpos2d,ypos2d-ydiff2d*2,1,14);
      c->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c->GetName(), isMB));
      return c;
  };
  auto makeRunSidebandMeanCanvas = [&](TH2D* h2_all, TH2D* h2_low, TH2D* h2_high,
                                       const char* cname, const char* ytitle,
                                       const std::string& extra_text1 = "") -> TCanvas* {
      if(!h2_all || !h2_low || !h2_high) return nullptr;
      TCanvas* c = new TCanvas(cname, "", 600, 500);
      c->cd();
      c->SetLogz();
      c->SetTicks(1,1);
      c->SetLeftMargin(0.14);
      c->SetRightMargin(0.15);
      c->SetTopMargin(0.12);
      c->SetBottomMargin(0.10);
      h2_all->Draw("colz");
      h2_all->GetXaxis()->SetTitle("Run Number");
      h2_all->GetYaxis()->SetTitle(ytitle);
      h2_all->GetXaxis()->CenterTitle();
      h2_all->GetYaxis()->CenterTitle();
      h2_all->GetYaxis()->SetTitleOffset(1.45);
      TProfile* p_low = h2_low->ProfileX(Form("%s_pfx_low", cname),1,-1,"s");
      TProfile* p_high = h2_high->ProfileX(Form("%s_pfx_high", cname),1,-1,"s");
      p_low->SetLineColor(kBlue+1);
      p_low->SetMarkerColor(kBlue+1);
      p_low->SetMarkerStyle(kFullCircle);
      p_low->SetLineWidth(2);
      p_high->SetLineColor(kRed);
      p_high->SetMarkerColor(kRed);
      p_high->SetMarkerStyle(kFullSquare);
      p_high->SetLineWidth(2);
      p_low->Draw("same");
      p_high->Draw("same");

      drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
      drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
      drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
      drawText(Form("|#eta^{jet}| < %.1f",etacutbkgrm),xpos2d,ypos2d-ydiff2d*2,1,14);
      if(!extra_text1.empty()) drawText(extra_text1.c_str(), xpos2d,ypos2d-ydiff2d*3,1,14);
      c->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c->GetName(), isMB));
      return c;
  };
  auto makeFractionGraph = [&](TH1D* hnum, TH1D* hden, const char* gname) -> TGraphErrors* {
      if(!hnum || !hden) return nullptr;
      TGraphErrors* g = new TGraphErrors();
      g->SetName(gname);
      for(int ib = 1; ib <= hden->GetNbinsX(); ++ib){
          const double den = hden->GetBinContent(ib);
          if(den <= 0) continue;
          const double num = hnum->GetBinContent(ib);
          const double frac = num / den;
          const double err = std::sqrt(std::max(0.0, frac * (1.0 - frac) / den));
          const double x = hden->GetBinCenter(ib);
          const int ip = g->GetN();
          g->SetPoint(ip, x, frac);
          g->SetPointError(ip, 0.0, err);
      }
      return g;
  };
  auto getPositiveMinimum = [&](TH1D* h) -> double {
      if(!h) return 0.0;
      double min_positive = 0.0;
      for(int ib = 1; ib <= h->GetNbinsX(); ++ib){
          const double val = h->GetBinContent(ib);
          if(val <= 0.0) continue;
          if(min_positive <= 0.0 || val < min_positive) min_positive = val;
      }
      return min_positive;
  };

  TCanvas* c_vz = make1Dcanvasnocut(h_vz, "v_{z} (cm)");
  TCanvas* c_mbd_chargesum = make1Dcanvas(h_mbd_chargesum, "MBD charge sum",true,false,false,false);
  TCanvas* c_mbd_meantime = make1Dcanvas(h_mbd_meantime, "MBD mean time (ns)",true,false,false,false);
  TCanvas* c_jet_time = make1Dcanvas(h_jet_time, "Jet time (ns)",true);
  TCanvas* c_jet_pt = make1Dcanvas(h_jet_pt, "Jet p_{T} (GeV)",true);
  TCanvas* c_jet_eta = make1Dcanvas(h_jet_eta, "Jet #eta");
  TCanvas* c_jet_phi = make1Dcanvas(h_jet_phi, "Jet #phi");
  TCanvas *c_jet_mbd_time = make1Dcanvas(h_jet_mbd_time, "Jet MBD time (ns)",true);
  TCanvas *c_jet_time_bkgrm = make1Dcanvasbkgrm(h_jet_time_bkgrm, "Jet time (ns)",true);
  c_jet_time_bkgrm->cd();
  h_jet_time_bkgrm->GetYaxis()->SetTitle("Normalized counts");
//  h_jet_time_bkgrm->GetXaxis()->SetRangeUser(-15,15);
  c_jet_time_bkgrm->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_jet_time_bkgrm->GetName(), isMB));
  TCanvas* c_jet_pt_bkgrm_timecut = make1Dcanvasbkgrm(h_jet_pt_bkgrm_timecut, "Jet p_{T} (GeV)",true);
  c_jet_pt_bkgrm_timecut->cd();
  drawText(CorrTimingCutLabel().c_str(),xposbkgrm,ypos-ydiff*5,1,14);
  c_jet_pt_bkgrm_timecut->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_jet_pt_bkgrm_timecut->GetName(), isMB));

  TCanvas *c_jet_pt_bkgrm = make1Dcanvasbkgrm(h_jet_pt_bkgrm, "Jet p_{T} (GeV)",true);
  TCanvas* c_sub_jet_pt_bkgrm = make1Dcanvasbkgrm(h_sub_jet_pt_bkgrm, "Jet p_{T} (GeV)",true);
  TCanvas *c_sub_jet_time_bkgrm = make1Dcanvasbkgrm(h_sub_jet_time_bkgrm, "Jet time (ns)",true);
  TCanvas *c_sub_jet_time_bkgrm_mbdtimecut = make1Dcanvasbkgrm(h_sub_jet_time_bkgrm_mbdtimecut, "Jet time (ns)",true);
  c_sub_jet_time_bkgrm_mbdtimecut->cd();
  drawText("|t^{MBD}_{mean}| < 3 ns",xposbkgrm,ypos-ydiff*6,1,14);
  c_sub_jet_time_bkgrm_mbdtimecut->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_time_bkgrm_mbdtimecut->GetName(), isMB));
  TCanvas *c_sub_jet_time_bkgrm_mbdtimeout = make1Dcanvasbkgrm(h_sub_jet_time_bkgrm_mbdtimeout, "Jet time (ns)",true);
  c_sub_jet_time_bkgrm_mbdtimeout->cd();
  drawText("|t^{MBD}_{mean}| > 5 ns",xposbkgrm,ypos-ydiff*6,1,14);
  c_sub_jet_time_bkgrm_mbdtimeout->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_time_bkgrm_mbdtimeout->GetName(), isMB));
  TCanvas *c_sub_jet_time_cent_overlay = new TCanvas("c_sub_jet_time_cent_overlay", "", 760, 620);
  c_sub_jet_time_cent_overlay->cd();
  c_sub_jet_time_cent_overlay->SetTicks(1,1);
  c_sub_jet_time_cent_overlay->SetLeftMargin(0.14);
  c_sub_jet_time_cent_overlay->SetRightMargin(0.05);
  c_sub_jet_time_cent_overlay->SetTopMargin(0.06);
  c_sub_jet_time_cent_overlay->SetBottomMargin(0.11);
  c_sub_jet_time_cent_overlay->SetLogy();

  TH1D* h_sub_jet_time_all_norm = (TH1D*)h_sub_jet_time->Clone("h_sub_jet_time_all_norm");
  h_sub_jet_time_all_norm->SetDirectory(nullptr);
  if(h_sub_jet_time_all_norm->Integral() > 0) h_sub_jet_time_all_norm->Scale(1. / h_sub_jet_time_all_norm->Integral());
  h_sub_jet_time_all_norm->SetLineColor(kBlack);
  h_sub_jet_time_all_norm->SetMarkerColor(kBlack);
  h_sub_jet_time_all_norm->SetLineWidth(3);
  h_sub_jet_time_all_norm->SetMarkerStyle(kOpenCircle);
  h_sub_jet_time_all_norm->SetMarkerSize(1.1);
  h_sub_jet_time_all_norm->GetXaxis()->SetTitle("Subtracted jet time (ns)");
  h_sub_jet_time_all_norm->GetYaxis()->SetTitle("Normalized counts");
  h_sub_jet_time_all_norm->GetXaxis()->CenterTitle();
  h_sub_jet_time_all_norm->GetYaxis()->CenterTitle();
  h_sub_jet_time_all_norm->GetXaxis()->SetRangeUser(-60., 60.);

  double time_overlay_max = h_sub_jet_time_all_norm->GetMaximum();
  TH1D* h_sub_jet_time_cent_norm[nCentBins];
  for(int ic = 0; ic < nCentBins; ++ic){
    h_sub_jet_time_cent_norm[ic] = (TH1D*)h_sub_jet_time_cent[ic]->Clone(Form("h_sub_jet_time_cent_norm_%d", ic));
    h_sub_jet_time_cent_norm[ic]->SetDirectory(nullptr);
    if(h_sub_jet_time_cent_norm[ic]->Integral() > 0) h_sub_jet_time_cent_norm[ic]->Scale(1. / h_sub_jet_time_cent_norm[ic]->Integral());
    time_overlay_max = std::max(time_overlay_max, h_sub_jet_time_cent_norm[ic]->GetMaximum());
  }
  h_sub_jet_time_all_norm->GetYaxis()->SetRangeUser(1e-7, std::max(0.12, time_overlay_max * 1.45));
  h_sub_jet_time_all_norm->Draw("hist");
  h_sub_jet_time_all_norm->Draw("PE same");

  TLegend *leg_sub_jet_time_cent = new TLegend(0.18, 0.60, 0.49, 0.88);
  SetLegendStyle(leg_sub_jet_time_cent);
  leg_sub_jet_time_cent->SetTextSize(0.028);
  leg_sub_jet_time_cent->AddEntry(h_sub_jet_time_all_norm, "0-100%", "pe");
  for(int ic = 0; ic < nCentBins; ++ic){
    h_sub_jet_time_cent_norm[ic]->SetMarkerColor(color[ic]);
    h_sub_jet_time_cent_norm[ic]->SetLineColor(color[ic]);
    h_sub_jet_time_cent_norm[ic]->SetLineWidth(2);
    h_sub_jet_time_cent_norm[ic]->SetMarkerStyle(kFullCircle);
    h_sub_jet_time_cent_norm[ic]->SetMarkerSize(1.0);
    h_sub_jet_time_cent_norm[ic]->Draw("hist same");
    h_sub_jet_time_cent_norm[ic]->Draw("PE same");
    leg_sub_jet_time_cent->AddEntry(h_sub_jet_time_cent_norm[ic], cent_str[ic].c_str(), "pe");
  }
  leg_sub_jet_time_cent->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal",0.67, 0.89,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.67, 0.83,1,21);
  drawText(Form("%s", trigger_str.c_str()), 0.67,0.75,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), 0.67,0.69,1,14);
  drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.67,0.63,1,14);
  drawText(dijet_label.c_str(), 0.67,0.57,1,14);
  c_sub_jet_time_cent_overlay->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_time_cent_overlay->GetName(), isMB));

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

  TLegend *leg_sub_jet_mbd_time_cent = new TLegend(0.18, 0.60, 0.49, 0.88);
  SetLegendStyle(leg_sub_jet_mbd_time_cent);
  leg_sub_jet_mbd_time_cent->SetTextSize(0.028);
  leg_sub_jet_mbd_time_cent->AddEntry(h_sub_jet_mbd_time_all_norm, "0-100%", "pe");
  for(int ic = 0; ic < nCentBins; ++ic){
    h_sub_jet_mbd_time_cent_norm[ic]->SetMarkerColor(color[ic]);
    h_sub_jet_mbd_time_cent_norm[ic]->SetLineColor(color[ic]);
    h_sub_jet_mbd_time_cent_norm[ic]->SetLineWidth(2);
    h_sub_jet_mbd_time_cent_norm[ic]->SetMarkerStyle(kFullCircle);
    h_sub_jet_mbd_time_cent_norm[ic]->SetMarkerSize(1.0);
    h_sub_jet_mbd_time_cent_norm[ic]->Draw("hist same");
    h_sub_jet_mbd_time_cent_norm[ic]->Draw("PE same");
    leg_sub_jet_mbd_time_cent->AddEntry(h_sub_jet_mbd_time_cent_norm[ic], cent_str[ic].c_str(), "pe");
  }
  leg_sub_jet_mbd_time_cent->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal",0.67, 0.89,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.67, 0.83,1,21);
  drawText(Form("%s", trigger_str.c_str()), 0.67,0.75,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), 0.67,0.69,1,14);
  drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.67,0.63,1,14);
  drawText(dijet_label.c_str(), 0.67,0.57,1,14);
  c_sub_jet_mbd_time_cent_overlay->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_mbd_time_cent_overlay->GetName(), isMB));

  if(h_sub_jet_mbd_time_emcalfracgt015 && !applyEmcalFracCut){
    TCanvas *c_sub_jet_mbd_time_cent_overlay_emcalfracgt015 =
      new TCanvas("c_sub_jet_mbd_time_cent_overlay_emcalfracgt015", "", 760, 620);
    c_sub_jet_mbd_time_cent_overlay_emcalfracgt015->cd();
    c_sub_jet_mbd_time_cent_overlay_emcalfracgt015->SetTicks(1,1);
    c_sub_jet_mbd_time_cent_overlay_emcalfracgt015->SetLeftMargin(0.14);
    c_sub_jet_mbd_time_cent_overlay_emcalfracgt015->SetRightMargin(0.05);
    c_sub_jet_mbd_time_cent_overlay_emcalfracgt015->SetTopMargin(0.06);
    c_sub_jet_mbd_time_cent_overlay_emcalfracgt015->SetBottomMargin(0.11);
    c_sub_jet_mbd_time_cent_overlay_emcalfracgt015->SetLogy();

    TH1D* h_all_norm = (TH1D*)h_sub_jet_mbd_time_emcalfracgt015->Clone("h_sub_jet_mbd_time_emcalfracgt015_all_norm");
    h_all_norm->SetDirectory(nullptr);
    if(h_all_norm->Integral() > 0) h_all_norm->Scale(1. / h_all_norm->Integral());
    h_all_norm->SetLineColor(kBlack);
    h_all_norm->SetMarkerColor(kBlack);
    h_all_norm->SetLineWidth(3);
    h_all_norm->SetMarkerStyle(kOpenCircle);
    h_all_norm->SetMarkerSize(1.1);
    h_all_norm->GetXaxis()->SetTitle("Jet time - MBD mean time (ns)");
    h_all_norm->GetYaxis()->SetTitle("Normalized counts");
    h_all_norm->GetXaxis()->CenterTitle();
    h_all_norm->GetYaxis()->CenterTitle();
    h_all_norm->GetXaxis()->SetRangeUser(-60., 60.);

    double overlay_max = h_all_norm->GetMaximum();
    TH1D* h_cent_norm[nCentBins];
    for(int ic = 0; ic < nCentBins; ++ic){
      h_cent_norm[ic] = nullptr;
      if(!h_sub_jet_mbd_time_emcalfracgt015_cent[ic]) continue;
      h_cent_norm[ic] = (TH1D*)h_sub_jet_mbd_time_emcalfracgt015_cent[ic]->Clone(
        Form("h_sub_jet_mbd_time_emcalfracgt015_cent_norm_%d", ic));
      h_cent_norm[ic]->SetDirectory(nullptr);
      if(h_cent_norm[ic]->Integral() > 0) h_cent_norm[ic]->Scale(1. / h_cent_norm[ic]->Integral());
      overlay_max = std::max(overlay_max, h_cent_norm[ic]->GetMaximum());
    }
    h_all_norm->GetYaxis()->SetRangeUser(1e-7, std::max(0.12, overlay_max * 1.45));
    h_all_norm->Draw("hist");
    h_all_norm->Draw("PE same");

    TLegend *leg = new TLegend(0.18, 0.60, 0.49, 0.88);
    SetLegendStyle(leg);
    leg->SetTextSize(0.028);
    leg->AddEntry(h_all_norm, "0-100%", "pe");
    for(int ic = 0; ic < nCentBins; ++ic){
      if(!h_cent_norm[ic]) continue;
      h_cent_norm[ic]->SetMarkerColor(color[ic]);
      h_cent_norm[ic]->SetLineColor(color[ic]);
      h_cent_norm[ic]->SetLineWidth(2);
      h_cent_norm[ic]->SetMarkerStyle(kFullCircle);
      h_cent_norm[ic]->SetMarkerSize(1.0);
      h_cent_norm[ic]->Draw("hist same");
      h_cent_norm[ic]->Draw("PE same");
      leg->AddEntry(h_cent_norm[ic], cent_str[ic].c_str(), "pe");
    }
    leg->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal",0.67, 0.89,1,21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.67, 0.83,1,21);
    drawText(Form("%s", trigger_str.c_str()), 0.67,0.75,1,14);
    drawText(Form("|v_{z}| < %.f cm", vzcut), 0.67,0.69,1,14);
    drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.67,0.63,1,14);
    drawText(emcal_frac_label.c_str(), 0.67,0.57,1,14);
    drawText(dijet_label.c_str(), 0.67,0.51,1,14);
    c_sub_jet_mbd_time_cent_overlay_emcalfracgt015->SaveAs(
      Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_mbd_time_cent_overlay_emcalfracgt015->GetName(), isMB));
  }

  if(h_sub_jet_mbd_time_pt40_nodijet){
    const char* pt40_canvas_name = applyDijetCut
      ? "c_sub_jet_mbd_time_cent_overlay_pt40_dijet"
      : "c_sub_jet_mbd_time_cent_overlay_pt40_nodijet";
    TCanvas *c_sub_jet_mbd_time_cent_overlay_pt40_nodijet = new TCanvas(pt40_canvas_name, "", 760, 620);
    c_sub_jet_mbd_time_cent_overlay_pt40_nodijet->cd();
    c_sub_jet_mbd_time_cent_overlay_pt40_nodijet->SetTicks(1,1);
    c_sub_jet_mbd_time_cent_overlay_pt40_nodijet->SetLeftMargin(0.14);
    c_sub_jet_mbd_time_cent_overlay_pt40_nodijet->SetRightMargin(0.05);
    c_sub_jet_mbd_time_cent_overlay_pt40_nodijet->SetTopMargin(0.06);
    c_sub_jet_mbd_time_cent_overlay_pt40_nodijet->SetBottomMargin(0.11);
    c_sub_jet_mbd_time_cent_overlay_pt40_nodijet->SetLogy();

    TH1D* h_sub_jet_mbd_time_pt40_nodijet_all_norm =
      (TH1D*)h_sub_jet_mbd_time_pt40_nodijet->Clone("h_sub_jet_mbd_time_pt40_nodijet_all_norm");
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->SetDirectory(nullptr);
    if(h_sub_jet_mbd_time_pt40_nodijet_all_norm->Integral() > 0) {
      h_sub_jet_mbd_time_pt40_nodijet_all_norm->Scale(1. / h_sub_jet_mbd_time_pt40_nodijet_all_norm->Integral());
    }
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->SetLineColor(kBlack);
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->SetMarkerColor(kBlack);
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->SetLineWidth(3);
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->SetMarkerStyle(kOpenCircle);
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->SetMarkerSize(1.1);
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->GetXaxis()->SetTitle("Jet time - MBD mean time (ns)");
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->GetYaxis()->SetTitle("Normalized counts");
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->GetXaxis()->CenterTitle();
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->GetYaxis()->CenterTitle();
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->GetXaxis()->SetRangeUser(-60., 60.);

    double mbd_time_overlay_pt40_max = h_sub_jet_mbd_time_pt40_nodijet_all_norm->GetMaximum();
    TH1D* h_sub_jet_mbd_time_pt40_nodijet_cent_norm[nCentBins];
    for(int ic = 0; ic < nCentBins; ++ic){
      h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic] =
        (TH1D*)h_sub_jet_mbd_time_pt40_nodijet_cent[ic]->Clone(Form("h_sub_jet_mbd_time_pt40_nodijet_cent_norm_%d", ic));
      h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->SetDirectory(nullptr);
      if(h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->Integral() > 0) {
        h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->Scale(1. / h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->Integral());
      }
      mbd_time_overlay_pt40_max = std::max(mbd_time_overlay_pt40_max, h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->GetMaximum());
    }
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->GetYaxis()->SetRangeUser(1e-3, std::max(0.12, mbd_time_overlay_pt40_max * 1.45));
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->Draw("hist");
    h_sub_jet_mbd_time_pt40_nodijet_all_norm->Draw("PE same");

    TLegend *leg_sub_jet_mbd_time_pt40_nodijet_cent = new TLegend(0.18, 0.60, 0.49, 0.88);
    SetLegendStyle(leg_sub_jet_mbd_time_pt40_nodijet_cent);
    leg_sub_jet_mbd_time_pt40_nodijet_cent->SetTextSize(0.028);
    leg_sub_jet_mbd_time_pt40_nodijet_cent->AddEntry(h_sub_jet_mbd_time_pt40_nodijet_all_norm, "0-100%", "pe");
    for(int ic = 0; ic < nCentBins; ++ic){
      h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->SetMarkerColor(color[ic]);
      h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->SetLineColor(color[ic]);
      h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->SetLineWidth(2);
      h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->SetMarkerStyle(kFullCircle);
      h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->SetMarkerSize(1.0);
      h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->Draw("hist same");
      h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic]->Draw("PE same");
      leg_sub_jet_mbd_time_pt40_nodijet_cent->AddEntry(h_sub_jet_mbd_time_pt40_nodijet_cent_norm[ic], cent_str[ic].c_str(), "pe");
    }
    leg_sub_jet_mbd_time_pt40_nodijet_cent->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal",0.67, 0.89,1,21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.67, 0.83,1,21);
    drawText(Form("%s", trigger_str.c_str()), 0.67,0.75,1,14);
    drawText(Form("|v_{z}| < %.f cm", vzcut), 0.67,0.69,1,14);
    drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.67,0.63,1,14);
    drawText("p_{T}^{jet} > 40 GeV", 0.67,0.57,1,14);
    drawText(dijet_label.c_str(), 0.67,0.51,1,14);
    c_sub_jet_mbd_time_cent_overlay_pt40_nodijet->SaveAs(
      Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_mbd_time_cent_overlay_pt40_nodijet->GetName(), isMB));
  }

  for(int ipt = 0; ipt < n_timing_frac_pt_bins; ++ipt){
    if(!h_sub_jet_mbd_time_nodijet_ptbin[ipt]) continue;
    TCanvas *c_sub_jet_mbd_time_cent_overlay_nodijet_ptbin =
      new TCanvas(Form("c_sub_jet_mbd_time_cent_overlay_%s_ptbin_%d",
                       applyDijetCut ? "dijet" : "nodijet", ipt), "", 760, 620);
    c_sub_jet_mbd_time_cent_overlay_nodijet_ptbin->cd();
    c_sub_jet_mbd_time_cent_overlay_nodijet_ptbin->SetTicks(1,1);
    c_sub_jet_mbd_time_cent_overlay_nodijet_ptbin->SetLeftMargin(0.14);
    c_sub_jet_mbd_time_cent_overlay_nodijet_ptbin->SetRightMargin(0.05);
    c_sub_jet_mbd_time_cent_overlay_nodijet_ptbin->SetTopMargin(0.06);
    c_sub_jet_mbd_time_cent_overlay_nodijet_ptbin->SetBottomMargin(0.11);
    c_sub_jet_mbd_time_cent_overlay_nodijet_ptbin->SetLogy();

    const int timing_mbd_rebin = applyDijetCut
      ? timing_mbd_rebin_by_ptbin_dijet[ipt]
      : timing_mbd_rebin_by_ptbin_nodijet[ipt];

    TH1D* h_all_norm = (TH1D*)h_sub_jet_mbd_time_nodijet_ptbin[ipt]->Clone(
      Form("h_sub_jet_mbd_time_nodijet_ptbin_%d_all_norm", ipt));
    h_all_norm->SetDirectory(nullptr);
    h_all_norm->Rebin(timing_mbd_rebin);
    if(h_all_norm->Integral() > 0) h_all_norm->Scale(1. / h_all_norm->Integral());
    h_all_norm->SetLineColor(kBlack);
    h_all_norm->SetMarkerColor(kBlack);
    h_all_norm->SetLineWidth(3);
    h_all_norm->SetMarkerStyle(kOpenCircle);
    h_all_norm->SetMarkerSize(1.1);
    h_all_norm->GetXaxis()->SetTitle("Jet time - MBD mean time (ns)");
    h_all_norm->GetYaxis()->SetTitle("Normalized counts");
    h_all_norm->GetXaxis()->CenterTitle();
    h_all_norm->GetYaxis()->CenterTitle();
    h_all_norm->GetXaxis()->SetRangeUser(-60., 60.);

    double overlay_max = h_all_norm->GetMaximum();
    double overlay_min_positive = getPositiveMinimum(h_all_norm);
    TH1D* h_cent_norm[nCentBins];
    for(int ic = 0; ic < nCentBins; ++ic){
      h_cent_norm[ic] = nullptr;
      if(!h_sub_jet_mbd_time_nodijet_ptbin_cent[ipt][ic]) continue;
      h_cent_norm[ic] = (TH1D*)h_sub_jet_mbd_time_nodijet_ptbin_cent[ipt][ic]->Clone(
        Form("h_sub_jet_mbd_time_nodijet_ptbin_%d_cent_norm_%d", ipt, ic));
      h_cent_norm[ic]->SetDirectory(nullptr);
      h_cent_norm[ic]->Rebin(timing_mbd_rebin);
      if(h_cent_norm[ic]->Integral() > 0) h_cent_norm[ic]->Scale(1. / h_cent_norm[ic]->Integral());
      overlay_max = std::max(overlay_max, h_cent_norm[ic]->GetMaximum());
      const double this_min_positive = getPositiveMinimum(h_cent_norm[ic]);
      if(this_min_positive > 0.0 && (overlay_min_positive <= 0.0 || this_min_positive < overlay_min_positive)){
        overlay_min_positive = this_min_positive;
      }
    }
    const double overlay_ymin = (overlay_min_positive > 0.0)
      ? std::max(1e-6, overlay_min_positive / 3.0)
      : 1e-6;
    h_all_norm->GetYaxis()->SetRangeUser(overlay_ymin, std::max(0.12, overlay_max * 1.45));
    h_all_norm->Draw("hist");
    h_all_norm->Draw("PE same");

    TLegend *leg_ptbin = new TLegend(0.18, 0.58, 0.49, 0.88);
    SetLegendStyle(leg_ptbin);
    leg_ptbin->SetTextSize(0.028);
    leg_ptbin->AddEntry(h_all_norm, "0-100%", "pe");
    for(int ic = 0; ic < nCentBins; ++ic){
      if(!h_cent_norm[ic]) continue;
      h_cent_norm[ic]->SetMarkerColor(color[ic]);
      h_cent_norm[ic]->SetLineColor(color[ic]);
      h_cent_norm[ic]->SetLineWidth(2);
      h_cent_norm[ic]->SetMarkerStyle(kFullCircle);
      h_cent_norm[ic]->SetMarkerSize(1.0);
      h_cent_norm[ic]->Draw("hist same");
      h_cent_norm[ic]->Draw("PE same");
      leg_ptbin->AddEntry(h_cent_norm[ic], cent_str[ic].c_str(), "pe");
    }
    leg_ptbin->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal",0.67, 0.89,1,21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.67, 0.83,1,21);
    drawText(Form("%s", trigger_str.c_str()), 0.67,0.75,1,14);
    drawText(Form("|v_{z}| < %.f cm", vzcut), 0.67,0.69,1,14);
    drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.67,0.63,1,14);
    drawText(Form("%.0f < p_{T}^{jet} < %.0f GeV", timing_frac_pt_bins[ipt], timing_frac_pt_bins[ipt + 1]), 0.67,0.57,1,14);
    drawText(dijet_label.c_str(), 0.67,0.51,1,14);
    c_sub_jet_mbd_time_cent_overlay_nodijet_ptbin->SaveAs(
      Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_mbd_time_cent_overlay_nodijet_ptbin->GetName(), isMB));

    if(h_sub_jet_mbd_time_lowemfraconly_ptbin[ipt]){
      TCanvas *c_sub_jet_mbd_time_cent_overlay_lowemfraconly_ptbin =
        new TCanvas(Form("c_sub_jet_mbd_time_cent_overlay_%s_ptbin_%d_isMB%d_lowemfraconly",
                         applyDijetCut ? "dijet" : "nodijet", ipt, isMB), "", 760, 620);
      c_sub_jet_mbd_time_cent_overlay_lowemfraconly_ptbin->cd();
      c_sub_jet_mbd_time_cent_overlay_lowemfraconly_ptbin->SetTicks(1,1);
      c_sub_jet_mbd_time_cent_overlay_lowemfraconly_ptbin->SetLeftMargin(0.14);
      c_sub_jet_mbd_time_cent_overlay_lowemfraconly_ptbin->SetRightMargin(0.05);
      c_sub_jet_mbd_time_cent_overlay_lowemfraconly_ptbin->SetTopMargin(0.06);
      c_sub_jet_mbd_time_cent_overlay_lowemfraconly_ptbin->SetBottomMargin(0.11);
      c_sub_jet_mbd_time_cent_overlay_lowemfraconly_ptbin->SetLogy();

      TH1D* h_all_lowemfrac_norm = (TH1D*)h_sub_jet_mbd_time_lowemfraconly_ptbin[ipt]->Clone(
        Form("h_sub_jet_mbd_time_lowemfraconly_ptbin_%d_all_norm", ipt));
      h_all_lowemfrac_norm->SetDirectory(nullptr);
      h_all_lowemfrac_norm->Rebin(timing_mbd_rebin);
      if(h_all_lowemfrac_norm->Integral() > 0) h_all_lowemfrac_norm->Scale(1. / h_all_lowemfrac_norm->Integral());
      h_all_lowemfrac_norm->SetLineColor(kBlack);
      h_all_lowemfrac_norm->SetMarkerColor(kBlack);
      h_all_lowemfrac_norm->SetLineWidth(3);
      h_all_lowemfrac_norm->SetMarkerStyle(kOpenCircle);
      h_all_lowemfrac_norm->SetMarkerSize(1.1);
      h_all_lowemfrac_norm->GetXaxis()->SetTitle("Jet time - MBD mean time (ns)");
      h_all_lowemfrac_norm->GetYaxis()->SetTitle("Normalized counts");
      h_all_lowemfrac_norm->GetXaxis()->CenterTitle();
      h_all_lowemfrac_norm->GetYaxis()->CenterTitle();
      h_all_lowemfrac_norm->GetXaxis()->SetRangeUser(-60., 60.);

      double lowemfrac_overlay_max = h_all_lowemfrac_norm->GetMaximum();
      double lowemfrac_overlay_min_positive = getPositiveMinimum(h_all_lowemfrac_norm);
      TH1D* h_cent_lowemfrac_norm[nCentBins];
      for(int ic = 0; ic < nCentBins; ++ic){
        h_cent_lowemfrac_norm[ic] = nullptr;
        if(!h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[ipt][ic]) continue;
        h_cent_lowemfrac_norm[ic] = (TH1D*)h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[ipt][ic]->Clone(
          Form("h_sub_jet_mbd_time_lowemfraconly_ptbin_%d_cent_norm_%d", ipt, ic));
        h_cent_lowemfrac_norm[ic]->SetDirectory(nullptr);
        h_cent_lowemfrac_norm[ic]->Rebin(timing_mbd_rebin);
        if(h_cent_lowemfrac_norm[ic]->Integral() > 0) h_cent_lowemfrac_norm[ic]->Scale(1. / h_cent_lowemfrac_norm[ic]->Integral());
        lowemfrac_overlay_max = std::max(lowemfrac_overlay_max, h_cent_lowemfrac_norm[ic]->GetMaximum());
        const double this_min_positive = getPositiveMinimum(h_cent_lowemfrac_norm[ic]);
        if(this_min_positive > 0.0 && (lowemfrac_overlay_min_positive <= 0.0 || this_min_positive < lowemfrac_overlay_min_positive)){
          lowemfrac_overlay_min_positive = this_min_positive;
        }
      }
      if(lowemfrac_overlay_min_positive <= 0.0) lowemfrac_overlay_min_positive = 1e-4;
      h_all_lowemfrac_norm->GetYaxis()->SetRangeUser(lowemfrac_overlay_min_positive * 0.7,
                                                     std::max(0.12, lowemfrac_overlay_max * 1.45));
      h_all_lowemfrac_norm->Draw("hist");
      h_all_lowemfrac_norm->Draw("PE same");

      TLegend *leg_lowemfrac = new TLegend(0.18, 0.60, 0.49, 0.88);
      SetLegendStyle(leg_lowemfrac);
      leg_lowemfrac->SetTextSize(0.028);
      leg_lowemfrac->AddEntry(h_all_lowemfrac_norm, "0-100%", "pe");
      for(int ic = 0; ic < nCentBins; ++ic){
        if(!h_cent_lowemfrac_norm[ic]) continue;
        h_cent_lowemfrac_norm[ic]->SetMarkerColor(color[ic]);
        h_cent_lowemfrac_norm[ic]->SetLineColor(color[ic]);
        h_cent_lowemfrac_norm[ic]->SetLineWidth(2);
        h_cent_lowemfrac_norm[ic]->SetMarkerStyle(kFullCircle);
        h_cent_lowemfrac_norm[ic]->SetMarkerSize(1.0);
        h_cent_lowemfrac_norm[ic]->Draw("hist same");
        h_cent_lowemfrac_norm[ic]->Draw("PE same");
        leg_lowemfrac->AddEntry(h_cent_lowemfrac_norm[ic], cent_str[ic].c_str(), "pe");
      }
      leg_lowemfrac->Draw("same");

      drawText("#bf{#it{sPHENIX}} Internal",0.67, 0.89,1,21);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.67, 0.83,1,21);
      drawText(Form("%s", trigger_str.c_str()), 0.67,0.75,1,14);
      drawText(Form("|v_{z}| < %.f cm", vzcut), 0.67,0.69,1,14);
      drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.67,0.63,1,14);
      drawText(Form("%.0f < p_{T}^{jet} < %.0f GeV", timing_frac_pt_bins[ipt], timing_frac_pt_bins[ipt + 1]), 0.67,0.57,1,14);
      drawText(Form("f_{EM} > %.2f only", kJetEmcalMinFractionCut), 0.67,0.51,1,14);
      drawText(applyDijetCut ? "Dijet cut" : "No dijet cut", 0.67,0.45,1,14);
      c_sub_jet_mbd_time_cent_overlay_lowemfraconly_ptbin->SaveAs(
        Form("%s/%s.pdf", plotdir.c_str(), c_sub_jet_mbd_time_cent_overlay_lowemfraconly_ptbin->GetName()));
    }
  }

  // Corrected MBD-time overlay (per-jet EMCal-frac timing shift applied at fill time).
  // Native binning is 400 bins over [-40, 40] (0.2 ns/bin) so we can use a finer rebin.
  if(applyTimeShiftCorrection){
    // Native: 400 bins over [-40, 40] = 0.2 ns/bin. Final bin width = 0.2 * rebin ns.
    // Sized so per-bin stats are similar to the existing raw overlay but ~2.5x finer bins.
    const int timing_mbd_corrected_rebin_by_ptbin_dijet[]   = {2, 2, 4, 4, 5, 20};
    const int timing_mbd_corrected_rebin_by_ptbin_nodijet[] = {2, 2, 2, 2, 2, 4};
    for(int ipt = 0; ipt < n_timing_frac_pt_bins; ++ipt){
      TH1D* h_all = (TH1D*)f->Get(Form("h_sub_jet_mbd_time_corrected_nodijet_ptbin_%d", ipt));
      if(!h_all) continue;
      TCanvas *c_corr =
        new TCanvas(Form("c_sub_jet_mbd_time_cent_overlay_%s_ptbin_%d_corrected",
                         applyDijetCut ? "dijet" : "nodijet", ipt), "", 760, 620);
      c_corr->cd();
      c_corr->SetTicks(1,1);
      c_corr->SetLeftMargin(0.14);
      c_corr->SetRightMargin(0.05);
      c_corr->SetTopMargin(0.06);
      c_corr->SetBottomMargin(0.11);
      c_corr->SetLogy();

      const int corr_rebin = applyDijetCut
        ? timing_mbd_corrected_rebin_by_ptbin_dijet[ipt]
        : timing_mbd_corrected_rebin_by_ptbin_nodijet[ipt];

      TH1D* h_corr_all_norm = (TH1D*)h_all->Clone(
        Form("h_sub_jet_mbd_time_corrected_nodijet_ptbin_%d_all_norm", ipt));
      h_corr_all_norm->SetDirectory(nullptr);
      if(corr_rebin > 1) h_corr_all_norm->Rebin(corr_rebin);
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
      h_corr_all_norm->GetXaxis()->SetRangeUser(-40., 40.);

      double corr_overlay_max = h_corr_all_norm->GetMaximum();
      double corr_overlay_min_positive = getPositiveMinimum(h_corr_all_norm);
      TH1D* h_corr_cent_norm[nCentBins];
      for(int ic = 0; ic < nCentBins; ++ic){
        h_corr_cent_norm[ic] = nullptr;
        TH1D* h_in = (TH1D*)f->Get(Form("h_sub_jet_mbd_time_corrected_nodijet_ptbin_%d_cent_%d", ipt, ic));
        if(!h_in) continue;
        h_corr_cent_norm[ic] = (TH1D*)h_in->Clone(
          Form("h_sub_jet_mbd_time_corrected_nodijet_ptbin_%d_cent_norm_%d", ipt, ic));
        h_corr_cent_norm[ic]->SetDirectory(nullptr);
        if(corr_rebin > 1) h_corr_cent_norm[ic]->Rebin(corr_rebin);
        if(h_corr_cent_norm[ic]->Integral() > 0) h_corr_cent_norm[ic]->Scale(1. / h_corr_cent_norm[ic]->Integral());
        corr_overlay_max = std::max(corr_overlay_max, h_corr_cent_norm[ic]->GetMaximum());
        const double this_min_positive = getPositiveMinimum(h_corr_cent_norm[ic]);
        if(this_min_positive > 0.0 && (corr_overlay_min_positive <= 0.0 || this_min_positive < corr_overlay_min_positive)){
          corr_overlay_min_positive = this_min_positive;
        }
      }
      const double corr_ymin = (corr_overlay_min_positive > 0.0)
        ? std::max(1e-6, corr_overlay_min_positive / 3.0)
        : 1e-6;
      h_corr_all_norm->GetYaxis()->SetRangeUser(corr_ymin, std::max(0.12, corr_overlay_max * 1.45));
      h_corr_all_norm->Draw("hist");
      h_corr_all_norm->Draw("PE same");

      TLegend *leg_corr = new TLegend(0.18, 0.58, 0.49, 0.88);
      SetLegendStyle(leg_corr);
      leg_corr->SetTextSize(0.028);
      leg_corr->AddEntry(h_corr_all_norm, "0-100%", "pe");
      for(int ic = 0; ic < nCentBins; ++ic){
        if(!h_corr_cent_norm[ic]) continue;
        h_corr_cent_norm[ic]->SetMarkerColor(color[ic]);
        h_corr_cent_norm[ic]->SetLineColor(color[ic]);
        h_corr_cent_norm[ic]->SetLineWidth(2);
        h_corr_cent_norm[ic]->SetMarkerStyle(kFullCircle);
        h_corr_cent_norm[ic]->SetMarkerSize(1.0);
        h_corr_cent_norm[ic]->Draw("hist same");
        h_corr_cent_norm[ic]->Draw("PE same");
        leg_corr->AddEntry(h_corr_cent_norm[ic], cent_str[ic].c_str(), "pe");
      }
      leg_corr->Draw("same");

      drawText("#bf{#it{sPHENIX}} Internal",0.67, 0.89,1,21);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.67, 0.83,1,21);
      drawText(Form("%s", trigger_str.c_str()), 0.67,0.75,1,14);
      drawText(Form("|v_{z}| < %.f cm", vzcut), 0.67,0.69,1,14);
      drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.67,0.63,1,14);
      drawText(Form("%.0f < p_{T}^{jet} < %.0f GeV", timing_frac_pt_bins[ipt], timing_frac_pt_bins[ipt + 1]), 0.67,0.57,1,14);
      drawText(dijet_label.c_str(), 0.67,0.51,1,14);
      drawText("EMCal time-shift corrected", 0.67,0.45,1,14);
      c_corr->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_corr->GetName(), isMB));
    }
  }

	  for(int ipt = 0; ipt < n_timing_frac_pt_bins; ++ipt){
	    if(!h_sub_jet_emcalfrac_ptbin[ipt]) continue;
	    TCanvas *c_sub_jet_emcalfrac_cent_overlay_ptbin =
	      new TCanvas(Form("c_sub_jet_emcalfrac_cent_overlay_%s_ptbin_%d",
	                       applyDijetCut ? "dijet" : "nodijet", ipt), "", 760, 620);
	    c_sub_jet_emcalfrac_cent_overlay_ptbin->cd();
	    c_sub_jet_emcalfrac_cent_overlay_ptbin->SetTicks(1,1);
	    c_sub_jet_emcalfrac_cent_overlay_ptbin->SetLeftMargin(0.14);
	    c_sub_jet_emcalfrac_cent_overlay_ptbin->SetRightMargin(0.32);
	    c_sub_jet_emcalfrac_cent_overlay_ptbin->SetTopMargin(0.06);
	    c_sub_jet_emcalfrac_cent_overlay_ptbin->SetBottomMargin(0.11);
	    c_sub_jet_emcalfrac_cent_overlay_ptbin->SetLogy();

	    const int emcalfrac_rebin = emcalfrac_rebin_by_ptbin[ipt];
	    TH1D* h_all_norm = (TH1D*)h_sub_jet_emcalfrac_ptbin[ipt]->Clone(
	      Form("h_sub_jet_emcalfrac_ptbin_%d_all_norm", ipt));
	    h_all_norm->SetDirectory(nullptr);
	    if(emcalfrac_rebin > 1) h_all_norm->Rebin(emcalfrac_rebin);
	    if(h_all_norm->Integral() > 0) h_all_norm->Scale(1. / h_all_norm->Integral());
	    h_all_norm->SetLineColor(kBlack);
	    h_all_norm->SetMarkerColor(kBlack);
	    h_all_norm->SetLineWidth(3);
	    h_all_norm->SetMarkerStyle(kOpenCircle);
	    h_all_norm->SetMarkerSize(1.1);
	    h_all_norm->GetXaxis()->SetTitle("EMCal energy fraction");
	    h_all_norm->GetYaxis()->SetTitle("Normalized counts");
	    h_all_norm->GetXaxis()->CenterTitle();
	    h_all_norm->GetYaxis()->CenterTitle();
	    h_all_norm->GetXaxis()->SetRangeUser(0., 1.);

	    double overlay_max = h_all_norm->GetMaximum();
	    double overlay_min_positive = getPositiveMinimum(h_all_norm);
	    TH1D* h_cent_norm[nCentBins];
	    for(int ic = 0; ic < nCentBins; ++ic){
	      h_cent_norm[ic] = nullptr;
	      if(!h_sub_jet_emcalfrac_ptbin_cent[ipt][ic]) continue;
	      h_cent_norm[ic] = (TH1D*)h_sub_jet_emcalfrac_ptbin_cent[ipt][ic]->Clone(
	        Form("h_sub_jet_emcalfrac_ptbin_%d_cent_norm_%d", ipt, ic));
	      h_cent_norm[ic]->SetDirectory(nullptr);
	      if(emcalfrac_rebin > 1) h_cent_norm[ic]->Rebin(emcalfrac_rebin);
	      if(h_cent_norm[ic]->Integral() > 0) h_cent_norm[ic]->Scale(1. / h_cent_norm[ic]->Integral());
	      overlay_max = std::max(overlay_max, h_cent_norm[ic]->GetMaximum());
	      const double this_min_positive = getPositiveMinimum(h_cent_norm[ic]);
	      if(this_min_positive > 0.0 && (overlay_min_positive <= 0.0 || this_min_positive < overlay_min_positive)){
	        overlay_min_positive = this_min_positive;
	      }
	    }
	    const double overlay_ymin = (overlay_min_positive > 0.0)
	      ? std::max(1e-6, overlay_min_positive / 3.0)
	      : 1e-6;
	    h_all_norm->GetYaxis()->SetRangeUser(overlay_ymin, std::max(0.12, overlay_max * 5.0));
	    h_all_norm->Draw("hist");
	    h_all_norm->Draw("PE same");

	    TLegend *leg_ptbin = new TLegend(0.18, 0.58, 0.49, 0.88);
	    SetLegendStyle(leg_ptbin);
	    leg_ptbin->SetTextSize(0.028);
	    leg_ptbin->AddEntry(h_all_norm, "0-100%", "pe");
	    for(int ic = 0; ic < nCentBins; ++ic){
	      if(!h_cent_norm[ic]) continue;
	      h_cent_norm[ic]->SetMarkerColor(color[ic]);
	      h_cent_norm[ic]->SetLineColor(color[ic]);
	      h_cent_norm[ic]->SetLineWidth(2);
	      h_cent_norm[ic]->SetMarkerStyle(kFullCircle);
	      h_cent_norm[ic]->SetMarkerSize(1.0);
	      h_cent_norm[ic]->Draw("hist same");
	      h_cent_norm[ic]->Draw("PE same");
	      leg_ptbin->AddEntry(h_cent_norm[ic], cent_str[ic].c_str(), "pe");
	    }
	    leg_ptbin->Draw("same");

	    drawText("#bf{#it{sPHENIX}} Internal",0.69, 0.89,1,21);
	    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.69, 0.83,1,21);
	    drawText(Form("%s", trigger_str.c_str()), 0.69,0.75,1,14);
	    drawText(Form("|v_{z}| < %.f cm", vzcut), 0.69,0.69,1,14);
	    drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.69,0.63,1,14);
	    drawText(Form("%.0f < p_{T}^{jet} < %.0f GeV", timing_frac_pt_bins[ipt], timing_frac_pt_bins[ipt + 1]), 0.69,0.57,1,14);
	    drawText(dijet_label.c_str(), 0.69,0.51,1,14);
	    c_sub_jet_emcalfrac_cent_overlay_ptbin->SaveAs(
	      Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_emcalfrac_cent_overlay_ptbin->GetName(), isMB));
	  }

	  for(int ipt = 0; ipt < n_timing_frac_pt_bins; ++ipt){
	    if(!h_sub_jet_emcalfrac_timecut_ptbin[ipt]) continue;
	    TCanvas *c_sub_jet_emcalfrac_timecut_cent_overlay_ptbin =
	      new TCanvas(Form("c_sub_jet_emcalfrac_timecut_cent_overlay_%s_ptbin_%d",
	                       applyDijetCut ? "dijet" : "nodijet", ipt), "", 760, 620);
	    c_sub_jet_emcalfrac_timecut_cent_overlay_ptbin->cd();
	    c_sub_jet_emcalfrac_timecut_cent_overlay_ptbin->SetTicks(1,1);
	    c_sub_jet_emcalfrac_timecut_cent_overlay_ptbin->SetLeftMargin(0.14);
	    c_sub_jet_emcalfrac_timecut_cent_overlay_ptbin->SetRightMargin(0.32);
	    c_sub_jet_emcalfrac_timecut_cent_overlay_ptbin->SetTopMargin(0.06);
	    c_sub_jet_emcalfrac_timecut_cent_overlay_ptbin->SetBottomMargin(0.11);
	    c_sub_jet_emcalfrac_timecut_cent_overlay_ptbin->SetLogy();

	    const int emcalfrac_rebin = emcalfrac_rebin_by_ptbin[ipt];
	    TH1D* h_all_norm = (TH1D*)h_sub_jet_emcalfrac_timecut_ptbin[ipt]->Clone(
	      Form("h_sub_jet_emcalfrac_timecut_ptbin_%d_all_norm", ipt));
	    h_all_norm->SetDirectory(nullptr);
	    if(emcalfrac_rebin > 1) h_all_norm->Rebin(emcalfrac_rebin);
	    if(h_all_norm->Integral() > 0) h_all_norm->Scale(1. / h_all_norm->Integral());
	    h_all_norm->SetLineColor(kBlack);
	    h_all_norm->SetMarkerColor(kBlack);
	    h_all_norm->SetLineWidth(3);
	    h_all_norm->SetMarkerStyle(kOpenCircle);
	    h_all_norm->SetMarkerSize(1.1);
	    h_all_norm->GetXaxis()->SetTitle("EMCal energy fraction");
	    h_all_norm->GetYaxis()->SetTitle("Normalized counts");
	    h_all_norm->GetXaxis()->CenterTitle();
	    h_all_norm->GetYaxis()->CenterTitle();
	    h_all_norm->GetXaxis()->SetRangeUser(0., 1.);

	    double overlay_max = h_all_norm->GetMaximum();
	    double overlay_min_positive = getPositiveMinimum(h_all_norm);
	    TH1D* h_cent_norm[nCentBins];
	    for(int ic = 0; ic < nCentBins; ++ic){
	      h_cent_norm[ic] = nullptr;
	      if(!h_sub_jet_emcalfrac_timecut_ptbin_cent[ipt][ic]) continue;
	      h_cent_norm[ic] = (TH1D*)h_sub_jet_emcalfrac_timecut_ptbin_cent[ipt][ic]->Clone(
	        Form("h_sub_jet_emcalfrac_timecut_ptbin_%d_cent_norm_%d", ipt, ic));
	      h_cent_norm[ic]->SetDirectory(nullptr);
	      if(emcalfrac_rebin > 1) h_cent_norm[ic]->Rebin(emcalfrac_rebin);
	      if(h_cent_norm[ic]->Integral() > 0) h_cent_norm[ic]->Scale(1. / h_cent_norm[ic]->Integral());
	      overlay_max = std::max(overlay_max, h_cent_norm[ic]->GetMaximum());
	      const double this_min_positive = getPositiveMinimum(h_cent_norm[ic]);
	      if(this_min_positive > 0.0 && (overlay_min_positive <= 0.0 || this_min_positive < overlay_min_positive)){
	        overlay_min_positive = this_min_positive;
	      }
	    }
	    const double overlay_ymin = (overlay_min_positive > 0.0)
	      ? std::max(1e-6, overlay_min_positive / 3.0)
	      : 1e-6;
	    h_all_norm->GetYaxis()->SetRangeUser(overlay_ymin, std::max(0.12, overlay_max * 5.0));
	    h_all_norm->Draw("hist");
	    h_all_norm->Draw("PE same");

	    TLegend *leg_ptbin = new TLegend(0.18, 0.58, 0.49, 0.88);
	    SetLegendStyle(leg_ptbin);
	    leg_ptbin->SetTextSize(0.028);
	    leg_ptbin->AddEntry(h_all_norm, "0-100%", "pe");
	    for(int ic = 0; ic < nCentBins; ++ic){
	      if(!h_cent_norm[ic]) continue;
	      h_cent_norm[ic]->SetMarkerColor(color[ic]);
	      h_cent_norm[ic]->SetLineColor(color[ic]);
	      h_cent_norm[ic]->SetLineWidth(2);
	      h_cent_norm[ic]->SetMarkerStyle(kFullCircle);
	      h_cent_norm[ic]->SetMarkerSize(1.0);
	      h_cent_norm[ic]->Draw("hist same");
	      h_cent_norm[ic]->Draw("PE same");
	      leg_ptbin->AddEntry(h_cent_norm[ic], cent_str[ic].c_str(), "pe");
	    }
	    leg_ptbin->Draw("same");

	    drawText("#bf{#it{sPHENIX}} Internal",0.69, 0.89,1,21);
	    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.69, 0.83,1,21);
	    drawText(Form("%s", trigger_str.c_str()), 0.69,0.75,1,14);
	    drawText(Form("|v_{z}| < %.f cm", vzcut), 0.69,0.69,1,14);
	    drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.69,0.63,1,14);
	    drawText(Form("%.0f < p_{T}^{jet} < %.0f GeV", timing_frac_pt_bins[ipt], timing_frac_pt_bins[ipt + 1]), 0.69,0.57,1,14);
	    drawText(CorrTimingCutLabel().c_str(), 0.69,0.51,1,14);
	    drawText(dijet_label.c_str(), 0.69,0.45,1,14);
	    c_sub_jet_emcalfrac_timecut_cent_overlay_ptbin->SaveAs(
	      Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_emcalfrac_timecut_cent_overlay_ptbin->GetName(), isMB));
	  }

	  if(h_sub_jet_timing_frac_pt_denom && h_sub_jet_timing_frac_pt_num){
    TGraphErrors* g_sub_jet_timing_frac_pt_all =
      makeFractionGraph(h_sub_jet_timing_frac_pt_num, h_sub_jet_timing_frac_pt_denom, "g_sub_jet_timing_frac_pt_all");
    TGraphErrors* g_sub_jet_timing_frac_pt_cent[nCentBins];
    double timing_frac_max = 0.0;
    if(g_sub_jet_timing_frac_pt_all){
      for(int ip = 0; ip < g_sub_jet_timing_frac_pt_all->GetN(); ++ip){
        double x = 0.0, y = 0.0;
        g_sub_jet_timing_frac_pt_all->GetPoint(ip, x, y);
        timing_frac_max = std::max(timing_frac_max, y + g_sub_jet_timing_frac_pt_all->GetErrorY(ip));
      }
    }
    for(int ic = 0; ic < nCentBins; ++ic){
      g_sub_jet_timing_frac_pt_cent[ic] = makeFractionGraph(
        h_sub_jet_timing_frac_pt_num_cent[ic], h_sub_jet_timing_frac_pt_denom_cent[ic],
        Form("g_sub_jet_timing_frac_pt_cent_%d", ic));
      if(!g_sub_jet_timing_frac_pt_cent[ic]) continue;
      for(int ip = 0; ip < g_sub_jet_timing_frac_pt_cent[ic]->GetN(); ++ip){
        double x = 0.0, y = 0.0;
        g_sub_jet_timing_frac_pt_cent[ic]->GetPoint(ip, x, y);
        timing_frac_max = std::max(timing_frac_max, y + g_sub_jet_timing_frac_pt_cent[ic]->GetErrorY(ip));
      }
    }

    TCanvas *c_sub_jet_timing_frac_vs_pt_cent_overlay = new TCanvas("c_sub_jet_timing_frac_vs_pt_cent_overlay", "", 760, 620);
    c_sub_jet_timing_frac_vs_pt_cent_overlay->cd();
    gStyle->SetEndErrorSize(0);
    c_sub_jet_timing_frac_vs_pt_cent_overlay->SetTicks(1,1);
    c_sub_jet_timing_frac_vs_pt_cent_overlay->SetLeftMargin(0.14);
    c_sub_jet_timing_frac_vs_pt_cent_overlay->SetRightMargin(0.05);
    c_sub_jet_timing_frac_vs_pt_cent_overlay->SetTopMargin(0.06);
    c_sub_jet_timing_frac_vs_pt_cent_overlay->SetBottomMargin(0.11);

    TH1D* hframe_timing_frac = new TH1D("hframe_timing_frac","",100,19,70);
    hframe_timing_frac->SetDirectory(nullptr);
    hframe_timing_frac->GetXaxis()->SetTitle("Calib. Jet p_{T} (GeV)");
    hframe_timing_frac->GetYaxis()->SetTitle("Fraction outside timing cut");
    hframe_timing_frac->GetXaxis()->CenterTitle();
    hframe_timing_frac->GetYaxis()->CenterTitle();
    const double timing_frac_ymax = applyDijetCut
      ? std::max(0.03, timing_frac_max * 1.18)
      : std::max(0.08, timing_frac_max * 1.35);
    hframe_timing_frac->GetYaxis()->SetRangeUser(0.0, timing_frac_ymax);
    hframe_timing_frac->Draw();

    TLegend *leg_timing_frac = new TLegend(0.18, 0.58, 0.49, 0.88);
    SetLegendStyle(leg_timing_frac);
    leg_timing_frac->SetTextSize(0.028);

    if(g_sub_jet_timing_frac_pt_all){
      g_sub_jet_timing_frac_pt_all->SetMarkerColor(kBlack);
      g_sub_jet_timing_frac_pt_all->SetLineColor(kBlack);
      g_sub_jet_timing_frac_pt_all->SetMarkerStyle(kOpenCircle);
      g_sub_jet_timing_frac_pt_all->SetMarkerSize(1.2);
      g_sub_jet_timing_frac_pt_all->SetLineWidth(3);
      g_sub_jet_timing_frac_pt_all->Draw("PE same");
      leg_timing_frac->AddEntry(g_sub_jet_timing_frac_pt_all, "0-100%", "pe");
    }

    const int marker_styles[nCentBins] = {kFullCircle, kFullSquare, kFullDiamond, kFullStar};
    const double marker_sizes[nCentBins] = {1.2, 1.2, 1.45, 1.35};
    for(int ic = 0; ic < nCentBins; ++ic){
      if(!g_sub_jet_timing_frac_pt_cent[ic]) continue;
      g_sub_jet_timing_frac_pt_cent[ic]->SetMarkerColor(color[ic]);
      g_sub_jet_timing_frac_pt_cent[ic]->SetLineColor(color[ic]);
      g_sub_jet_timing_frac_pt_cent[ic]->SetMarkerStyle(marker_styles[ic]);
      g_sub_jet_timing_frac_pt_cent[ic]->SetMarkerSize(marker_sizes[ic]);
      g_sub_jet_timing_frac_pt_cent[ic]->SetLineWidth(2);
      g_sub_jet_timing_frac_pt_cent[ic]->Draw("PE same");
      leg_timing_frac->AddEntry(g_sub_jet_timing_frac_pt_cent[ic], cent_str[ic].c_str(), "pe");
    }
    leg_timing_frac->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal",0.61, 0.89,1,21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.61, 0.83,1,21);
    drawText(Form("%s", trigger_str.c_str()), 0.61,0.75,1,14);
    drawText(Form("|v_{z}| < %.f cm", vzcut), 0.61,0.69,1,14);
    drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.61,0.63,1,14);
    drawText(CorrTimingOutsideCutLabel().c_str(), 0.61,0.57,1,14);
    drawText(dijet_label.c_str(), 0.61,0.51,1,14);
    c_sub_jet_timing_frac_vs_pt_cent_overlay->SaveAs(
      Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_timing_frac_vs_pt_cent_overlay->GetName(), isMB));
  }

  if(h_sub_jet_timing_frac_pt_denom_emcalfracgt015 && h_sub_jet_timing_frac_pt_num_emcalfracgt015 && !applyEmcalFracCut){
    TGraphErrors* g_all = makeFractionGraph(
      h_sub_jet_timing_frac_pt_num_emcalfracgt015,
      h_sub_jet_timing_frac_pt_denom_emcalfracgt015,
      "g_sub_jet_timing_frac_pt_emcalfracgt015_all");
    TGraphErrors* g_cent[nCentBins];
    double timing_frac_max = 0.0;
    if(g_all){
      for(int ip = 0; ip < g_all->GetN(); ++ip){
        double x = 0.0, y = 0.0;
        g_all->GetPoint(ip, x, y);
        timing_frac_max = std::max(timing_frac_max, y + g_all->GetErrorY(ip));
      }
    }
    for(int ic = 0; ic < nCentBins; ++ic){
      g_cent[ic] = makeFractionGraph(
        h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[ic],
        h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[ic],
        Form("g_sub_jet_timing_frac_pt_emcalfracgt015_cent_%d", ic));
      if(!g_cent[ic]) continue;
      for(int ip = 0; ip < g_cent[ic]->GetN(); ++ip){
        double x = 0.0, y = 0.0;
        g_cent[ic]->GetPoint(ip, x, y);
        timing_frac_max = std::max(timing_frac_max, y + g_cent[ic]->GetErrorY(ip));
      }
    }

    TCanvas *c_sub_jet_timing_frac_vs_pt_cent_overlay_emcalfracgt015 =
      new TCanvas("c_sub_jet_timing_frac_vs_pt_cent_overlay_emcalfracgt015", "", 760, 620);
    c_sub_jet_timing_frac_vs_pt_cent_overlay_emcalfracgt015->cd();
    gStyle->SetEndErrorSize(0);
    c_sub_jet_timing_frac_vs_pt_cent_overlay_emcalfracgt015->SetTicks(1,1);
    c_sub_jet_timing_frac_vs_pt_cent_overlay_emcalfracgt015->SetLeftMargin(0.14);
    c_sub_jet_timing_frac_vs_pt_cent_overlay_emcalfracgt015->SetRightMargin(0.05);
    c_sub_jet_timing_frac_vs_pt_cent_overlay_emcalfracgt015->SetTopMargin(0.06);
    c_sub_jet_timing_frac_vs_pt_cent_overlay_emcalfracgt015->SetBottomMargin(0.11);

    TH1D* hframe = new TH1D("hframe_timing_frac_emcalfracgt015","",100,19,70);
    hframe->SetDirectory(nullptr);
    hframe->GetXaxis()->SetTitle("Calib. Jet p_{T} (GeV)");
    hframe->GetYaxis()->SetTitle("Fraction outside timing cut");
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    const double timing_frac_ymax = applyDijetCut
      ? std::max(0.03, timing_frac_max * 1.18)
      : std::max(0.08, timing_frac_max * 1.35);
    hframe->GetYaxis()->SetRangeUser(0.0, timing_frac_ymax);
    hframe->Draw();

    TLegend *leg = new TLegend(0.18, 0.58, 0.49, 0.88);
    SetLegendStyle(leg);
    leg->SetTextSize(0.028);

    if(g_all){
      g_all->SetMarkerColor(kBlack);
      g_all->SetLineColor(kBlack);
      g_all->SetMarkerStyle(kOpenCircle);
      g_all->SetMarkerSize(1.2);
      g_all->SetLineWidth(3);
      g_all->Draw("PE same");
      leg->AddEntry(g_all, "0-100%", "pe");
    }

    const int marker_styles[nCentBins] = {kFullCircle, kFullSquare, kFullDiamond, kFullStar};
    const double marker_sizes[nCentBins] = {1.2, 1.2, 1.45, 1.35};
    for(int ic = 0; ic < nCentBins; ++ic){
      if(!g_cent[ic]) continue;
      g_cent[ic]->SetMarkerColor(color[ic]);
      g_cent[ic]->SetLineColor(color[ic]);
      g_cent[ic]->SetMarkerStyle(marker_styles[ic]);
      g_cent[ic]->SetMarkerSize(marker_sizes[ic]);
      g_cent[ic]->SetLineWidth(2);
      g_cent[ic]->Draw("PE same");
      leg->AddEntry(g_cent[ic], cent_str[ic].c_str(), "pe");
    }
    leg->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal",0.61, 0.89,1,21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.61, 0.83,1,21);
    drawText(Form("%s", trigger_str.c_str()), 0.61,0.75,1,14);
    drawText(Form("|v_{z}| < %.f cm", vzcut), 0.61,0.69,1,14);
    drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.61,0.63,1,14);
    drawText(CorrTimingOutsideCutLabel().c_str(), 0.61,0.57,1,14);
    drawText(emcal_frac_label.c_str(), 0.61,0.51,1,14);
    drawText(dijet_label.c_str(), 0.61,0.45,1,14);
    c_sub_jet_timing_frac_vs_pt_cent_overlay_emcalfracgt015->SaveAs(
      Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_timing_frac_vs_pt_cent_overlay_emcalfracgt015->GetName(), isMB));
  }

  TCanvas *c_sub_jet_mbd_time_bkgrm_mbdtimecut = make1Dcanvasbkgrm(h_sub_jet_mbd_time_bkgrm_mbdtimecut, "Jet time - MBD mean time (ns)",true);
  c_sub_jet_mbd_time_bkgrm_mbdtimecut->cd();
  drawText("|t^{MBD}_{mean}| < 3 ns",xposbkgrm,ypos-ydiff*6,1,14);
  c_sub_jet_mbd_time_bkgrm_mbdtimecut->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_mbd_time_bkgrm_mbdtimecut->GetName(), isMB));
  TCanvas *c_sub_jet_mbd_time_bkgrm_mbdtimeout = make1Dcanvasbkgrm(h_sub_jet_mbd_time_bkgrm_mbdtimeout, "Jet time - MBD mean time (ns)",true);
  c_sub_jet_mbd_time_bkgrm_mbdtimeout->cd();
  drawText("|t^{MBD}_{mean}| > 5 ns",xposbkgrm,ypos-ydiff*6,1,14);
  c_sub_jet_mbd_time_bkgrm_mbdtimeout->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_mbd_time_bkgrm_mbdtimeout->GetName(), isMB));
  TCanvas* c_sub_jet_pt_bkgrm_timecut = make1Dcanvasbkgrm(h_sub_jet_pt_bkgrm_timecut, "Jet p_{T} (GeV)",true);
  c_sub_jet_pt_bkgrm_timecut->cd();
  drawText(CorrTimingCutLabel().c_str(),xposbkgrm,ypos-ydiff*5,1,14);
  c_sub_jet_pt_bkgrm_timecut->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_pt_bkgrm_timecut->GetName(), isMB));

  TCanvas* c_sub_jet_pt_calib_bkgrm_timecut = make1Dcanvasbkgrm(h_sub_jet_pt_calib_bkgrm_timecut, "Calib. Jet p_{T} (GeV)",true);
  c_sub_jet_pt_calib_bkgrm_timecut->cd();
  drawText(CorrTimingCutLabel().c_str(),xposbkgrm,ypos-ydiff*5,1,14);
  c_sub_jet_pt_calib_bkgrm_timecut->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_pt_calib_bkgrm_timecut->GetName(), isMB));

  TCanvas* c_sub_jet_pt_cent_overlay = new TCanvas("c_sub_jet_pt_cent_overlay", "", 760, 620);
  c_sub_jet_pt_cent_overlay->cd();
  c_sub_jet_pt_cent_overlay->SetTicks(1,1);
  c_sub_jet_pt_cent_overlay->SetLeftMargin(0.14);
  c_sub_jet_pt_cent_overlay->SetRightMargin(0.05);
  c_sub_jet_pt_cent_overlay->SetTopMargin(0.06);
  c_sub_jet_pt_cent_overlay->SetBottomMargin(0.11);
  c_sub_jet_pt_cent_overlay->SetLogy();

  TH1D* h_sub_jet_pt_all_overlay =
      (TH1D*)h_sub_jet_pt_calib_cent_all->Clone("h_sub_jet_pt_all_overlay");
  h_sub_jet_pt_all_overlay->SetDirectory(nullptr);
  h_sub_jet_pt_all_overlay->SetLineColor(kBlack);
  h_sub_jet_pt_all_overlay->SetMarkerColor(kBlack);
  h_sub_jet_pt_all_overlay->SetLineWidth(3);
  h_sub_jet_pt_all_overlay->SetMarkerStyle(kOpenCircle);
  h_sub_jet_pt_all_overlay->SetMarkerSize(1.1);
  h_sub_jet_pt_all_overlay->GetXaxis()->SetTitle("Calib. subtracted jet p_{T} (GeV)");
  h_sub_jet_pt_all_overlay->GetYaxis()->SetTitle("Counts");
  h_sub_jet_pt_all_overlay->GetXaxis()->CenterTitle();
  h_sub_jet_pt_all_overlay->GetYaxis()->CenterTitle();
  h_sub_jet_pt_all_overlay->GetXaxis()->SetRangeUser(19., 60.);

  double overlay_max = h_sub_jet_pt_all_overlay->GetMaximum();
  double overlay_min_positive = 1e9;
  for(int ic = 0; ic < nCentBins; ++ic){
    for(int ib = 1; ib <= h_sub_jet_pt_calib_cent[ic]->GetNbinsX(); ++ib){
      const double val = h_sub_jet_pt_calib_cent[ic]->GetBinContent(ib);
      if(val > 0.0) overlay_min_positive = std::min(overlay_min_positive, val);
      overlay_max = std::max(overlay_max, val);
    }
  }
  for(int ib = 1; ib <= h_sub_jet_pt_all_overlay->GetNbinsX(); ++ib){
    const double val = h_sub_jet_pt_all_overlay->GetBinContent(ib);
    if(val > 0.0) overlay_min_positive = std::min(overlay_min_positive, val);
  }
  if(overlay_min_positive == 1e9) overlay_min_positive = 0.5;
  h_sub_jet_pt_all_overlay->GetYaxis()->SetRangeUser(std::max(0.5, overlay_min_positive * 0.8),
                                                     std::max(80.0, overlay_max * 40.0));
  h_sub_jet_pt_all_overlay->Draw("hist");
  h_sub_jet_pt_all_overlay->Draw("PE same");

  TLegend *leg_sub_jet_pt_cent = new TLegend(0.48, 0.60, 0.69, 0.90);
  SetLegendStyle(leg_sub_jet_pt_cent);
  leg_sub_jet_pt_cent->SetTextSize(0.028);
  leg_sub_jet_pt_cent->AddEntry(h_sub_jet_pt_all_overlay, "0-100%", "pe");

  for(int ic = 0; ic < nCentBins; ++ic){
    h_sub_jet_pt_calib_cent[ic]->SetMarkerColor(color[ic]);
    h_sub_jet_pt_calib_cent[ic]->SetLineColor(color[ic]);
    h_sub_jet_pt_calib_cent[ic]->SetLineWidth(2);
    h_sub_jet_pt_calib_cent[ic]->SetMarkerStyle(kFullCircle);
    h_sub_jet_pt_calib_cent[ic]->SetMarkerSize(1.0);
    h_sub_jet_pt_calib_cent[ic]->Draw("hist same");
    h_sub_jet_pt_calib_cent[ic]->Draw("PE same");
    leg_sub_jet_pt_cent->AddEntry(h_sub_jet_pt_calib_cent[ic], cent_str[ic].c_str(), "pe");
  }
  leg_sub_jet_pt_cent->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal",0.71, 0.89,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.71, 0.83,1,21);
  drawText(Form("%s", trigger_str.c_str()), 0.71,0.75,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), 0.71,0.69,1,14);
  drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.71,0.63,1,14);
  drawText(CorrTimingCutLabel().c_str(), 0.71,0.57,1,14);
  drawText(dijet_label.c_str(), 0.71,0.51,1,14);
  c_sub_jet_pt_cent_overlay->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_pt_cent_overlay->GetName(), isMB));

  // Raw (unnormalized) jet pT overlay — 1 GeV bins
  TCanvas* c_sub_jet_pt_fine_cent_overlay = new TCanvas("c_sub_jet_pt_fine_cent_overlay", "", 760, 620);
  c_sub_jet_pt_fine_cent_overlay->cd();
  c_sub_jet_pt_fine_cent_overlay->SetTicks(1,1);
  c_sub_jet_pt_fine_cent_overlay->SetLeftMargin(0.14);
  c_sub_jet_pt_fine_cent_overlay->SetRightMargin(0.05);
  c_sub_jet_pt_fine_cent_overlay->SetTopMargin(0.06);
  c_sub_jet_pt_fine_cent_overlay->SetBottomMargin(0.11);
  c_sub_jet_pt_fine_cent_overlay->SetLogy();
  {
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
    drawText("#bf{#it{sPHENIX}} Internal",0.71, 0.89,1,21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.71, 0.83,1,21);
    drawText(Form("%s", trigger_str.c_str()), 0.71,0.75,1,14);
    drawText(Form("|v_{z}| < %.f cm", vzcut), 0.71,0.69,1,14);
    drawText(Form("|#eta^{jet}| < %.1f", etacutbkgrm), 0.71,0.63,1,14);
    drawText(CorrTimingCutLabel().c_str(), 0.71,0.57,1,14);
    drawText(dijet_label.c_str(), 0.71,0.51,1,14);
  }
  c_sub_jet_pt_fine_cent_overlay->SaveAs(Form("%s/%s_isMB%d.pdf", plotdir.c_str(), c_sub_jet_pt_fine_cent_overlay->GetName(), isMB));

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
  drawText("anti-k_{t} R=0.4",xpos2d,ypos2d-ydiff2d*2,1,14);
  c_mbd_chargesum_vs_centbin->SaveAs(Form("%s/c_mbd_chargesum_vs_centbin_isMB%d.pdf", plotdir.c_str(), isMB));

  TCanvas* c_jet_eta_phi = new TCanvas("c_jet_eta_phi", "", 600, 500);
  c_jet_eta_phi->cd();
  c_jet_eta_phi->SetLogz();
  c_jet_eta_phi->SetTicks(1,1);
  c_jet_eta_phi->SetLeftMargin(0.10);
  c_jet_eta_phi->SetRightMargin(0.15);
  c_jet_eta_phi->SetTopMargin(0.12);
  c_jet_eta_phi->SetBottomMargin(0.10);
  h_jet_eta_phi->Draw("colz");
  h_jet_eta_phi->GetXaxis()->SetTitle("Jet #eta");
  h_jet_eta_phi->GetYaxis()->SetTitle("Jet #phi");
  h_jet_eta_phi->GetXaxis()->CenterTitle();
  h_jet_eta_phi->GetYaxis()->CenterTitle();
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText("anti-k_{t} R=0.4",xpos2d,ypos2d-ydiff2d*2,1,14);
  c_jet_eta_phi->SaveAs(Form("%s/c_jet_eta_phi_isMB%d.pdf", plotdir.c_str(), isMB));

  TCanvas* c_jet_pt_e = new TCanvas("c_jet_pt_e", "", 600, 500);
  c_jet_pt_e->cd();
  c_jet_pt_e->SetLogz();
  c_jet_pt_e->SetTicks(1,1);
  c_jet_pt_e->SetLeftMargin(0.10);
  c_jet_pt_e->SetRightMargin(0.15);
  c_jet_pt_e->SetTopMargin(0.12);
  c_jet_pt_e->SetBottomMargin(0.10);
  h_jet_pt_vs_e->Draw("colz");
  h_jet_pt_vs_e->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  h_jet_pt_vs_e->GetYaxis()->SetTitle("E^{jet} [GeV]");
  h_jet_pt_vs_e->GetXaxis()->CenterTitle();
  h_jet_pt_vs_e->GetYaxis()->CenterTitle();
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText(Form("p_{T}^{jet} > %g GeV",plot_jet_pt_cut),xpos2d,ypos2d-ydiff2d*2,1,14);
  drawText("anti-k_{t} R=0.4",xpos2d,ypos2d-ydiff2d*3,1,14);
  c_jet_pt_e->SaveAs(Form("%s/c_jet_pt_e_isMB%d.pdf", plotdir.c_str(), isMB));

  TCanvas* c_jet_time_vs_mbd_time = new TCanvas("c_jet_time_vs_mbd_time", "", 600, 500);
  c_jet_time_vs_mbd_time->cd();
  c_jet_time_vs_mbd_time->SetLogz();
  c_jet_time_vs_mbd_time->SetTicks(1,1);
  c_jet_time_vs_mbd_time->SetLeftMargin(0.10);
  c_jet_time_vs_mbd_time->SetRightMargin(0.15);
  c_jet_time_vs_mbd_time->SetTopMargin(0.12);
  c_jet_time_vs_mbd_time->SetBottomMargin(0.10);
  h_jet_time_vs_mbd_time->Draw("colz");
  h_jet_time_vs_mbd_time->GetXaxis()->SetTitle("Mean MBD time (ns)");
  h_jet_time_vs_mbd_time->GetYaxis()->SetTitle("Jet time (ns)");
  h_jet_time_vs_mbd_time->GetXaxis()->CenterTitle();
  h_jet_time_vs_mbd_time->GetYaxis()->CenterTitle();
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText("anti-k_{t} R=0.4",xpos2d,ypos2d-ydiff2d*2,1,14);
  c_jet_time_vs_mbd_time->SaveAs(Form("%s/c_jet_time_vs_mbd_time_isMB%d.pdf", plotdir.c_str(), isMB));

  TCanvas* c_jet_time_vs_mbd_time_bkgrm = new TCanvas("c_jet_time_vs_mbd_time_bkgrm", "", 600, 500);
  c_jet_time_vs_mbd_time_bkgrm->cd();
  c_jet_time_vs_mbd_time_bkgrm->SetLogz();
  c_jet_time_vs_mbd_time_bkgrm->SetTicks(1,1);
  c_jet_time_vs_mbd_time_bkgrm->SetLeftMargin(0.10);
  c_jet_time_vs_mbd_time_bkgrm->SetRightMargin(0.15);
  c_jet_time_vs_mbd_time_bkgrm->SetTopMargin(0.12);
  c_jet_time_vs_mbd_time_bkgrm->SetBottomMargin(0.10);
  h_jet_time_vs_mbd_time_bkgrm->Draw("colz");
  h_jet_time_vs_mbd_time_bkgrm->GetXaxis()->SetTitle("Mean MBD time (ns)");
  h_jet_time_vs_mbd_time_bkgrm->GetYaxis()->SetTitle("Jet time (ns)");
  h_jet_time_vs_mbd_time_bkgrm->GetXaxis()->CenterTitle();
  h_jet_time_vs_mbd_time_bkgrm->GetYaxis()->CenterTitle();
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText("anti-k_{t} R=0.4",xpos2d,ypos2d-ydiff2d*2,1,14);
  c_jet_time_vs_mbd_time_bkgrm->SaveAs(Form("%s/c_jet_time_vs_mbd_time_bkgrm_isMB%d.pdf", plotdir.c_str(), isMB));
  
  TCanvas *c_jet_eta_phi_bkgrm = new TCanvas("c_jet_eta_phi_bkgrm", "", 600, 500);
  c_jet_eta_phi_bkgrm->cd();
  c_jet_eta_phi_bkgrm->SetTicks(1,1);
  c_jet_eta_phi_bkgrm->SetLeftMargin(0.10);
  c_jet_eta_phi_bkgrm->SetRightMargin(0.15);
  c_jet_eta_phi_bkgrm->SetTopMargin(0.12);
  c_jet_eta_phi_bkgrm->SetBottomMargin(0.10);
  c_jet_eta_phi_bkgrm->SetLogz();

  h_jet_eta_phi_bkgrm->Draw("colz");
  h_jet_eta_phi_bkgrm->GetXaxis()->SetTitle("Jet #eta");
  h_jet_eta_phi_bkgrm->GetYaxis()->SetTitle("Jet #phi");
  h_jet_eta_phi_bkgrm->GetXaxis()->CenterTitle();
  h_jet_eta_phi_bkgrm->GetYaxis()->CenterTitle();
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText("anti-k_{t} R=0.4",xpos2d,ypos2d-ydiff2d*2,1,14);
  c_jet_eta_phi_bkgrm->SaveAs(Form("%s/c_jet_eta_phi_bkgrm_isMB%d.pdf", plotdir.c_str(), isMB));

  xpos2d = 0.55;
  TCanvas* c_jet_time_bkgrm_vs_run = new TCanvas("c_jet_time_bkgrm_vs_run", "", 600, 500);
  c_jet_time_bkgrm_vs_run->cd();
  c_jet_time_bkgrm_vs_run->SetLogz();
  c_jet_time_bkgrm_vs_run->SetTicks(1,1);
  c_jet_time_bkgrm_vs_run->SetLeftMargin(0.10);
  c_jet_time_bkgrm_vs_run->SetRightMargin(0.15);
  c_jet_time_bkgrm_vs_run->SetTopMargin(0.12);
  c_jet_time_bkgrm_vs_run->SetBottomMargin(0.10);
  h_jet_time_bkgrm_vs_run->Draw("colz");
  h_jet_time_bkgrm_vs_run->GetXaxis()->SetTitle("Run Number");
  h_jet_time_bkgrm_vs_run->GetYaxis()->SetTitle("Jet time (ns)");
  h_jet_time_bkgrm_vs_run->GetXaxis()->CenterTitle();
  h_jet_time_bkgrm_vs_run->GetYaxis()->CenterTitle();
  TProfile* prof_jet_time_bkgrm_vs_run = h_jet_time_bkgrm_vs_run->ProfileX("pfx",1,-1,"s");
  prof_jet_time_bkgrm_vs_run->SetLineColor(kRed);
  prof_jet_time_bkgrm_vs_run->SetMarkerColor(kRed);
  prof_jet_time_bkgrm_vs_run->SetMarkerStyle(kFullCircle);
  prof_jet_time_bkgrm_vs_run->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  xpos2d -= 0.22;
  drawText("anti-k_{t} R=0.4",xpos2d,ypos2d,1,14);
  c_jet_time_bkgrm_vs_run->SaveAs(Form("%s/c_jet_time_bkgrm_vs_run_isMB%d.pdf", plotdir.c_str(), isMB));

  xpos2d += 0.22;
  TCanvas* c_mbd_mean_time_vs_run = new TCanvas("c_mbd_mean_time_vs_run", "", 600, 500);
  c_mbd_mean_time_vs_run->cd();
  c_mbd_mean_time_vs_run->SetLogz();
  c_mbd_mean_time_vs_run->SetTicks(1,1);
  c_mbd_mean_time_vs_run->SetLeftMargin(0.10);
  c_mbd_mean_time_vs_run->SetRightMargin(0.15);
  c_mbd_mean_time_vs_run->SetTopMargin(0.12);
  c_mbd_mean_time_vs_run->SetBottomMargin(0.10);
  h_mbd_mean_time_vs_run->Draw("colz");
  h_mbd_mean_time_vs_run->GetXaxis()->SetTitle("Run Number");
  h_mbd_mean_time_vs_run->GetYaxis()->SetTitle("MBD Mean Time (ns)");
  h_mbd_mean_time_vs_run->GetXaxis()->CenterTitle();
  h_mbd_mean_time_vs_run->GetYaxis()->CenterTitle();
  TProfile* prof_mbd_mean_time_vs_run = h_mbd_mean_time_vs_run->ProfileX("pfx",1,-1,"s");
  prof_mbd_mean_time_vs_run->SetLineColor(kRed);
  prof_mbd_mean_time_vs_run->SetMarkerColor(kRed);
  prof_mbd_mean_time_vs_run->SetMarkerStyle(kFullCircle);
  prof_mbd_mean_time_vs_run->Draw("same");
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  xpos2d -= 0.22;
  drawText("anti-k_{t} R=0.4",xpos2d,ypos2d-ydiff2d,1,14);
  c_mbd_mean_time_vs_run->SaveAs(Form("%s/c_mbd_mean_time_vs_run_isMB%d.pdf", plotdir.c_str(), isMB));

  xpos2d += 0.22;
  TCanvas* c_mbd_charge_sum_bkgrm_fraction_central_vs_run = new TCanvas("c_mbd_charge_sum_bkgrm_fraction_central_vs_run", "", 600, 500);
  c_mbd_charge_sum_bkgrm_fraction_central_vs_run->cd();
  c_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetLogz();
  c_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetTicks(1,1);
  c_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetLeftMargin(0.10);
  c_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetRightMargin(0.15);
  c_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetTopMargin(0.12);
  c_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetBottomMargin(0.10);
  g_mbd_charge_sum_bkgrm_fraction_central_vs_run->GetXaxis()->SetTitle("Run Number");
  g_mbd_charge_sum_bkgrm_fraction_central_vs_run->GetYaxis()->SetTitle("Event Fraction (0-20%)");
  g_mbd_charge_sum_bkgrm_fraction_central_vs_run->GetXaxis()->CenterTitle();
  g_mbd_charge_sum_bkgrm_fraction_central_vs_run->GetYaxis()->CenterTitle();
  g_mbd_charge_sum_bkgrm_fraction_central_vs_run->GetYaxis()->SetLimits(0,2);
  g_mbd_charge_sum_bkgrm_fraction_central_vs_run->GetYaxis()->SetRangeUser(0,1.2);
  g_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetMarkerColor(kRed);
  g_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetLineColor(kRed);
  g_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetMarkerStyle(kFullCircle);
  g_mbd_charge_sum_bkgrm_fraction_central_vs_run->Draw("APE");
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx2d, sphenixposy2d,1,22);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d+sphenix_xdiff, sphenixposy2d,1,22);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  c_mbd_charge_sum_bkgrm_fraction_central_vs_run->SaveAs(Form("%s/c_mbd_charge_sum_bkgrm_fraction_central_vs_run_isMB%d.pdf", plotdir.c_str(), isMB));

  xpos2d = 0.55;
  ypos2d = 0.83;
  TCanvas* c_sub_jet_time_mean_vs_run = makeRunProfileCanvas(
      h_sub_jet_time_vs_run,
      "c_sub_jet_time_mean_vs_run",
      "Mean subtracted jet time (ns)");
  TCanvas* c_sub_jet_time_mean_dijet_vs_run = makeRunProfileCanvas(
      h_sub_jet_time_dijet_vs_run,
      "c_sub_jet_time_mean_dijet_vs_run",
      "Mean subtracted jet time (ns)",
      "Dijet events only");
  TCanvas* c_sub_jet_time_mean_sideband_vs_run = makeRunSidebandMeanCanvas(
      h_sub_jet_time_sideband_vs_run,
      h_sub_jet_time_sideband_low_vs_run,
      h_sub_jet_time_sideband_high_vs_run,
      "c_sub_jet_time_mean_sideband_vs_run",
      "Mean subtracted jet time (ns)",
      "t > 20 ns or t < -30 ns");
  TCanvas* c_sub_jet_time_fraction_sideband_vs_run = makeRunFractionCanvas(
      g_sub_jet_time_fraction_sideband_vs_run,
      "c_sub_jet_time_fraction_sideband_vs_run",
      "Fraction of jets in timing sideband",
      "t > 20 ns or t < -30 ns");

  //---------------------------------------------------------------------
  /*TCanvas* c_dphi = make1Dcanvas(h_dphi, "#Delta#phi(jet,cluster)",false);
  
  TCanvas* c_xjg = make1Dcanvas(h_xjg, "p_{T}^{cluster}/p_{T}^{jet}",false);
  c_xjg->cd();
  drawText("#Delta#phi(jet,cluster) > 7/8#pi",xpos,ypos-ydiff*4,1,14);
  c_xjg->SaveAs("plots/c_xjg.pdf");

  TCanvas* c_xjg_sub = make1Dcanvas(h_xjg_sub, "p_{T}^{cluster}/p_{T}^{jet}",false);
  c_xjg_sub->cd();
  drawText("#Delta#phi(jet,cluster) > 7/8#pi",xpos,ypos-ydiff*4,1,14);
  c_xjg_sub->SaveAs("plots/c_xjg_sub.pdf");
  */

/*  double ncent = 166666.;
  double nperi = 186193.;
  double ncent_cut = 20220.;
  double nperi_cut = 108025.;
  */
  double ncollcent = 22.713861;
  double ncollperi = 2.7801237;

  xpos2d = 0.21;
  ypos2d = 0.87;
  TH1D* h_rcp[nCentBins-1];
  TH1D* h_rcp_sub[nCentBins-1];
  TH1D* h_rcp_calib[nCentBins-1];
  TH1D* h_rcp_sub_calib[nCentBins-1];
  double maxy = 1.6;
  double leg_rcp_x1 = 0.64;
  double leg_rcp_y1 = 0.55;
  double leg_rcp_x2 = 0.88;
  double leg_rcp_y2 = 0.78;

  for(int ic=0; ic<nCentBins-1; ic++){
    h_rcp[ic]= (TH1D*) h_jet_pt_cent[ic]->Clone(Form("h_rcp_centbin%d", ic));
    h_rcp[ic]->Sumw2();
    h_rcp[ic]->Divide(h_jet_pt_cent[nCentBins-1]);
    h_rcp[ic]->Scale(Ncoll[nCentBins-1]/Ncoll[ic]);
    h_rcp[ic]->SetMarkerColor(color[ic]);
    h_rcp[ic]->SetLineColor(color[ic]);
    h_rcp[ic]->SetMarkerStyle(kFullCircle);
    h_rcp[ic]->GetXaxis()->SetTitle("Uncalib. p_{T}^{jet} [GeV]");
    h_rcp[ic]->GetYaxis()->SetTitle("R_{CP}");
    h_rcp[ic]->GetXaxis()->CenterTitle();
    h_rcp[ic]->GetYaxis()->CenterTitle();
    h_rcp[ic]->SetMarkerStyle(kFullCircle);
    h_rcp[ic]->GetYaxis()->SetRangeUser(0,maxy);

    h_rcp_sub[ic]= (TH1D*) h_sub_jet_pt_cent[ic]->Clone(Form("h_rcp_sub_centbin%d", ic));
    h_rcp_sub[ic]->Sumw2();
    h_rcp_sub[ic]->Divide(h_sub_jet_pt_cent[nCentBins-1]);
    h_rcp_sub[ic]->Scale(Ncoll[nCentBins-1]/Ncoll[ic]);
    h_rcp_sub[ic]->SetMarkerColor(color[ic]);
    h_rcp_sub[ic]->SetLineColor(color[ic]);
    h_rcp_sub[ic]->SetMarkerStyle(kFullCircle);
    h_rcp_sub[ic]->GetXaxis()->SetTitle("Uncalib. UE sub. p_{T}^{jet} [GeV]");
    h_rcp_sub[ic]->GetYaxis()->SetTitle("R_{CP}");
    h_rcp_sub[ic]->GetXaxis()->CenterTitle();
    h_rcp_sub[ic]->GetYaxis()->CenterTitle();
    h_rcp_sub[ic]->SetMarkerStyle(kFullCircle);
    h_rcp_sub[ic]->GetYaxis()->SetRangeUser(0,maxy);

    h_rcp_calib[ic]= (TH1D*) h_jet_pt_calib_cent[ic]->Clone(Form("h_rcp_calib_centbin%d", ic));
    h_rcp_calib[ic]->Sumw2();
    h_rcp_calib[ic]->Divide(h_jet_pt_calib_cent[nCentBins-1]);
    h_rcp_calib[ic]->Scale(Ncoll[nCentBins-1]/Ncoll[ic]);
    h_rcp_calib[ic]->SetMarkerColor(color[ic]);
    h_rcp_calib[ic]->SetLineColor(color[ic]);
    h_rcp_calib[ic]->SetMarkerStyle(kFullCircle);
    h_rcp_calib[ic]->GetXaxis()->SetTitle("Calib. p_{T}^{jet} [GeV]");
    h_rcp_calib[ic]->GetYaxis()->SetTitle("R_{CP}");
    h_rcp_calib[ic]->GetXaxis()->CenterTitle();
    h_rcp_calib[ic]->GetYaxis()->CenterTitle();
    h_rcp_calib[ic]->SetMarkerStyle(kFullCircle);
    h_rcp_calib[ic]->GetYaxis()->SetRangeUser(0,maxy);

    h_rcp_sub_calib[ic]= (TH1D*) h_sub_jet_pt_calib_cent[ic]->Clone(Form("h_rcp_sub_calib_centbin%d", ic));
    h_rcp_sub_calib[ic]->Sumw2();
    h_rcp_sub_calib[ic]->Divide(h_sub_jet_pt_calib_cent[nCentBins-1]);
    h_rcp_sub_calib[ic]->Scale(Ncoll[nCentBins-1]/Ncoll[ic]);
    h_rcp_sub_calib[ic]->SetMarkerColor(color[ic]);
    h_rcp_sub_calib[ic]->SetLineColor(color[ic]);
    h_rcp_sub_calib[ic]->SetMarkerStyle(kFullCircle);
    h_rcp_sub_calib[ic]->GetXaxis()->SetTitle("Calib. UE sub. p_{T}^{jet} [GeV]");
    h_rcp_sub_calib[ic]->GetYaxis()->SetTitle("R_{CP}");
    h_rcp_sub_calib[ic]->GetXaxis()->CenterTitle();
    h_rcp_sub_calib[ic]->GetYaxis()->CenterTitle();
    h_rcp_sub_calib[ic]->SetMarkerStyle(kFullCircle);
    h_rcp_sub_calib[ic]->GetYaxis()->SetRangeUser(0,maxy);
  } 
  
  TCanvas *c_rcp = new TCanvas("c_rcp", "", 700, 600);
  c_rcp->cd();
  c_rcp->SetTicks(1,1);
  c_rcp->SetLeftMargin(0.13);
  c_rcp->SetRightMargin(0.05);
  c_rcp->SetTopMargin(0.05);
  c_rcp->SetBottomMargin(0.10);
  c_rcp->cd();

  TLegend *leg_rcp = new TLegend(leg_rcp_x1, leg_rcp_y1, leg_rcp_x2, leg_rcp_y2);
  SetLegendStyle(leg_rcp);
  leg_rcp->SetTextSize(0.028);
  for(int ic=0; ic<nCentBins-1; ic++){
    if(ic==0){
      h_rcp[ic]->Draw("hist");
    }
    else{
      h_rcp[ic]->Draw("hist same");
    }
    h_rcp[ic]->Draw("PE same");
    leg_rcp->AddEntry(h_rcp[ic], Form("%s / %s", cent_str[ic].c_str(), cent_str[nCentBins-1].c_str()), "PE");
  }
  leg_rcp->Draw("same");
  
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText(Form("|#eta^{lead jet}| < %.1f",etacutbkgrm),xpos2d,ypos2d-ydiff2d*2,1,14);
  c_rcp->SaveAs(Form("%s/c_rcp_isMB%d.pdf", plotdir.c_str(), isMB));

  TCanvas *c_rcp_calib = new TCanvas("c_rcp_calib", "", 700, 600);
  c_rcp_calib->cd();
  c_rcp_calib->SetTicks(1,1);
  c_rcp_calib->SetLeftMargin(0.13);
  c_rcp_calib->SetRightMargin(0.05);
  c_rcp_calib->SetTopMargin(0.05);
  c_rcp_calib->SetBottomMargin(0.10);
  c_rcp_calib->cd();

  for(int ic=0; ic<nCentBins-1; ic++){
    if(ic==0){
      h_rcp_calib[ic]->Draw("hist");
    }
    else{
      h_rcp_calib[ic]->Draw("hist same");
    }
    h_rcp_calib[ic]->Draw("PE same");
  }
  leg_rcp->Draw("same");
  
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText(Form("|#eta^{lead jet}| < %.1f",etacutbkgrm),xpos2d,ypos2d-ydiff2d*2,1,14);
  c_rcp_calib->SaveAs(Form("%s/c_rcp_calib_isMB%d.pdf", plotdir.c_str(), isMB));

  TCanvas *c_rcp_sub = new TCanvas("c_rcp_sub", "", 700, 600);
  c_rcp_sub->cd();
  c_rcp_sub->SetTicks(1,1);
  c_rcp_sub->SetLeftMargin(0.13);
  c_rcp_sub->SetRightMargin(0.05);
  c_rcp_sub->SetTopMargin(0.05);
  c_rcp_sub->SetBottomMargin(0.10);
  
  for(int ic=0; ic<nCentBins-1; ic++){
    if(ic==0){
      h_rcp_sub[ic]->Draw("hist");
    }
    else{
      h_rcp_sub[ic]->Draw("hist same");
    }
    h_rcp_sub[ic]->Draw("PE same");
  }
  leg_rcp->Draw("same");
  
  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText(Form("|#eta^{lead jet}| < %.1f",etacutbkgrm),xpos2d,ypos2d-ydiff2d*2,1,14);
  c_rcp_sub->SaveAs(Form("%s/c_rcp_sub_isMB%d.pdf", plotdir.c_str(), isMB));

  TCanvas *c_rcp_sub_calib = new TCanvas("c_rcp_sub_calib", "", 700, 600);
  c_rcp_sub_calib->cd();
  c_rcp_sub_calib->SetTicks(1,1);
  c_rcp_sub_calib->SetLeftMargin(0.13);
  c_rcp_sub_calib->SetRightMargin(0.05);
  c_rcp_sub_calib->SetTopMargin(0.05);
  c_rcp_sub_calib->SetBottomMargin(0.10);

  for(int ic=0; ic<nCentBins-1; ic++){
    if(ic==0){
      h_rcp_sub_calib[ic]->Draw("hist");
    }
    else{
      h_rcp_sub_calib[ic]->Draw("hist same");
    }
    h_rcp_sub_calib[ic]->Draw("PE same");
  }
  leg_rcp->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
  drawText(Form("%s", trigger_str.c_str()), xpos2d,ypos2d,1,14);
  drawText(Form("|v_{z}| < %.f cm", vzcut), xpos2d,ypos2d-ydiff2d,1,14);
  drawText(Form("|#eta^{lead jet}| < %.1f",etacutbkgrm),xpos2d,ypos2d-ydiff2d*2,1,14);
  c_rcp_sub_calib->SaveAs(Form("%s/c_rcp_sub_calib_isMB%d.pdf", plotdir.c_str(), isMB));

}
