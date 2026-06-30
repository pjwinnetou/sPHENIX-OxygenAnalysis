// Draw MC jet histograms from MakeBasicHistsJetsMC (histjet_MC_inclusive.root).
// Mirrors drawBasicHistsJet.C (helpers, R_CP block). From HistMaker/Drawing:
//   root -l drawBasicHistsJetMC.C+  then drawBasicHistsJetMC();

#include "TROOT.h"
#include "TFile.h"
#include "TStyle.h"
#include "TMath.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TSystem.h"
#include <iostream>
#include <string>
#include <algorithm>
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"

void drawBasicHistsJetMC(bool isMB = false)
{
   gStyle->SetOptStat(0);
   gSystem->mkdir("plots_jets_MC", true);

   std::string trigger_str =
       isMB ? "Pythia+Hijing embed (MB p_{T} bins)" : "Pythia+Hijing embed";

   TFile *f = TFile::Open("../histjet_MC_inclusive.root");
   if (!f || f->IsZombie()) {
      std::cerr << "Error: cannot open ../histjet_MC_inclusive.root (run from HistMaker/ or fix path)" << std::endl;
      return;
   }

   TH1D *h_vz = (TH1D *)f->Get("h_vz");
   TH1D *h_mbd_chargesum = (TH1D *)f->Get("h_mbd_charge_sum");
   TH1D *h_mbd_meantime = (TH1D *)f->Get("h_mbd_mean_time");
   TH2D *h_mbd_chargesum_vs_centbin = (TH2D *)f->Get("h_mbd_charge_sum_vs_centbin");
   TH1D *h_totalemcal_et = (TH1D *)f->Get("h_totalemcal_et");
   TH1D *h_totalcalo_et = (TH1D *)f->Get("h_totalcalo_et");
   TH1D *h_njets_reco = (TH1D *)f->Get("h_njets_reco");
   TH1D *h_njets_truth = (TH1D *)f->Get("h_njets_truth");

   TH1D *h_reco_jet_pt = (TH1D *)f->Get("h_reco_jet_pt");
   TH1D *h_reco_jet_pt_calib = (TH1D *)f->Get("h_reco_jet_pt_calib");
   TH1D *h_reco_jet_pt_calib_binned = (TH1D *)f->Get("h_reco_jet_pt_calib_binned");
   TH1D *h_reco_jet_eta = (TH1D *)f->Get("h_reco_jet_eta");
   TH1D *h_reco_jet_phi = (TH1D *)f->Get("h_reco_jet_phi");
   TH2D *h_reco_jet_eta_phi = (TH2D *)f->Get("h_reco_jet_eta_phi");

   TH1D *h_truth_jet_pt = (TH1D *)f->Get("h_truth_jet_pt");
   TH1D *h_truth_jet_pt_binned = (TH1D *)f->Get("h_truth_jet_pt_binned");
   TH1D *h_truth_jet_eta = (TH1D *)f->Get("h_truth_jet_eta");
   TH1D *h_truth_jet_phi = (TH1D *)f->Get("h_truth_jet_phi");
   TH2D *h_truth_jet_eta_phi = (TH2D *)f->Get("h_truth_jet_eta_phi");

   TH1D *h_leading_reco_pt_calib = (TH1D *)f->Get("h_leading_reco_pt_calib");
   TH1D *h_leading_truth_pt = (TH1D *)f->Get("h_leading_truth_pt");
   TH2D *h_leading_reco_vs_truth_pt = (TH2D *)f->Get("h_leading_reco_vs_truth_pt");

   if (!h_vz || !h_reco_jet_pt_calib) {
      std::cerr << "Error: missing core histograms in histjet_MC_inclusive.root" << std::endl;
      f->Close();
      return;
   }

   TH1D *h_reco_jet_pt_cent[nCentBins];
   TH1D *h_reco_jet_pt_calib_cent[nCentBins];
   TH1D *h_truth_jet_pt_cent[nCentBins];
   for (int i = 0; i < nCentBins; i++) {
      h_reco_jet_pt_cent[i] = (TH1D *)f->Get(Form("h_reco_jet_pt_cent_%d", i));
      h_reco_jet_pt_calib_cent[i] =
          (TH1D *)f->Get(Form("h_reco_jet_pt_calib_cent_%d", i));
      h_truth_jet_pt_cent[i] = (TH1D *)f->Get(Form("h_truth_jet_pt_cent_%d", i));
      if (h_reco_jet_pt_cent[i]) h_reco_jet_pt_cent[i]->Sumw2();
      if (h_reco_jet_pt_calib_cent[i]) h_reco_jet_pt_calib_cent[i]->Sumw2();
      if (h_truth_jet_pt_cent[i]) h_truth_jet_pt_cent[i]->Sumw2();
   }

   double sphenixposx = 0.63;
   double sphenixposy = 0.87;
   double sphenixposx2d = 0.14;
   double sphenixposy2d = 0.93;
   double sphenix_xdiff = 0.3;
   double sphenix_ydiff = 0.07;
   double xpos = 0.66;
   double ypos = 0.71;
   double ydiff = 0.06;
   double xpos2d = 0.63;
   double ypos2d = 0.83;
   double ydiff2d = 0.06;

   double vzcut = 60;
   double etacut = 0.7;

   auto save_name = [&](const char *cname) {
      return Form("plots_jets_MC/%s_isMB%d.pdf", cname, isMB ? 1 : 0);
   };

   // Same pattern as drawBasicHistsJet.C make1Dcanvas
   // truthVtxStamp: hist used |truthvz| cut (MC); else reco |v_z|
   auto make1Dcanvas = [&](TH1D *h, const char *xname, bool isLogy = false,
                             bool truthVtxStamp = false) -> TCanvas * {
      TCanvas *c = new TCanvas(Form("c_%s", h->GetName()), "", 600, 500);
      c->cd();
      c->SetTicks(1, 1);
      c->SetLeftMargin(0.13);
      c->SetRightMargin(0.05);
      c->SetTopMargin(0.05);
      c->SetBottomMargin(0.10);
      if (isLogy) c->SetLogy();
      h->Draw("Hist");
      h->GetXaxis()->SetTitle(Form("%s", xname));
      h->GetYaxis()->SetTitle("Counts");
      h->GetXaxis()->CenterTitle();
      h->GetYaxis()->CenterTitle();
      h->SetMarkerStyle(kFullCircle);
      h->SetMarkerColor(kBlack);
      h->SetLineColor(kBlack);
      h->SetMarkerSize(1.2);
      h->SetLineWidth(2);
      drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx,
               sphenixposy - sphenix_ydiff, 1, 21);
      drawText(Form("%s", trigger_str.c_str()), xpos, ypos, 1, 14);
      if (truthVtxStamp)
         drawText(Form("|v_{z}^{truth}| < %.f cm", vzcut), xpos, ypos - ydiff,
                  1, 14);
      else
         drawText(Form("|v_{z}^{reco}| < %.f cm", vzcut), xpos, ypos - ydiff, 1, 14);
      drawText(Form("|#eta^{jet}| < %.1f", etacut), xpos, ypos - ydiff * 2, 1, 14);
      drawText("anti-k_{t} R=0.4", xpos, ypos - ydiff * 3, 1, 14);
      c->SaveAs(Form("plots_jets_MC/%s_isMB%d.pdf", c->GetName(), isMB ? 1 : 0));
      return c;
   };

   auto make1Dcanvasnocut = [&](TH1D *h, const char *xname,
                                bool isLogy = false) -> TCanvas * {
      TCanvas *c = new TCanvas(Form("c_%s", h->GetName()), "", 600, 500);
      c->cd();
      c->SetTicks(1, 1);
      c->SetLeftMargin(0.13);
      c->SetRightMargin(0.05);
      c->SetTopMargin(0.05);
      c->SetBottomMargin(0.10);
      if (isLogy) c->SetLogy();
      h->Draw("Hist");
      h->GetXaxis()->SetTitle(Form("%s", xname));
      h->GetYaxis()->SetTitle("Counts");
      h->GetXaxis()->CenterTitle();
      h->GetYaxis()->CenterTitle();
      h->SetMarkerStyle(kFullCircle);
      h->SetMarkerColor(kBlack);
      h->SetLineColor(kBlack);
      h->SetMarkerSize(1.2);
      h->SetLineWidth(2);
      drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx,
               sphenixposy - sphenix_ydiff, 1, 21);
      drawText(Form("%s", trigger_str.c_str()), xpos, ypos, 1, 14);
      drawText(Form("|#eta^{jet}| < %.1f", etacut), xpos, ypos - ydiff, 1, 14);
      c->SaveAs(Form("plots_jets_MC/%s_isMB%d.pdf", c->GetName(), isMB ? 1 : 0));
      return c;
   };

   // 2D canvas pattern from drawBasicHistsJet.C c_jet_eta_phi
   auto make2Dcanvas = [&](TH2D *h2, const char *cname, const char *xtitle,
                           const char *ytitle, bool truthVtxStamp = false) -> TCanvas * {
      if (!h2) return nullptr;
      TCanvas *c = new TCanvas(cname, "", 600, 500);
      c->cd();
      c->SetLogz();
      c->SetTicks(1, 1);
      c->SetLeftMargin(0.10);
      c->SetRightMargin(0.15);
      c->SetTopMargin(0.12);
      c->SetBottomMargin(0.10);
      h2->Draw("colz");
      h2->GetXaxis()->SetTitle(xtitle);
      h2->GetYaxis()->SetTitle(ytitle);
      h2->GetXaxis()->CenterTitle();
      h2->GetYaxis()->CenterTitle();
      drawText("#bf{#it{sPHENIX}} Internal", sphenixposx2d, sphenixposy2d, 1, 22);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",
               sphenixposx2d + sphenix_xdiff, sphenixposy2d, 1, 22);
      drawText(Form("%s", trigger_str.c_str()), xpos2d, ypos2d, 1, 14);
      if (truthVtxStamp)
         drawText(Form("|v_{z}^{truth}| < %.f cm", vzcut), xpos2d,
                  ypos2d - ydiff2d, 1, 14);
      else
         drawText(Form("|v_{z}^{reco}| < %.f cm", vzcut), xpos2d, ypos2d - ydiff2d,
                  1, 14);
      drawText(Form("|#eta^{jet}| < %.1f", etacut), xpos2d, ypos2d - ydiff2d * 2,
               1, 14);
      drawText("anti-k_{t} R=0.4", xpos2d, ypos2d - ydiff2d * 3, 1, 14);
      c->SaveAs(save_name(cname));
      return c;
   };

   auto make2DcanvasLeadCorr = [&](TH2D *h2, const char *cname, const char *xtitle,
                                  const char *ytitle) -> TCanvas * {
      if (!h2) return nullptr;
      TCanvas *c = new TCanvas(cname, "", 600, 500);
      c->cd();
      c->SetLogz();
      c->SetTicks(1, 1);
      c->SetLeftMargin(0.10);
      c->SetRightMargin(0.15);
      c->SetTopMargin(0.12);
      c->SetBottomMargin(0.10);
      h2->Draw("colz");
      h2->GetXaxis()->SetTitle(xtitle);
      h2->GetYaxis()->SetTitle(ytitle);
      h2->GetXaxis()->CenterTitle();
      h2->GetYaxis()->CenterTitle();
      drawText("#bf{#it{sPHENIX}} Internal", sphenixposx2d, sphenixposy2d, 1, 22);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",
               sphenixposx2d + sphenix_xdiff, sphenixposy2d, 1, 22);
      drawText(Form("%s", trigger_str.c_str()), xpos2d, ypos2d, 1, 14);
      drawText(Form("|v_{z}^{reco}| < %.f cm", vzcut), xpos2d, ypos2d - ydiff2d, 1,
               14);
      drawText(Form("|v_{z}^{truth}| < %.f cm", vzcut), xpos2d,
               ypos2d - ydiff2d * 2, 1, 14);
      drawText(Form("|#eta^{jet}| < %.1f", etacut), xpos2d, ypos2d - ydiff2d * 3,
               1, 14);
      drawText("anti-k_{t} R=0.4", xpos2d, ypos2d - ydiff2d * 4, 1, 14);
      c->SaveAs(save_name(cname));
      return c;
   };

   make1Dcanvasnocut(h_vz, "v_{z}^{reco} [cm]");
   if (h_mbd_chargesum) make1Dcanvas(h_mbd_chargesum, "MBD charge sum", true);
   if (h_mbd_meantime) make1Dcanvas(h_mbd_meantime, "MBD mean time (ns)", true);
   if (h_totalemcal_et) make1Dcanvas(h_totalemcal_et, "#Sigma E_{T}^{EMCal}", true);
   if (h_totalcalo_et) make1Dcanvas(h_totalcalo_et, "#Sigma E_{T}^{calo}", true);
   if (h_njets_reco) make1Dcanvas(h_njets_reco, "Reco N_{jets}", true);
   if (h_njets_truth) make1Dcanvas(h_njets_truth, "Truth N_{jets}", true, true);

   if (h_reco_jet_pt)
      make1Dcanvas(h_reco_jet_pt, "Uncalib. p_{T}^{jet} [GeV]", true);
   if (h_reco_jet_pt_calib)
      make1Dcanvas(h_reco_jet_pt_calib, "Calib. p_{T}^{jet} [GeV]", true);
   if (h_reco_jet_pt_calib_binned)
      make1Dcanvas(h_reco_jet_pt_calib_binned, "Calib. p_{T}^{jet} [GeV] (binned)",
                   true);
   if (h_reco_jet_eta) make1Dcanvas(h_reco_jet_eta, "Calib. #eta^{jet}");
   if (h_reco_jet_phi) make1Dcanvas(h_reco_jet_phi, "Calib. #varphi^{jet}");

   if (h_truth_jet_pt)
      make1Dcanvas(h_truth_jet_pt, "Truth p_{T}^{jet} [GeV]", true, true);
   if (h_truth_jet_pt_binned)
      make1Dcanvas(h_truth_jet_pt_binned, "Truth p_{T}^{jet} [GeV] (binned)", true,
                   true);
   if (h_truth_jet_eta) make1Dcanvas(h_truth_jet_eta, "Truth #eta^{jet}", false, true);
   if (h_truth_jet_phi)
      make1Dcanvas(h_truth_jet_phi, "Truth #varphi^{jet}", false, true);

   if (h_leading_reco_pt_calib)
      make1Dcanvas(h_leading_reco_pt_calib, "Leading Calib. p_{T}^{jet} [GeV]", true);
   if (h_leading_truth_pt)
      make1Dcanvas(h_leading_truth_pt, "Leading Truth p_{T}^{jet} [GeV]", true, true);

   if (h_mbd_chargesum_vs_centbin) {
      TCanvas *c_mbd = new TCanvas("c_mbd_chargesum_vs_centbin", "", 600, 500);
      c_mbd->cd();
      c_mbd->SetTicks(1, 1);
      c_mbd->SetLeftMargin(0.10);
      c_mbd->SetRightMargin(0.15);
      c_mbd->SetTopMargin(0.12);
      c_mbd->SetBottomMargin(0.10);
      c_mbd->SetLogz();
      h_mbd_chargesum_vs_centbin->Draw("colz");
      h_mbd_chargesum_vs_centbin->GetXaxis()->SetTitle("Centrality bin");
      h_mbd_chargesum_vs_centbin->GetYaxis()->SetTitle("MBD charge sum");
      h_mbd_chargesum_vs_centbin->GetXaxis()->CenterTitle();
      h_mbd_chargesum_vs_centbin->GetYaxis()->CenterTitle();
      drawText("#bf{#it{sPHENIX}} Internal", sphenixposx2d, sphenixposy2d, 1, 22);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",
               sphenixposx2d + sphenix_xdiff, sphenixposy2d, 1, 22);
      drawText(Form("%s", trigger_str.c_str()), xpos2d, ypos2d, 1, 14);
      drawText(Form("|v_{z}^{reco}| < %.f cm", vzcut), xpos2d, ypos2d - ydiff2d, 1,
               14);
      c_mbd->SaveAs(save_name("c_mbd_chargesum_vs_centbin"));
   }

   make2Dcanvas(h_reco_jet_eta_phi, "c_reco_jet_eta_phi", "Calib. #eta^{jet}",
                "Calib. #varphi^{jet}", false);
   make2Dcanvas(h_truth_jet_eta_phi, "c_truth_jet_eta_phi", "Truth #eta^{jet}",
                "Truth #varphi^{jet}", true);
   make2DcanvasLeadCorr(h_leading_reco_vs_truth_pt, "c_leading_reco_vs_truth_pt",
                        "Leading Truth p_{T}^{jet} [GeV]",
                        "Leading Calib. p_{T}^{jet} [GeV]");

   // --- R_CP style ratios (same skeleton as drawBasicHistsJet.C) -----------
   double maxy = 1.6;
   double leg_rcp_x1 = 0.64, leg_rcp_y1 = 0.55, leg_rcp_x2 = 0.88, leg_rcp_y2 = 0.78;
   xpos2d = 0.21;
   ypos2d = 0.87;

   // Same R_CP recipe as drawBasicHistsJet.C (divide by 60–80%, scale Ncoll)
   auto make_rcp_stack = [&](TH1D **cent_hists, const char *clone_prefix,
                             const char *xtitle, const char *out_canvas,
                             bool truthVtxStamp = false) {
      if (!cent_hists || !cent_hists[nCentBins - 1]) return;
      TCanvas *c_rcp = new TCanvas(out_canvas, "", 700, 600);
      c_rcp->cd();
      c_rcp->SetTicks(1, 1);
      c_rcp->SetLeftMargin(0.13);
      c_rcp->SetRightMargin(0.05);
      c_rcp->SetTopMargin(0.05);
      c_rcp->SetBottomMargin(0.10);
      TLegend *leg_rcp = new TLegend(leg_rcp_x1, leg_rcp_y1, leg_rcp_x2, leg_rcp_y2);
      SetLegendStyle(leg_rcp);
      leg_rcp->SetTextSize(0.028);
      bool first = true;
      for (int ic = 0; ic < nCentBins - 1; ic++) {
         if (!cent_hists[ic]) continue;
         TH1D *hr =
             (TH1D *)cent_hists[ic]->Clone(Form("tmp_rcp_%s_%d", clone_prefix, ic));
         hr->Sumw2();
         hr->Divide(cent_hists[nCentBins - 1]);
         hr->Scale(Ncoll[nCentBins - 1] / Ncoll[ic]);
         hr->SetMarkerColor(color[ic]);
         hr->SetLineColor(color[ic]);
         hr->SetMarkerStyle(kFullCircle);
         hr->GetXaxis()->SetTitle(xtitle);
         hr->GetYaxis()->SetTitle("R_{CP}");
         hr->GetXaxis()->CenterTitle();
         hr->GetYaxis()->CenterTitle();
         hr->GetYaxis()->SetRangeUser(0, maxy);
         if (first) {
            hr->Draw("hist");
            first = false;
         } else
            hr->Draw("hist same");
         hr->Draw("PE same");
         leg_rcp->AddEntry(hr, Form("%s / %s", cent_str[ic].c_str(),
                                    cent_str[nCentBins - 1].c_str()),
                           "PE");
      }
      leg_rcp->Draw("same");
      drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx,
               sphenixposy - sphenix_ydiff, 1, 21);
      drawText(Form("%s", trigger_str.c_str()), xpos2d, ypos2d, 1, 14);
      if (truthVtxStamp)
         drawText(Form("|v_{z}^{truth}| < %.f cm", vzcut), xpos2d,
                  ypos2d - ydiff2d, 1, 14);
      else
         drawText(Form("|v_{z}^{reco}| < %.f cm", vzcut), xpos2d, ypos2d - ydiff2d,
                  1, 14);
      drawText(Form("|#eta^{lead jet}| < %.1f", etacut), xpos2d, ypos2d - ydiff2d * 2,
               1, 14);
      c_rcp->SaveAs(save_name(out_canvas));
   };

   TH1D *ptr_reco_u[nCentBins];
   TH1D *ptr_reco_c[nCentBins];
   TH1D *ptr_truth[nCentBins];
   for (int i = 0; i < nCentBins; i++) {
      ptr_reco_u[i] = h_reco_jet_pt_cent[i];
      ptr_reco_c[i] = h_reco_jet_pt_calib_cent[i];
      ptr_truth[i] = h_truth_jet_pt_cent[i];
   }
   make_rcp_stack(ptr_reco_u, "h_rcp_reco_uncalib", "Uncalib. p_{T}^{jet} [GeV]",
                  "c_rcp_reco_uncalib", false);
   make_rcp_stack(ptr_reco_c, "h_rcp_reco_calib", "Calib. p_{T}^{jet} [GeV]",
                  "c_rcp_reco_calib", false);
   make_rcp_stack(ptr_truth, "h_rcp_truth", "Truth p_{T}^{jet} [GeV]", "c_rcp_truth",
                  true);

   f->Close();
   std::cout << "drawBasicHistsJetMC: wrote plots under plots_jets_MC/" << std::endl;
}
