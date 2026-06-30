#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "../Headers/basicplotutils.h"

namespace {
TH1D *clone_normalized(TH1D *h, const char *name)
{
  if (!h) return nullptr;
  TH1D *hout = static_cast<TH1D *>(h->Clone(name));
  hout->SetDirectory(nullptr);
  const double integral = hout->Integral();
  if (integral > 0.) hout->Scale(1. / integral);
  return hout;
}

void style_ratio(TH1D *h, const char *xtitle, double ymin, double ymax)
{
  h->SetLineColor(kBlack);
  h->SetMarkerColor(kBlack);
  h->SetMarkerStyle(kFullCircle);
  h->SetMarkerSize(1.0);
  h->SetLineWidth(2);
  h->GetXaxis()->SetTitle(xtitle);
  h->GetYaxis()->SetTitle("Data / MC");
  h->GetXaxis()->CenterTitle();
  h->GetYaxis()->CenterTitle();
  h->GetYaxis()->SetRangeUser(ymin, ymax);
  h->GetXaxis()->SetTitleSize(0.12);
  h->GetXaxis()->SetLabelSize(0.11);
  h->GetYaxis()->SetTitleSize(0.10);
  h->GetYaxis()->SetLabelSize(0.09);
  h->GetYaxis()->SetTitleOffset(0.55);
  h->GetYaxis()->SetNdivisions(505);
  h->GetXaxis()->SetTickLength(0.09);
}

void draw_ratio_plot(TH1D *hdata, TH1D *hmc, const char *cname, const char *outname,
                     const char *xtitle, const std::string &selection_text,
                     bool use_logy = false, double ratio_min = 0.4, double ratio_max = 1.6)
{
  if (!hdata || !hmc) return;

  TH1D *hdata_norm = clone_normalized(hdata, Form("%s_data_norm", cname));
  TH1D *hmc_norm = clone_normalized(hmc, Form("%s_mc_norm", cname));
  if (!hdata_norm || !hmc_norm) return;

  TH1D *hratio = static_cast<TH1D *>(hdata_norm->Clone(Form("%s_ratio", cname)));
  hratio->Divide(hmc_norm);

  TCanvas *c = new TCanvas(cname, "", 800, 800);
  TPad *pad1 = new TPad(Form("%s_pad1", cname), "", 0.0, 0.30, 1.0, 1.0);
  TPad *pad2 = new TPad(Form("%s_pad2", cname), "", 0.0, 0.0, 1.0, 0.30);

  pad1->SetLeftMargin(0.15);
  pad1->SetRightMargin(0.05);
  pad1->SetBottomMargin(0.0);
  pad1->SetTopMargin(0.10);
  pad1->SetTicks(1,1);
  pad1->SetLogy(use_logy);
  pad1->Draw();

  pad2->SetLeftMargin(0.15);
  pad2->SetRightMargin(0.05);
  pad2->SetBottomMargin(0.35);
  pad2->SetTopMargin(0.0);
  pad2->SetTicks(1,1);
  pad2->Draw();

  hdata_norm->SetLineColor(kBlack);
  hdata_norm->SetMarkerColor(kBlack);
  hdata_norm->SetMarkerStyle(kFullCircle);
  hdata_norm->SetMarkerSize(1.1);
  hdata_norm->SetLineWidth(2);

  hmc_norm->SetLineColor(kRed+1);
  hmc_norm->SetLineWidth(2);

  pad1->cd();
  hdata_norm->GetYaxis()->SetTitle("Normalized counts");
  hdata_norm->GetYaxis()->CenterTitle();
  hdata_norm->GetXaxis()->SetLabelSize(0.0);
  hdata_norm->GetXaxis()->SetTitleSize(0.0);
  hdata_norm->GetYaxis()->SetTitleSize(0.05);
  hdata_norm->GetYaxis()->SetLabelSize(0.045);
  hdata_norm->GetYaxis()->SetTitleOffset(1.35);
  const double max_y = std::max(hdata_norm->GetMaximum(), hmc_norm->GetMaximum());
  if (use_logy) hdata_norm->GetYaxis()->SetRangeUser(1e-6, max_y * 20.);
  else hdata_norm->GetYaxis()->SetRangeUser(0., max_y * 1.35);
  hdata_norm->Draw("EP");
  hmc_norm->Draw("HIST SAME");
  hdata_norm->Draw("EP SAME");

  TLegend *leg = new TLegend(0.50, 0.72, 0.74, 0.86);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.04);
  leg->AddEntry(hdata_norm, "Data", "lep");
  leg->AddEntry(hmc_norm, "MC", "l");
  leg->Draw();

  drawText("#bf{#it{sPHENIX}} Internal", 0.17, 0.91, 1, 21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.42, 0.91, 1, 21);
  if (!selection_text.empty()) {
    drawText(selection_text.c_str(), 0.60, 0.80, 1, 21);
  }

  pad2->cd();
  style_ratio(hratio, xtitle, ratio_min, ratio_max);
  hratio->Draw("EP");
  TLine *line = new TLine(hratio->GetXaxis()->GetXmin(), 1.0,
                          hratio->GetXaxis()->GetXmax(), 1.0);
  line->SetLineStyle(2);
  line->SetLineWidth(2);
  line->Draw("same");

  c->SaveAs(outname);
}
} // namespace

void drawjetshapecomparisons(bool isMB = false)
{
  const std::string compare_text = "all jets, p_{T}^{jet,calib} > 18 GeV";
  gStyle->SetOptStat(0);
  gSystem->mkdir("shapeplots", true);

  TFile *fdata = TFile::Open(Form("histjet_isMC0_isMB%d.root", isMB), "READ");
  TFile *fmc = TFile::Open("histjet_MC_inclusive.root", "READ");
  if (!fdata || !fmc || fdata->IsZombie() || fmc->IsZombie()) {
    std::cerr << "Failed to open input histogram files" << std::endl;
    return;
  }

  draw_ratio_plot((TH1D *)fdata->Get("h_compare_all_sub_jet_pt_calib"),
                  (TH1D *)fmc->Get("h_compare_all_reco_jet_pt_calib"),
                  "c_pt_all", "shapeplots/c_pt_all.pdf",
                  "jet p_{T}^{calib} [GeV]", compare_text, true, 0.0, 6.5);
  draw_ratio_plot((TH1D *)fdata->Get("h_compare_all_sub_jet_eta"),
                  (TH1D *)fmc->Get("h_compare_all_reco_jet_eta"),
                  "c_eta_all", "shapeplots/c_eta_all.pdf",
                  "jet #eta", compare_text, false, 0.4, 1.6);
  draw_ratio_plot((TH1D *)fdata->Get("h_totalcalo_et"),
                  (TH1D *)fmc->Get("h_totalcalo_et"),
                  "c_totalcalo_all", "shapeplots/c_totalcalo_all.pdf",
                  "#Sigma E_{T}^{calo}", "", true, 0.0, 6.5);
  draw_ratio_plot((TH1D *)fdata->Get("h_mbd_charge_sum"),
                  (TH1D *)fmc->Get("h_mbd_charge_sum"),
                  "c_mbdchargesum_all", "shapeplots/c_mbdchargesum_all.pdf",
                  "MBD charge sum", "", true, 0.0, 6.5);

  for (int ic = 0; ic < nCentBins; ++ic) {
    draw_ratio_plot((TH1D *)fdata->Get(Form("h_compare_all_sub_jet_pt_calib_cent_%d", ic)),
                    (TH1D *)fmc->Get(Form("h_compare_all_reco_jet_pt_calib_cent_%d", ic)),
                    Form("c_pt_cent%d", ic), Form("shapeplots/c_pt_cent%d.pdf", ic),
                    "jet p_{T}^{calib} [GeV]", Form("%s, p_{T}^{jet,calib} > 18 GeV", cent_str[ic].c_str()), true, 0.0, 6.5);
    draw_ratio_plot((TH1D *)fdata->Get(Form("h_compare_all_sub_jet_eta_cent_%d", ic)),
                    (TH1D *)fmc->Get(Form("h_compare_all_reco_jet_eta_cent_%d", ic)),
                    Form("c_eta_cent%d", ic), Form("shapeplots/c_eta_cent%d.pdf", ic),
                    "jet #eta", Form("%s, p_{T}^{jet,calib} > 18 GeV", cent_str[ic].c_str()), false, 0.4, 1.6);
    draw_ratio_plot((TH1D *)fdata->Get(Form("h_totalcalo_et_cent_%d", ic)),
                    (TH1D *)fmc->Get(Form("h_totalcalo_et_cent_%d", ic)),
                    Form("c_totalcalo_cent%d", ic), Form("shapeplots/c_totalcalo_cent%d.pdf", ic),
                    "#Sigma E_{T}^{calo}", cent_str[ic], true, 0.0, 6.5);
    draw_ratio_plot((TH1D *)fdata->Get(Form("h_mbd_charge_sum_cent_%d", ic)),
                    (TH1D *)fmc->Get(Form("h_mbd_charge_sum_cent_%d", ic)),
                    Form("c_mbdchargesum_cent%d", ic), Form("shapeplots/c_mbdchargesum_cent%d.pdf", ic),
                    "MBD charge sum", cent_str[ic], true, 0.0, 6.5);
  }

  fmc->Close();
  fdata->Close();
}
