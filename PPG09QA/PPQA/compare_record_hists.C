// Compare h_calibjet_pt_record_all (data) and h_reco_pt_record_all (MC)
// between the current analysis and backup_59.

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TPad.h"
#include "TStyle.h"
#include "TLine.h"
#include "TLatex.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

static const double kXlo = 19.0;
static const double kXhi = 81.0;

void draw_comparison(
  const char* outname,
  TH1D* h_mine,   const char* label_mine,
  TH1D* h_ref,    const char* label_ref,
  const char* title)
{
  TH1D* hm = (TH1D*)h_mine->Clone("hm");
  TH1D* hr = (TH1D*)h_ref->Clone("hr");
  hm->SetDirectory(nullptr);
  hr->SetDirectory(nullptr);

  // Restrict to the same x range before computing max/min
  hm->GetXaxis()->SetRangeUser(kXlo, kXhi);
  hr->GetXaxis()->SetRangeUser(kXlo, kXhi);

  // Style
  hm->SetLineColor(kBlack);
  hm->SetLineWidth(2);
  hr->SetLineColor(kRed+1);
  hr->SetLineWidth(2);

  hr->SetMarkerColor(kRed+1);
  hr->SetMarkerStyle(kFullCircle);
  hr->SetMarkerSize(1.2);
  hm->SetMarkerColor(kBlack);
  hm->SetMarkerStyle(kFullSquare);
  hm->SetMarkerSize(1.2);
  // Ratio: mine / ref
  TH1D* hratio = (TH1D*)hm->Clone("hratio");
  hratio->SetDirectory(nullptr);
  hratio->Divide(hr);
  hratio->SetLineColor(kBlack);
  hratio->SetLineWidth(2);
  hratio->GetXaxis()->SetRangeUser(kXlo, kXhi);
  for (int b = 1; b <= hratio->GetNbinsX(); b++) hratio->SetBinError(b, 0); 
  hratio->SetMarkerColor(kBlack);
  hratio->SetMarkerStyle(kFullSquare);
  hratio->SetMarkerSize(1.2);

  // y range for main panel (computed within restricted x range)
  double ymax = std::max(hm->GetMaximum(), hr->GetMaximum()) * 3.0;
  double ymin_m = hm->GetMinimum(0)*1e-02;
  double ymin_r = hr->GetMinimum(0);
  double ymin = std::min(ymin_m > 0 ? ymin_m : 1e99,
                         ymin_r > 0 ? ymin_r : 1e99) * 0.3;
  if (ymin <= 0 || ymin > 1e98) ymin = 1e-3;

  TCanvas* c = new TCanvas("c", outname, 800, 700);
  c->SetFillColor(0);

  // Upper pad
  TPad* p1 = new TPad("p1", "p1", 0.0, 0.3, 1.0, 1.0);
  p1->SetBottomMargin(0.03);
  p1->SetLeftMargin(0.13);
  p1->SetRightMargin(0.04);
  p1->Draw(); p1->cd();
  p1->SetTicks(1,1);
  p1->SetLogy();

  hr->GetYaxis()->SetTitle("Counts");
  hr->GetYaxis()->CenterTitle();
  hr->GetYaxis()->SetTitleSize(0.06);
  hr->GetYaxis()->SetTitleOffset(1.0);
  hr->GetYaxis()->SetLabelSize(0.055);
  hr->GetXaxis()->SetLabelSize(0);
  hr->SetMaximum(ymax);
  hr->SetMinimum(ymin);


  hm->GetYaxis()->SetTitle("Counts");
  hm->GetYaxis()->CenterTitle();
  hm->GetYaxis()->SetTitleSize(0.06);
  hm->GetYaxis()->SetTitleOffset(1.0);
  hm->GetYaxis()->SetLabelSize(0.055);
  hm->GetXaxis()->SetLabelSize(0);
  hm->SetMaximum(ymax);
  hm->SetMinimum(ymin);

  hm->Draw("HIST ");
  hr->Draw("HIST same");

  TLegend* leg = new TLegend(0.5, 0.58, 0.67, 0.75);
  SetLegendStyle(leg);
  leg->SetTextSize(0.028);
  leg->AddEntry(hm, "JB", "pel");
  leg->AddEntry(hr, "HP",  "pel");
  leg->Draw("same");


  double posx = 0.70;
  double posy = 0.82;
  double ydiff = 0.07;
  drawText("#it{#bf{sPHENIX}} Internal",posx,posy,1,20);
  drawText("p+p #sqrt{s} = 200 GeV",posx,posy-ydiff,1,20);
  drawText("|#eta| < 0.7",posx,posy-2*ydiff,1,18);
  drawText("No vtx cut",posx,posy-3*ydiff,1,18);


  // Lower pad (ratio)
  c->cd();
  TPad* p2 = new TPad("p2", "p2", 0.0, 0.0, 1.0, 0.3);
  p2->SetTopMargin(0.03);
  p2->SetBottomMargin(0.32);
  p2->SetLeftMargin(0.13);
  p2->SetRightMargin(0.04);
  p2->SetTicks(1,1);
  p2->Draw(); p2->cd();

  hratio->GetXaxis()->SetTitle("p_{T}^{reco, calib} [GeV]");
  hratio->GetXaxis()->SetTitleSize(0.12);
  hratio->GetXaxis()->SetTitleOffset(1.0);
  hratio->GetXaxis()->SetLabelSize(0.11);
  hratio->GetYaxis()->SetTitle("JB / HP");
  hratio->GetYaxis()->CenterTitle();
  hratio->GetXaxis()->CenterTitle();
  hratio->GetYaxis()->SetTitleSize(0.11);
  hratio->GetYaxis()->SetTitleOffset(0.5);
  hratio->GetYaxis()->SetLabelSize(0.10);
  hratio->GetYaxis()->SetNdivisions(504);
  hratio->SetMaximum(1.05);
  hratio->SetMinimum(0.95);
  hratio->Draw("P");

  TLine* line = new TLine(kXlo, 1.0, kXhi, 1.0);
  line->SetLineColor(kRed+1);
  line->SetLineStyle(2);
  line->SetLineWidth(2);
  line->Draw();

  c->SaveAs(outname);
  delete c;
  delete hm; delete hr; delete hratio;
}

void compare_record_hists()
{
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);

  // ---- DATA ----
  TFile* fdata_mine = TFile::Open("../inputdatarecohist_jet_pp.root", "READ");
  TFile* fdata_ref  = TFile::Open("../backup_59/output_data_r04.root", "READ");
  if (!fdata_mine || !fdata_ref) { std::cerr << "Cannot open data files" << std::endl; return; }

  TH1D* hdata_mine = (TH1D*)fdata_mine->Get("h_calibjet_pt_record_all");
  TH1D* hdata_ref  = (TH1D*)fdata_ref->Get("h_calibjet_pt_record_all");
  if (!hdata_mine || !hdata_ref) { std::cerr << "Cannot find data histograms" << std::endl; return; }
  hdata_mine->SetDirectory(nullptr);
  hdata_ref->SetDirectory(nullptr);
  fdata_mine->Close();
  fdata_ref->Close();

  draw_comparison("compare_data_record.pdf",
    hdata_mine, "Mine (merged tree)",
    hdata_ref,  "backup_59 (output_data_r04)",
    "Data: h_calibjet_pt_record_all");

  // ---- MC ----
  TFile* fmc_mine = TFile::Open("mc_record_hist_qa.root", "READ");
  TFile* fmc_ref  = TFile::Open("../backup_59/output_sim_r04.root", "READ");
  if (!fmc_mine || !fmc_ref) { std::cerr << "Cannot open MC files" << std::endl; return; }

  TH1D* hmc_mine = (TH1D*)fmc_mine->Get("h_reco_pt_record_all");
  TH1D* hmc_ref  = (TH1D*)fmc_ref->Get("h_recojet_pt_record_all");
  if (!hmc_mine || !hmc_ref) { std::cerr << "Cannot find MC histograms" << std::endl; return; }
  hmc_mine->SetDirectory(nullptr);
  hmc_ref->SetDirectory(nullptr);
  fmc_mine->Close();
  fmc_ref->Close();

  draw_comparison("compare_mc_record.pdf",
    hmc_mine, "Mine (ptrecoweight0)",
    hmc_ref,  "backup_59 (output_sim_r04)",
    "MC: h_reco_pt_record_all");

  std::cout << "Done: compare_data_record.pdf, compare_mc_record.pdf" << std::endl;
}
