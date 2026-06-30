#include <algorithm>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

#include "unfolding_workflow_pp.h"

void compare_final_spectra_pp_recoemfrac(const int iter = 3)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string nominal_name = UnfoldingWorkflowPP::option_root("final_spectra_pp", false, false);
  const std::string emfrac_name = UnfoldingWorkflowPP::option_root("final_spectra_pp", false, true);
  const std::string out_root = Form("compare_final_spectra_pp_iter%d_recoemfrac09.root", iter);
  const std::string out_pdf = Form("c_compare_final_spectra_pp_iter%d_recoemfrac09.pdf", iter);

  TFile* fnom = TFile::Open(nominal_name.c_str(), "READ");
  TFile* fem = TFile::Open(emfrac_name.c_str(), "READ");
  if (!fnom || fnom->IsZombie() || !fem || fem->IsZombie()) {
    std::cerr << "Failed to open nominal or reco-emfrac final spectra inputs" << std::endl;
    return;
  }

  TH1D* hnom_in = static_cast<TH1D*>(fnom->Get("h_cross_section_pp_all"));
  TH1D* hem_in = static_cast<TH1D*>(fem->Get("h_cross_section_pp_all"));
  if (!hnom_in || !hem_in) {
    std::cerr << "Missing h_cross_section_pp_all in one comparison input" << std::endl;
    fnom->Close();
    fem->Close();
    return;
  }

  TH1D* hnom = static_cast<TH1D*>(hnom_in->Clone("h_cross_section_nominal"));
  TH1D* hem = static_cast<TH1D*>(hem_in->Clone("h_cross_section_recoemfrac09"));
  hnom->SetDirectory(nullptr);
  hem->SetDirectory(nullptr);

  TH1D* hratio = static_cast<TH1D*>(hem->Clone("h_ratio_recoemfrac09_over_nominal"));
  hratio->SetDirectory(nullptr);
  hratio->Divide(hnom);

  hnom->SetLineColor(kBlack);
  hnom->SetMarkerColor(kBlack);
  hnom->SetMarkerStyle(kOpenCircle);
  hnom->SetMarkerSize(1.2);
  hnom->SetLineWidth(2);

  hem->SetLineColor(kRed + 1);
  hem->SetMarkerColor(kRed + 1);
  hem->SetMarkerStyle(kFullCircle);
  hem->SetMarkerSize(1.2);
  hem->SetLineWidth(2);

  hratio->SetLineColor(kBlue + 1);
  hratio->SetMarkerColor(kBlue + 1);
  hratio->SetMarkerStyle(kFullCircle);
  hratio->SetMarkerSize(1.1);
  hratio->SetLineWidth(2);

  TFile* fout = TFile::Open(out_root.c_str(), "RECREATE");
  if (fout && !fout->IsZombie()) {
    hnom->Write();
    hem->Write();
    hratio->Write();
  }

  TCanvas* c = new TCanvas(Form("c_compare_pp_iter%d_recoemfrac09", iter), "", 800, 820);
  TPad* pad1 = new TPad("pad1_recoemfrac09", "", 0.0, 0.33, 1.0, 1.0);
  TPad* pad2 = new TPad("pad2_recoemfrac09", "", 0.0, 0.0, 1.0, 0.33);
  pad1->SetTopMargin(0.08);
  pad1->SetBottomMargin(0.0);
  pad1->SetLeftMargin(0.14);
  pad1->SetRightMargin(0.04);
  pad1->SetTicks(1, 1);
  pad1->SetLogy();
  pad2->SetTopMargin(0.0);
  pad2->SetBottomMargin(0.30);
  pad2->SetLeftMargin(0.14);
  pad2->SetRightMargin(0.04);
  pad2->SetTicks(1, 1);
  pad2->SetGridy();
  c->cd();
  pad1->Draw();
  pad2->Draw();

  pad1->cd();
  hnom->GetXaxis()->SetLabelSize(0.0);
  hnom->GetXaxis()->SetTitleSize(0.0);
  hnom->GetYaxis()->SetTitle("d^{2}#sigma/dp_{T}d#eta [pb/GeV]");
  hnom->GetYaxis()->CenterTitle();
  hnom->GetYaxis()->SetTitleSize(0.05);
  hnom->GetYaxis()->SetLabelSize(0.045);
  hnom->GetYaxis()->SetTitleOffset(1.3);
  hnom->SetMinimum(1e-9);
  hnom->SetMaximum(std::max(hnom->GetMaximum(), hem->GetMaximum()) * 5.0);
  hnom->Draw("EP");
  hem->Draw("EP SAME");

  TLegend* leg = new TLegend(0.52, 0.68, 0.95, 0.84);
  SetLegendStyle(leg);
  leg->SetTextSize(0.031);
  leg->AddEntry(hnom, "Nominal iter 2", "lep");
  leg->AddEntry(hem, "Reco EMFrac < 0.9 iter 2", "lep");
  leg->Draw();

  drawText("#bf{#it{sPHENIX}} Internal",  0.60, 0.86, 1, 22);
  drawText("p+p #sqrt{#it{s}} = 200 GeV", 0.60, 0.80, 1, 20);
  drawText("|#eta^{jet}| < 0.7",          0.60, 0.74, 1, 18);
  drawText("anti-k_{t} R=0.4",            0.60, 0.68, 1, 18);

  pad2->cd();
  TH1D* hframe = static_cast<TH1D*>(hratio->Clone("hframe_ratio_recoemfrac09"));
  hframe->Reset();
  hframe->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  hframe->GetYaxis()->SetTitle("EMFrac/Nominal");
  hframe->GetXaxis()->CenterTitle();
  hframe->GetYaxis()->CenterTitle();
  hframe->GetYaxis()->SetRangeUser(0.61, 1.39);
  hframe->GetYaxis()->SetNdivisions(505);
  hframe->GetXaxis()->SetTitleSize(0.10);
  hframe->GetYaxis()->SetTitleSize(0.10);
  hframe->GetXaxis()->SetLabelSize(0.09);
  hframe->GetYaxis()->SetLabelSize(0.08);
  hframe->GetXaxis()->SetTitleOffset(1.15);
  hframe->GetYaxis()->SetTitleOffset(0.60);
  hframe->Draw();

  TLine* line = new TLine(hframe->GetXaxis()->GetXmin(), 1.0,
                          hframe->GetXaxis()->GetXmax(), 1.0);
  line->SetLineStyle(2);
  line->Draw();
  hratio->Draw("EP SAME");

  c->SaveAs(out_pdf.c_str());
  if (fout && !fout->IsZombie()) {
    c->Write();
    fout->Close();
  }

  delete c;
  delete hnom;
  delete hem;
  delete hratio;
  fnom->Close();
  fem->Close();

  std::cout << "compare_final_spectra_pp_recoemfrac: done -> " << out_pdf << std::endl;
}
