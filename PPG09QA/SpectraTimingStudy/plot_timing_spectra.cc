#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TPad.h>
#include <TStyle.h>

#include <iostream>
#include "/sphenix/user/jpark4/Utility/commonUtility.h" 
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h" 

using namespace std;

void plot_timing_spectra(const char* input_name = "timing_spectra.root",
                         const char* output_pdf = "timing_spectra.pdf")
{
  gStyle->SetEndErrorSize(0);
  TFile* fin = TFile::Open(input_name, "READ");
  if (!fin || fin->IsZombie()) {
    cerr << "ERROR: cannot open input file " << input_name << endl;
    return;
  }

  TH1D* h_cut1_in = static_cast<TH1D*>(fin->Get("h_jet_pt_cut1"));
  TH1D* h_cut2_in = static_cast<TH1D*>(fin->Get("h_jet_pt_cut2"));
  if (!h_cut1_in || !h_cut2_in) {
    cerr << "ERROR: missing h_jet_pt_cut1 or h_jet_pt_cut2 in " << input_name << endl;
    fin->Close();
    return;
  }

  TH1D* h_cut1 = static_cast<TH1D*>(h_cut1_in->Clone("h_jet_pt_cut1_binwidth"));
  TH1D* h_cut2 = static_cast<TH1D*>(h_cut2_in->Clone("h_jet_pt_cut2_binwidth"));

  h_cut1->SetDirectory(nullptr);
  h_cut2->SetDirectory(nullptr);
  fin->Close();

  h_cut1->Scale(1.0, "width");
  h_cut2->Scale(1.0, "width");
  TH1D* h_ratio = static_cast<TH1D*>(h_cut2->Clone("h_ratio_cut2_over_cut1"));
  h_ratio->SetDirectory(nullptr);
  h_ratio->Divide(h_cut1);

  gStyle->SetOptStat(0);

  h_cut1->SetLineColor(kBlack);
  h_cut1->SetMarkerColor(kBlack);
  h_cut1->SetMarkerStyle(20);
  h_cut1->SetLineWidth(2);

  h_cut2->SetLineColor(kRed + 1);
  h_cut2->SetMarkerColor(kRed + 1);
  h_cut2->SetMarkerStyle(21);
  h_cut2->SetLineWidth(2);

  h_ratio->SetLineColor(kBlue + 1);
  h_ratio->SetMarkerColor(kBlue + 1);
  h_ratio->SetMarkerStyle(20);
  h_ratio->SetLineWidth(2);

  TCanvas* c = new TCanvas("c_timing_spectra", "", 800, 800);

  TPad* pad_top = new TPad("pad_top", "", 0.0, 0.30, 1.0, 1.0);
  TPad* pad_bot = new TPad("pad_bot", "", 0.0, 0.0, 1.0, 0.30);

  pad_top->SetBottomMargin(0.02);
  pad_top->SetLeftMargin(0.12);
  pad_top->SetRightMargin(0.05);
  pad_top->SetTopMargin(0.05);
  pad_top->SetTicks(1,1);
  pad_top->SetLogy();

  pad_bot->SetTopMargin(0.03);
  pad_bot->SetBottomMargin(0.30);
  pad_bot->SetLeftMargin(0.12);
  pad_bot->SetRightMargin(0.05);
  pad_bot->SetTicks(1,1);

  pad_top->Draw();
  pad_bot->Draw();

  pad_top->cd();
  h_cut1->GetYaxis()->SetTitle("Counts");
  h_cut1->GetXaxis()->SetLabelSize(0);
  h_cut1->GetXaxis()->SetTitleSize(0);
  h_cut1->GetYaxis()->SetTitleSize(0.05);
  h_cut1->GetYaxis()->SetLabelSize(0.045);
  h_cut1->GetYaxis()->CenterTitle();
  h_cut1->SetMinimum(1e-6);
  h_cut1->SetMaximum(h_cut1->GetMaximum()*1e+03);
  h_cut1->GetXaxis()->SetRangeUser(15,70);
  h_cut1->Draw("E1");
  h_cut2->Draw("E1 SAME");

  TLegend* leg = new TLegend(0.30, 0.75, 0.58, 0.88);
  SetLegendStyle(leg);
  leg->AddEntry(h_cut1, "Nominal event level dijet", "lep");
  leg->AddEntry(h_cut2, "Pair level dijet", "lep");
  leg->Draw("same");

  drawText("#it{#bf{sPHENIX}} Internal",0.69,0.88,1,18);
  drawText("pp #kern[-0.25]{#sqrt{s}} = 200 GeV",0.69,0.81,1,18);
  drawText("|#eta| < 0.7",0.69,0.74,1,18);

  pad_bot->cd();
  h_ratio->GetYaxis()->SetTitle("Pair/Event");
  h_ratio->GetXaxis()->SetTitle("Uncalib. reco p_{T} [GeV]");
  h_ratio->GetYaxis()->SetTitleSize(0.10);
  h_ratio->GetYaxis()->SetLabelSize(0.09);
  h_ratio->GetYaxis()->SetTitleOffset(0.55);
  h_ratio->GetXaxis()->SetTitleSize(0.11);
  h_ratio->GetXaxis()->SetLabelSize(0.10);
  h_ratio->GetXaxis()->SetTitleOffset(1.0);
  h_ratio->GetYaxis()->SetNdivisions(505);
  h_ratio->GetXaxis()->SetRangeUser(15,70);
  h_ratio->GetXaxis()->CenterTitle();
  h_ratio->GetYaxis()->CenterTitle();
  h_ratio->SetMinimum(0.5);
  h_ratio->SetMaximum(1.5);
  h_ratio->Draw("hist");

  c->SaveAs(output_pdf);

  delete leg;
  delete pad_top;
  delete pad_bot;
  delete c;
  delete h_cut1;
  delete h_cut2;
  delete h_ratio;
}
