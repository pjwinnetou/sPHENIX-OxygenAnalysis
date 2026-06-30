// prove_weight_cancels.cc
// root -l -b -q prove_weight_cancels.cc

#include "TCanvas.h"
#include "TH1D.h"
#include "TF1.h"
#include "TROOT.h"
#include "TFile.h"
#include "TMath.h"
#include "TRandom3.h"
#include "TLegend.h"
#include <cmath>

void toy_weight()
{
  gStyle->SetOptStat(0);
  const double lo = 20, hi = 50;
  const int N = hi - lo;

  TH1D* h_matched   = new TH1D("h_matched",   ";p_{T} [GeV];Counts", N, lo, hi);
  TH1D* h_unmatched = new TH1D("h_unmatched", ";p_{T} [GeV];Counts", N, lo, hi);
  TH1D* h_total     = new TH1D("h_total",     ";p_{T} [GeV];Counts", N, lo, hi);
  TH1D* h_matched_w = new TH1D("h_matched_w", ";p_{T} [GeV];Counts #times w", N, lo, hi);
  TH1D* h_unmatched_w = new TH1D("h_unmatched_w", ";p_{T} [GeV];Counts #times w", N, lo, hi);
  TH1D* h_total_w   = new TH1D("h_total_w",   ";p_{T} [GeV];Counts #times w", N, lo, hi);

  TF1 *f_matched = new TF1("f_matched","[0]*exp(-x/[1])",20,50);
  TF1 *f_unmatched= new TF1("f_unmatched","[0]",20,50);
  f_matched->SetParameters(1,10);
  f_unmatched->SetParameter(0,1);

  TF1 *f_weight = new TF1("fweight","[0]+[1]*x",20,50);
  f_weight->SetParameters(-6.5,0.33);

  TRandom3 *rng = new TRandom3(10);

  bool matchdone = false;
  bool unmatchdone = false;
  int fillstat = 10000;


  std::vector<double> filled_matched_values;
  std::vector<double> filled_unmatched_values;
  std::vector<double> filled_values;
  while(true)
  {
    double xmatched = f_matched->GetRandom(rng);
    double xunmatched = f_unmatched->GetRandom(rng);

    if(!matchdone) h_matched->Fill(xmatched);
    if(!unmatchdone) h_unmatched->Fill(xunmatched);

    if(h_matched->GetEffectiveEntries() == fillstat) matchdone=true;
    if(h_unmatched->GetEffectiveEntries() == fillstat) unmatchdone=true;
    if(matchdone && unmatchdone) break;

    filled_values.push_back(xmatched);
    filled_values.push_back(xunmatched);
    filled_matched_values.push_back(xmatched);
    filled_unmatched_values.push_back(xunmatched);
  }
  
  matchdone = false;
  unmatchdone = false;

  h_total->Add(h_matched,1);
  h_total->Add(h_unmatched,1);

  for(int i=0; i<filled_matched_values.size(); i++)
  {
    double x = filled_matched_values[i];
    double w = f_weight->Eval(x);

    h_matched_w->Fill(x,w);
    h_total_w->Fill(x,w);
  }

  for(int i=0; i<filled_unmatched_values.size(); i++)
  {
    double x = filled_unmatched_values[i];
    double w = f_weight->Eval(x); 

    h_unmatched_w->Fill(x,w);
    h_total_w->Fill(x,w);
  }

  TH1D* heff = (TH1D*) h_matched->Clone("heff");
  heff->Divide(heff,h_total,1,1,"B");

  TH1D* heffw = (TH1D*) h_matched_w->Clone("heffw");
  heffw->Divide(h_matched_w,h_total_w,1,1,"B");

  TCanvas* c1 = new TCanvas("c1", "", 700, 600);
  c1->SetTicks(1,1);
  c1->SetLeftMargin(0.1);
  c1->SetBottomMargin(0.1);
  c1->SetTopMargin(0.05);
  c1->SetRightMargin(0.05);
  c1->SetLogy();
  c1->cd();
  h_total->SetLineColor(kBlack);
  h_matched->SetLineColor(kBlue);
  h_unmatched->SetLineColor(kRed);
  h_total->Draw();
  h_matched->Draw("same");
  h_unmatched->Draw("same");
  TLegend *l1 = new TLegend(0.6,0.7,0.9,0.9);
  l1->SetBorderSize(0);
  l1->AddEntry(h_total,"Total","l");
  l1->AddEntry(h_matched,"Matched","l");
  l1->AddEntry(h_unmatched,"Unmatched","l");
  l1->Draw("same");
  double min = std::min(h_matched->GetMinimum(),h_unmatched->GetMinimum());
  double max = std::max(h_matched->GetMaximum(),h_unmatched->GetMaximum());
  h_total->SetMinimum(min*1e-1);
  h_total->SetMaximum(max*2e+01);
  h_total->GetXaxis()->SetTitle("p_{T}");
  h_total->GetYaxis()->SetTitle("Counts");
  h_total->GetXaxis()->CenterTitle();
  h_total->GetYaxis()->CenterTitle();
  c1->SaveAs("toyweight_raw_spectra.pdf");

  TCanvas* c2 = new TCanvas("c2", "", 700, 600);
  c2->SetTicks(1,1);
  c2->SetLeftMargin(0.1);
  c2->SetBottomMargin(0.1);
  c2->SetTopMargin(0.05);
  c2->SetRightMargin(0.05);
  c2->SetLogy();
  c2->cd();
  h_total_w->SetLineColor(kBlack);
  h_matched_w->SetLineColor(kBlue);
  h_unmatched_w->SetLineColor(kRed);
  h_total_w->Draw();
  h_matched_w->Draw("same");
  h_unmatched_w->Draw("same");
  TLegend *l2 = new TLegend(0.6,0.7,0.9,0.9);
  l2->SetBorderSize(0);
  l2->AddEntry(h_total_w,"Total weighted","l");
  l2->AddEntry(h_matched_w,"Matched weighted","l");
  l2->AddEntry(h_unmatched_w,"Unmatched weighted","l");
  l2->Draw("same");
  min = std::min(h_matched_w->GetMinimum(),h_unmatched_w->GetMinimum());
  max = std::max(h_matched_w->GetMaximum(),h_unmatched_w->GetMaximum());
  h_total_w->SetMinimum(min*1e-1);
  h_total_w->SetMaximum(max*2e+01);
  
  h_total_w->GetXaxis()->SetTitle("p_{T}");
  h_total_w->GetYaxis()->SetTitle("Counts");
  h_total_w->GetXaxis()->CenterTitle();
  h_total_w->GetYaxis()->CenterTitle();

  std::cout << "enteries... " << h_total_w->GetEntries() << " " << h_total_w->GetEffectiveEntries() << std::endl;
  c2->SaveAs("toyweight_weighted_spectra.pdf");



  TCanvas* cw = new TCanvas("cw", "", 700, 600);
  cw->SetTicks(1,1);
  cw->SetLeftMargin(0.1);
  cw->SetBottomMargin(0.1);
  cw->SetTopMargin(0.05);
  cw->SetRightMargin(0.05);
  cw->cd();
  TH1D* hdummy = (TH1D*) h_total_w->Clone("hdummy");
  hdummy->Reset();
  hdummy->SetLineColor(kWhite);
  hdummy->Draw();
  hdummy->GetYaxis()->SetRangeUser(0,15);
  f_weight->SetLineColor(kRed);
  f_weight->Draw("same");
  hdummy->GetXaxis()->SetTitle("p_{T}");
  hdummy->GetYaxis()->SetTitle("Counts");
  hdummy->GetXaxis()->CenterTitle();
  hdummy->GetYaxis()->CenterTitle();
  TLegend *lw = new TLegend(0.6,0.7,0.9,0.9);
  lw->SetBorderSize(0);
  lw->AddEntry(f_weight,"Weight function","l");
  lw->Draw("same");
  cw->SaveAs("toyweight_weight_function.pdf");

  TCanvas* ceff = new TCanvas("ceff", "", 700, 600);
  ceff->SetTicks(1,1);
  ceff->SetLeftMargin(0.1);
  ceff->SetBottomMargin(0.1);
  ceff->SetTopMargin(0.05);
  ceff->SetRightMargin(0.05);
  ceff->cd();
  heff->GetYaxis()->SetRangeUser(0,1.2);
  heff->SetLineWidth(2);
  heffw->SetLineWidth(2);
  heff->SetMarkerStyle(kFullSquare);
  heffw->SetMarkerStyle(kFullCircle);
  heff->SetMarkerColor(kBlue);
  heffw->SetMarkerColor(kRed);
  heff->SetLineColor(kBlue);
  heffw->SetLineColor(kRed);
  heff->Draw("PE");
  heffw->Draw("PE same");
  TLegend *l = new TLegend(0.6,0.7,0.9,0.9);
  l->SetBorderSize(0);
  l->AddEntry(heff,"Unweighted","pel");
  l->AddEntry(heffw,"Weighted","pel");
  l->Draw("same");
  heff->GetXaxis()->SetTitle("p_{T}");
  heff->GetYaxis()->SetTitle("Efficiency");
  heff->GetXaxis()->CenterTitle();
  heff->GetYaxis()->CenterTitle();
  ceff->SaveAs("toyweight_efficiency.pdf");


}
