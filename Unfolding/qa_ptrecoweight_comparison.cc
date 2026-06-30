#include <string>
#include <vector>
#include <iostream>

#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TString.h"
#include "TSystem.h"
#include "TStyle.h"

#include "unfolding_workflow.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

static void style_hist(TH1D* h, int col, int marker, float msize = 1.0)
{
  h->SetMarkerColor(col);
  h->SetLineColor(col);
  h->SetMarkerStyle(marker);
  h->SetMarkerSize(msize);
  h->SetLineWidth(2);
}

static TH1D* rebin_to(TH1D* src, TH1D* ref, const char* newname)
{
  int n = ref->GetNbinsX();
  std::vector<double> edges(n + 1);
  for (int i = 1; i <= n; ++i) edges[i - 1] = ref->GetBinLowEdge(i);
  edges[n] = ref->GetBinLowEdge(n + 1);
  return (TH1D*)src->Rebin(n, newname, edges.data());
}

void qa_ptrecoweight_comparison(bool applyDijetCut = true)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  gSystem->mkdir("qaplots", kTRUE);

  const std::string dijtag    = Form("dijet%d", static_cast<int>(applyDijetCut));
  const char*       dijettext = applyDijetCut ? "Dijet cut applied" : "No dijet cut";

  TFile* fdata = TFile::Open(UnfoldingWorkflow::histmaker_inputdata_file(applyDijetCut).c_str(), "READ");
  TFile* fu1   = TFile::Open(UnfoldingWorkflow::option_root("unfolding_output", true,  applyDijetCut).c_str(), "READ");
  TFile* fu0   = TFile::Open(UnfoldingWorkflow::option_root("unfolding_output", false, applyDijetCut).c_str(), "READ");

  if (!fdata || fdata->IsZombie()) { std::cerr << "Cannot open HistMaker data file\n"; return; }
  if (!fu1   || fu1->IsZombie())   { std::cerr << "Cannot open unfolding_output ptrecoweight1\n"; return; }
  if (!fu0   || fu0->IsZombie())   { std::cerr << "Cannot open unfolding_output ptrecoweight0\n"; return; }

  TH1D* h_data_fine = (TH1D*)fdata->Get("h_sub_jet_pt_calib_cent_all");
  if (!h_data_fine) { std::cerr << "Missing h_sub_jet_pt_calib_cent_all\n"; return; }
  h_data_fine = (TH1D*)h_data_fine->Clone("h_data_fine"); h_data_fine->SetDirectory(nullptr);

  TH1D* h_reco1  = (TH1D*)fu1->Get("h_reco_total_nominal");
  TH1D* h_reco0  = (TH1D*)fu0->Get("h_reco_total_nominal");
  if (!h_reco1 || !h_reco0) { std::cerr << "Missing h_reco_total_nominal\n"; return; }
  h_reco1 = (TH1D*)h_reco1->Clone("h_reco1"); h_reco1->SetDirectory(nullptr);
  h_reco0 = (TH1D*)h_reco0->Clone("h_reco0"); h_reco0->SetDirectory(nullptr);

  TH1D* h_truth1 = (TH1D*)fu1->Get("h_truth_total_nominal");
  TH1D* h_truth0 = (TH1D*)fu0->Get("h_truth_total_nominal");
  if (!h_truth1 || !h_truth0) { std::cerr << "Missing h_truth_total_nominal\n"; return; }
  h_truth1 = (TH1D*)h_truth1->Clone("h_truth1"); h_truth1->SetDirectory(nullptr);
  h_truth0 = (TH1D*)h_truth0->Clone("h_truth0"); h_truth0->SetDirectory(nullptr);

  fdata->Close(); fu1->Close(); fu0->Close();

  TH1D* h_data_rb = rebin_to(h_data_fine, h_reco1, "h_data_rebinned");
  h_data_rb->SetDirectory(nullptr);

  auto norm1 = [](TH1D* h){ if (h->Integral() > 0) h->Scale(1.0 / h->Integral()); };
  norm1(h_data_rb);
  norm1(h_reco1);
  norm1(h_reco0);
  norm1(h_truth1);
  norm1(h_truth0);

  style_hist(h_data_rb, kBlack,   kFullCircle,  1.1);
  style_hist(h_reco1,   kRed+1,   kFullSquare,  1.0);
  style_hist(h_reco0,   kAzure+2, kFullDiamond, 1.4);
  style_hist(h_truth1,  kRed+1,   kFullSquare,  1.0);
  style_hist(h_truth0,  kAzure+2, kFullDiamond, 1.4);

  const double tx = 0.68, ty0 = 0.88, tdy = 0.06;
  {
    TCanvas* c = new TCanvas("c_reco_qa", "", 700, 750);
    c->SetTicks(1, 1);
    TPad* p_top = new TPad("p_top", "", 0, 0.32, 1, 1);
    TPad* p_bot = new TPad("p_bot", "", 0, 0,    1, 0.32);
    p_top->SetBottomMargin(0.00); p_top->SetTopMargin(0.06);
    p_top->SetLeftMargin(0.13);   p_top->SetRightMargin(0.05);
    p_top->SetTicks(1, 1);
    p_bot->SetTopMargin(0.00);    p_bot->SetBottomMargin(0.30);
    p_bot->SetLeftMargin(0.13);   p_bot->SetRightMargin(0.05);
    p_bot->SetTicks(1, 1);
    p_top->Draw(); p_bot->Draw();

    p_top->cd();
    p_top->SetLogy();

    double ymax = h_data_rb->GetMaximum() * 100;
    double ymin = std::min({h_reco0->GetMinimum(0), h_reco1->GetMinimum(0), h_data_rb->GetMinimum(0)}) * 0.3;
    h_data_rb->GetXaxis()->SetLabelSize(0);
    h_data_rb->GetYaxis()->SetTitle("Normalized counts");
    h_data_rb->GetYaxis()->SetTitleSize(0.052);
    h_data_rb->GetYaxis()->SetTitleOffset(1.15);
    h_data_rb->GetYaxis()->SetLabelSize(0.048);
    h_data_rb->GetYaxis()->CenterTitle();
    h_data_rb->GetYaxis()->SetRangeUser(ymin, ymax);
    h_data_rb->Draw("E");
    h_reco1->Draw("HIST same");
    h_reco0->Draw("HIST same");
    h_data_rb->Draw("E same");

    TLegend* leg = new TLegend(0.27, 0.65, 0.60, 0.82);
    SetLegendStyle(leg); leg->SetTextSize(0.032);
    leg->AddEntry(h_data_rb, "Data",                           "PE");
    leg->AddEntry(h_reco1,   "MC w/ reco p_{T} reweighting",  "L");
    leg->AddEntry(h_reco0,   "MC w/o reco p_{T} reweighting", "L");
    leg->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal",     tx, ty0,         kBlack, 18);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV",    tx, ty0 - tdy,   kBlack, 16);
    drawText("|#eta^{jet}| < 0.7, R=0.4",      tx, ty0 - 2*tdy, kBlack, 16);
    drawText(dijettext,                        tx, ty0 - 3*tdy, kBlack, 16);
    drawText("After prior reweighting",        tx, ty0 - 4*tdy, kBlack, 16);

    // ── bottom pad — Data / MC ──
    p_bot->cd();
    TH1D* ratio1 = (TH1D*)h_data_rb->Clone("ratio1_reco"); ratio1->SetDirectory(nullptr);
    TH1D* ratio0 = (TH1D*)h_data_rb->Clone("ratio0_reco"); ratio0->SetDirectory(nullptr);
    ratio1->Divide(h_reco1);
    ratio0->Divide(h_reco0);
    style_hist(ratio1, kRed+1,   kFullSquare,  1.0);
    style_hist(ratio0, kAzure+2, kFullDiamond, 1.4);

    ratio1->GetXaxis()->SetTitle("p_{T}^{reco jet} [GeV]");
    ratio1->GetYaxis()->SetTitle("Data / MC");
    ratio1->GetXaxis()->SetTitleSize(0.13); ratio1->GetXaxis()->SetLabelSize(0.11);
    ratio1->GetYaxis()->SetTitleSize(0.11); ratio1->GetYaxis()->SetLabelSize(0.10);
    ratio1->GetXaxis()->SetTitleOffset(0.9);
    ratio1->GetYaxis()->SetTitleOffset(0.52);
    ratio1->GetYaxis()->SetNdivisions(505);
    ratio1->GetYaxis()->SetRangeUser(0.52, 1.44);
    ratio1->GetYaxis()->CenterTitle();
    ratio1->GetXaxis()->CenterTitle();
    ratio1->Draw("E");
    ratio0->Draw("E same");

    TLine* l1 = new TLine(ratio1->GetXaxis()->GetXmin(), 1,
                           ratio1->GetXaxis()->GetXmax(), 1);
    l1->SetLineStyle(2); l1->SetLineColor(kGray+1); l1->Draw("same");

    c->SaveAs(Form("qaplots/qa_reco_comparison_%s.pdf", dijtag.c_str()));
    delete c;
  }

  {
    TCanvas* c = new TCanvas("c_truth_qa", "", 700, 750);
    c->SetTicks(1, 1);
    TPad* p_top = new TPad("p_top2", "", 0, 0.32, 1, 1);
    TPad* p_bot = new TPad("p_bot2", "", 0, 0,    1, 0.32);
    p_top->SetBottomMargin(0.00); p_top->SetTopMargin(0.06);
    p_top->SetLeftMargin(0.13);   p_top->SetRightMargin(0.05);
    p_top->SetTicks(1, 1);
    p_bot->SetTopMargin(0.00);    p_bot->SetBottomMargin(0.30);
    p_bot->SetLeftMargin(0.13);   p_bot->SetRightMargin(0.05);
    p_bot->SetTicks(1, 1);
    p_top->Draw(); p_bot->Draw();

    // ── top pad ──
    p_top->cd();
    p_top->SetLogy();

    double ymx = std::max(h_truth1->GetMaximum(), h_truth0->GetMaximum()) * 100;
    double ymn = std::min(h_truth1->GetMinimum(0), h_truth0->GetMinimum(0)) * 0.3;
    h_truth1->GetXaxis()->SetLabelSize(0);
    h_truth1->GetYaxis()->SetTitle("Normalized counts");
    h_truth1->GetYaxis()->SetTitleSize(0.052);
    h_truth1->GetYaxis()->SetTitleOffset(1.15);
    h_truth1->GetYaxis()->SetLabelSize(0.048);
    h_truth1->GetYaxis()->CenterTitle();
    h_truth1->GetYaxis()->SetRangeUser(ymn, ymx);
    h_truth1->Draw("HIST");
    h_truth0->Draw("HIST same");

    TLegend* leg2 = new TLegend(0.27, 0.65, 0.60, 0.82);
    SetLegendStyle(leg2); leg2->SetTextSize(0.032);
    leg2->AddEntry(h_truth1, "MC w/ reco p_{T} reweighting",  "L");
    leg2->AddEntry(h_truth0, "MC w/o reco p_{T} reweighting", "L");
    leg2->Draw("same");

    drawText("#bf{#it{sPHENIX}} Internal",     tx, ty0,         kBlack, 18);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV",    tx, ty0 - tdy,   kBlack, 16);
    drawText("|#eta^{jet}| < 0.7, R=0.4",      tx, ty0 - 2*tdy, kBlack, 16);
    drawText(dijettext,                        tx, ty0 - 3*tdy, kBlack, 15);
    drawText("After prior reweighting",        tx, ty0 - 4*tdy, kBlack, 14);

    // ── bottom pad — w/o / w/ ratio ──
    p_bot->cd();
    TH1D* tratio = (TH1D*)h_truth0->Clone("tratio"); tratio->SetDirectory(nullptr);
    tratio->Divide(h_truth1);
    style_hist(tratio, kAzure+2, kFullDiamond, 1.4);

    tratio->GetXaxis()->SetTitle("p_{T}^{truth jet} [GeV]");
    tratio->GetYaxis()->SetTitle("no rew. / rew.");
    tratio->GetXaxis()->SetTitleSize(0.13); tratio->GetXaxis()->SetLabelSize(0.11);
    tratio->GetYaxis()->SetTitleSize(0.095); tratio->GetYaxis()->SetLabelSize(0.10);
    tratio->GetXaxis()->SetTitleOffset(0.9);
    tratio->GetYaxis()->SetTitleOffset(0.60);
    tratio->GetYaxis()->SetNdivisions(505);
    tratio->GetYaxis()->SetRangeUser(0.5, 1.8);
    tratio->GetYaxis()->CenterTitle();
    tratio->GetXaxis()->CenterTitle();
    tratio->Draw("HIST E");

    TLine* l2 = new TLine(tratio->GetXaxis()->GetXmin(), 1,
                           tratio->GetXaxis()->GetXmax(), 1);
    l2->SetLineStyle(2); l2->SetLineColor(kGray+1); l2->Draw("same");

    c->SaveAs(Form("qaplots/qa_truth_comparison_%s.pdf", dijtag.c_str()));
    delete c;
  }

  std::cout << "Saved qaplots/qa_reco_comparison_"  << dijtag << ".pdf\n";
  std::cout << "Saved qaplots/qa_truth_comparison_" << dijtag << ".pdf\n";
}
