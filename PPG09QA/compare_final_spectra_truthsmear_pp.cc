#include <cmath>
#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

namespace
{
  constexpr double kLumiPP   = 69.18246;
  constexpr double kEtaRange = 1.4;

  inline const char* ppg09_ref_file()
  {
    return "/sphenix/user/hanpuj/CaloDataAna24_ppg09/offline/analysis_unfold_test/backup/backup_59/output_final_spectrum.root";
  }

  TH1D* build_cross_section_ts(TFile* funfold, TH1D* h_data, const int iter, const char* label)
  {
    TH1D* h_purity     = static_cast<TH1D*>(funfold->Get("h_purity_nominal"));
    TH1D* h_efficiency = static_cast<TH1D*>(funfold->Get("h_efficiency_nominal"));
    RooUnfoldResponse* response = static_cast<RooUnfoldResponse*>(funfold->Get("response_nominal"));
    if (!h_purity || !h_efficiency || !response) {
      std::cerr << "Missing purity/efficiency/response in " << funfold->GetName() << std::endl;
      return nullptr;
    }

    TH1D* h_pur = static_cast<TH1D*>(h_purity->Clone(Form("h_purity_corr_%s", label)));
    h_pur->SetDirectory(nullptr);
    for (int ib = 1; ib <= h_pur->GetNbinsX(); ++ib) h_pur->SetBinError(ib, 0.0);

    TH1D* h_eff = static_cast<TH1D*>(h_efficiency->Clone(Form("h_eff_corr_%s", label)));
    h_eff->SetDirectory(nullptr);
    for (int ib = 1; ib <= h_eff->GetNbinsX(); ++ib) h_eff->SetBinError(ib, 0.0);

    TH1D* h_input = static_cast<TH1D*>(h_data->Clone(Form("h_input_%s", label)));
    h_input->SetDirectory(nullptr);
    h_input->Multiply(h_pur);

    RooUnfoldBayes unfold(response, h_input, iter);
    unfold.SetVerbose(0);
    TH1D* h_unf = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
    h_unf->SetName(Form("h_cross_section_%s_iter%d", label, iter));
    h_unf->SetDirectory(nullptr);
    h_unf->Divide(h_eff);
    for (int ib = 1; ib <= h_unf->GetNbinsX(); ++ib) {
      const double w = h_unf->GetBinWidth(ib);
      if (w > 0.0) {
        h_unf->SetBinContent(ib, h_unf->GetBinContent(ib) / w);
        h_unf->SetBinError(ib,   h_unf->GetBinError(ib)   / w);
      }
    }
    h_unf->Scale(1.0 / (kLumiPP * kEtaRange));

    delete h_input;
    delete h_pur;
    delete h_eff;
    return h_unf;
  }

  TGraphErrors* make_ratio_graph_ts(const TH1D* hnum, const TGraphAsymmErrors* gref, const char* name)
  {
    TGraphErrors* gr = new TGraphErrors();
    gr->SetName(name);
    int ip = 0;
    for (int i = 0; i < gref->GetN(); ++i) {
      double x = 0.0, yref = 0.0;
      gref->GetPoint(i, x, yref);
      if (yref <= 0.0) continue;
      const int ib = hnum->GetXaxis()->FindBin(x);
      if (ib < 1 || ib > hnum->GetNbinsX()) continue;
      const double ynum = hnum->GetBinContent(ib);
      const double eerr = hnum->GetBinError(ib);
      gr->SetPoint(ip, x, ynum / yref);
      gr->SetPointError(ip, 0.0, eerr / yref);
      ++ip;
    }
    return gr;
  }

  void style_graph_ts(TGraphErrors* g, const int color, const int marker)
  {
    g->SetMarkerColor(color); g->SetLineColor(color);
    g->SetLineWidth(2); g->SetMarkerStyle(marker); g->SetMarkerSize(1.2);
  }
} // namespace

void compare_final_spectra_truthsmear_pp(int iter = 2)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  // truthsmear unfolding output
  TFile* f_ts   = TFile::Open(UnfoldingWorkflowPP::option_root_truthsmear("unfolding_output", false).c_str(), "READ");
  // nominal (reco smear) unfolding output for comparison
  TFile* f_nom  = TFile::Open(UnfoldingWorkflowPP::option_root("unfolding_output", false).c_str(), "READ");
  TFile* fdata  = TFile::Open(UnfoldingWorkflowPP::inputdata_file(), "READ");
  TFile* fref   = TFile::Open(ppg09_ref_file(), "READ");

  if (!f_ts  || f_ts->IsZombie()  ||
      !f_nom || f_nom->IsZombie() ||
      !fdata || fdata->IsZombie() ||
      !fref  || fref->IsZombie()) {
    std::cerr << "Failed to open one or more input files" << std::endl;
    return;
  }

  TH1D* h_data = static_cast<TH1D*>(fdata->Get("h_sub_jet_pt_calib_all"));
  TGraphAsymmErrors* gref = static_cast<TGraphAsymmErrors*>(fref->Get("g_r04_sphenix_result"));
  if (!h_data || !gref) {
    std::cerr << "Missing h_sub_jet_pt_calib_all or g_r04_sphenix_result" << std::endl;
    fref->Close(); fdata->Close(); f_nom->Close(); f_ts->Close();
    return;
  }

  TH1D* h_ts  = build_cross_section_ts(f_ts,  h_data, iter, "truthsmear");
  TH1D* h_nom = build_cross_section_ts(f_nom, h_data, iter, "recosm");
  if (!h_ts || !h_nom) {
    std::cerr << "Failed to build cross-section histograms" << std::endl;
    fref->Close(); fdata->Close(); f_nom->Close(); f_ts->Close();
    return;
  }

  TGraphErrors* g_ts  = new TGraphErrors(h_ts);
  g_ts->SetName(Form("g_cross_section_truthsmear_iter%d", iter));
  style_graph_ts(g_ts, kRed + 1, kFullCircle);

  TGraphErrors* g_nom = new TGraphErrors(h_nom);
  g_nom->SetName(Form("g_cross_section_recosm_iter%d", iter));
  style_graph_ts(g_nom, kBlack, kOpenCircle);

  gref->SetMarkerColor(kBlue + 1); gref->SetLineColor(kBlue + 1);
  gref->SetLineWidth(2); gref->SetMarkerStyle(kOpenSquare); gref->SetMarkerSize(1.2);

  double ref_xmin = 0.0, ref_xmax = 0.0;
  if (gref->GetN() > 0) {
    double x0 = 0.0, xl = 0.0, yd = 0.0;
    gref->GetPoint(0, x0, yd);
    gref->GetPoint(gref->GetN() - 1, xl, yd);
    ref_xmin = x0 - gref->GetErrorXlow(0);
    ref_xmax = xl + gref->GetErrorXhigh(gref->GetN() - 1);
  } else {
    ref_xmin = h_ts->GetXaxis()->GetXmin();
    ref_xmax = h_ts->GetXaxis()->GetXmax();
  }

  TGraphErrors* gr_ts  = make_ratio_graph_ts(h_ts,  gref, Form("g_ratio_truthsmear_iter%d_over_ref", iter));
  TGraphErrors* gr_nom = make_ratio_graph_ts(h_nom, gref, Form("g_ratio_recosm_iter%d_over_ref", iter));
  style_graph_ts(gr_ts,  kRed + 1, kFullCircle);
  style_graph_ts(gr_nom, kBlack,   kOpenCircle);

  const std::string fout_name = Form("compare_final_spectra_pp_truthsmear_iter%d.root", iter);
  TFile* fout = TFile::Open(fout_name.c_str(), "RECREATE");
  if (fout && !fout->IsZombie()) {
    h_ts->Write();  h_nom->Write();
    g_ts->Write();  g_nom->Write();
    gref->Write("g_reference");
    gr_ts->Write(); gr_nom->Write();
  }

  const std::string pdf_name = Form("c_compare_final_spectra_pp_truthsmear_iter%d.pdf", iter);
  TCanvas* c = new TCanvas(Form("c_compare_pp_ts_iter%d", iter), "", 800, 820);
  TPad* pad1 = new TPad("pad1", "", 0.0, 0.33, 1.0, 1.0);
  TPad* pad2 = new TPad("pad2", "", 0.0, 0.0,  1.0, 0.33);
  pad1->SetTopMargin(0.08);  pad1->SetBottomMargin(0.0);
  pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04);
  pad1->SetTicks(1, 1);      pad1->SetLogy();
  pad2->SetTopMargin(0.0);   pad2->SetBottomMargin(0.30);
  pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04);
  pad2->SetTicks(1, 1);      pad2->SetGridy();
  c->cd(); pad1->Draw(); pad2->Draw();

  pad1->cd();
  g_ts->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  g_ts->GetYaxis()->SetTitle("d^{2}#sigma/dp_{T}d#eta [pb/GeV]");
  g_ts->GetXaxis()->CenterTitle(); g_ts->GetYaxis()->CenterTitle();
  g_ts->GetXaxis()->SetLabelSize(0.0); g_ts->GetXaxis()->SetTitleSize(0.0);
  g_ts->GetYaxis()->SetTitleSize(0.05); g_ts->GetYaxis()->SetLabelSize(0.045);
  g_ts->GetYaxis()->SetTitleOffset(1.3);
  g_ts->GetXaxis()->SetLimits(ref_xmin, ref_xmax);
  g_ts->SetMinimum(1e-9); g_ts->SetMaximum(1e8);
  g_ts->Draw("APE");
  g_nom->Draw("PE SAME");
  gref->Draw("PE SAME");

  TLegend* leg = new TLegend(0.55, 0.45, 0.95, 0.64);
  SetLegendStyle(leg); leg->SetTextSize(0.031);
  leg->AddEntry(g_ts,  "JB (JER truth smear)", "PE");
  leg->AddEntry(g_nom, "JB (JER reco smear)",  "PE");
  leg->AddEntry(gref,  "HP",               "PE");
  leg->Draw();

  drawText("#bf{#it{sPHENIX}} Internal",  0.57, 0.86, 1, 22);
  drawText("p+p #sqrt{#it{s}} = 200 GeV", 0.57, 0.80, 1, 20);
  drawText("|#eta^{jet}| < 0.7",          0.57, 0.74, 1, 18);
  drawText("anti-k_{t} R=0.4",            0.57, 0.68, 1, 18);

  pad2->cd();
  const int nbins_xarr = h_ts->GetNbinsX();
  TH1D* hframe = new TH1D("hframe_ratio_pp_ts", "", nbins_xarr,
                           h_ts->GetXaxis()->GetXbins()->GetArray());
  hframe->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  hframe->GetYaxis()->SetTitle("JB/HP");
  hframe->GetXaxis()->CenterTitle(); hframe->GetYaxis()->CenterTitle();
  hframe->GetXaxis()->SetRangeUser(ref_xmin, ref_xmax);
  hframe->GetYaxis()->SetRangeUser(0.0, 6.0);
  hframe->GetYaxis()->SetNdivisions(505);
  hframe->GetXaxis()->SetTitleSize(0.10); hframe->GetYaxis()->SetTitleSize(0.10);
  hframe->GetXaxis()->SetLabelSize(0.09); hframe->GetYaxis()->SetLabelSize(0.08);
  hframe->GetXaxis()->SetTitleOffset(1.15); hframe->GetYaxis()->SetTitleOffset(0.60);
  hframe->Draw();
  TLine* lref = new TLine(ref_xmin, 1.0, ref_xmax, 1.0);
  lref->SetLineStyle(2); lref->Draw();
  gr_ts->Draw("PE SAME");
  gr_nom->Draw("PE SAME");

  c->SaveAs(pdf_name.c_str());

  if (fout && !fout->IsZombie()) {
    c->Write();
    fout->Close();
  }
  delete c;

  delete h_ts;  delete h_nom;
  delete g_ts;  delete g_nom;
  delete gr_ts; delete gr_nom;

  fref->Close(); fdata->Close(); f_nom->Close(); f_ts->Close();

  std::cout << "compare_final_spectra_truthsmear_pp: done -> " << pdf_name << std::endl;
}
