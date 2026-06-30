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
  constexpr double kLumiPP        = 69.18246;
  constexpr double kEtaRange      = 1.4;

  inline const char* ppg09_ref_file()
  {
    return "/sphenix/user/hanpuj/CaloDataAna24_ppg09/offline/analysis_unfold_test/backup/backup_59/output_final_spectrum.root";
  }

  TH1D* build_cross_section(TFile* funfold, TH1D* h_data, const int iter,
                             const char* label)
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
    // Scale by 1/width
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

  TGraphErrors* make_ratio_graph(const TH1D* hnum, const TGraphAsymmErrors* gref, const char* name)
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

  void style_graph(TGraphErrors* g, const int color, const int marker)
  {
    g->SetMarkerColor(color); g->SetLineColor(color);
    g->SetLineWidth(2); g->SetMarkerStyle(marker); g->SetMarkerSize(1.2);
  }
} // namespace

void compare_final_spectra_pp(int iter = 2)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  TFile* f_norw = TFile::Open(UnfoldingWorkflowPP::option_root("unfolding_output", false).c_str(), "READ");
  TFile* fdata  = TFile::Open(UnfoldingWorkflowPP::inputdata_file(), "READ");
  TFile* fref   = TFile::Open(ppg09_ref_file(), "READ");

  if (!f_norw || f_norw->IsZombie() ||
      !fdata  || fdata->IsZombie()  ||
      !fref   || fref->IsZombie()) {
    std::cerr << "Failed to open one or more input files for pp final-spectrum comparison" << std::endl;
    return;
  }

  TH1D* h_data = static_cast<TH1D*>(fdata->Get("h_sub_jet_pt_calib_all"));
  TGraphAsymmErrors* gref = static_cast<TGraphAsymmErrors*>(fref->Get("g_r04_sphenix_result"));
  if (!h_data || !gref) {
    std::cerr << "Missing h_sub_jet_pt_calib_all or g_r04_sphenix_result" << std::endl;
    fref->Close(); fdata->Close(); f_norw->Close();
    return;
  }

  TH1D* h_result = build_cross_section(f_norw, h_data, iter, "ptrecoweight0");
  if (!h_result) {
    std::cerr << "Failed to build cross-section histogram" << std::endl;
    fref->Close(); fdata->Close(); f_norw->Close();
    return;
  }

  TGraphErrors* g_result = new TGraphErrors(h_result);
  g_result->SetName(Form("g_cross_section_ptrecoweight0_iter%d", iter));
  style_graph(g_result, kRed + 1, kFullCircle);

  gref->SetMarkerColor(kBlue + 1); gref->SetLineColor(kBlue + 1);
  gref->SetLineWidth(2); gref->SetMarkerStyle(kOpenSquare); gref->SetMarkerSize(1.2);

  // x-range from reference
  double ref_xmin = 0.0, ref_xmax = 0.0;
  if (gref->GetN() > 0) {
    double x0 = 0.0, xl = 0.0, yd = 0.0;
    gref->GetPoint(0, x0, yd);
    gref->GetPoint(gref->GetN() - 1, xl, yd);
    ref_xmin = x0 - gref->GetErrorXlow(0);
    ref_xmax = xl + gref->GetErrorXhigh(gref->GetN() - 1);
  } else {
    ref_xmin = h_result->GetXaxis()->GetXmin();
    ref_xmax = h_result->GetXaxis()->GetXmax();
  }

  TGraphErrors* gr_result = make_ratio_graph(h_result, gref,
                                             Form("g_ratio_ptrecoweight0_iter%d_over_ref", iter));
  style_graph(gr_result, kRed + 1, kFullCircle);

  // Write output
  const std::string fout_name = Form("compare_final_spectra_pp_iter%d.root", iter);
  TFile* fout = TFile::Open(fout_name.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Cannot create " << fout_name << std::endl;
  } else {
    h_result->Write();
    g_result->Write();
    gref->Write("g_reference");
    gr_result->Write();
  }

  // Draw
  const std::string pdf_name = Form("c_compare_final_spectra_pp_iter%d.pdf", iter);
  TCanvas* c = new TCanvas(Form("c_compare_pp_iter%d", iter), "", 800, 820);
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
  g_result->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  g_result->GetYaxis()->SetTitle("d^{2}#sigma/dp_{T}d#eta [pb/GeV]");
  g_result->GetXaxis()->CenterTitle(); g_result->GetYaxis()->CenterTitle();
  g_result->GetXaxis()->SetLabelSize(0.0); g_result->GetXaxis()->SetTitleSize(0.0);
  g_result->GetYaxis()->SetTitleSize(0.05); g_result->GetYaxis()->SetLabelSize(0.045);
  g_result->GetYaxis()->SetTitleOffset(1.3);
  g_result->GetXaxis()->SetLimits(ref_xmin, ref_xmax);
  g_result->SetMinimum(1e-9); g_result->SetMaximum(1e8);
  g_result->Draw("APE");
  gref->Draw("PE SAME");

  TLegend* leg = new TLegend(0.67, 0.48, 0.95, 0.64);
  SetLegendStyle(leg); leg->SetTextSize(0.031);
  leg->AddEntry(g_result, "JB", "PE");
  leg->AddEntry(gref,     "HP", "PE");
  leg->Draw();

  drawText("#bf{#it{sPHENIX}} Internal",  0.69, 0.86, 1, 22);
  drawText("p+p #sqrt{#it{s}} = 200 GeV", 0.69, 0.80, 1, 20);
  drawText("|#eta^{jet}| < 0.7",          0.69, 0.74, 1, 18);
  drawText("anti-k_{t} R=0.4",            0.69, 0.68, 1, 18);

  pad2->cd();
  const int nbins_xarr = h_result->GetNbinsX();
  TH1D* hframe = new TH1D("hframe_ratio_pp", "", nbins_xarr,
                           h_result->GetXaxis()->GetXbins()->GetArray());
  hframe->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  hframe->GetYaxis()->SetTitle("JB/HP");
  hframe->GetXaxis()->CenterTitle(); hframe->GetYaxis()->CenterTitle();
  hframe->GetXaxis()->SetRangeUser(ref_xmin, ref_xmax);
  hframe->GetYaxis()->SetRangeUser(0.61, 1.39);
  hframe->GetYaxis()->SetNdivisions(505);
  hframe->GetXaxis()->SetTitleSize(0.10); hframe->GetYaxis()->SetTitleSize(0.10);
  hframe->GetXaxis()->SetLabelSize(0.09); hframe->GetYaxis()->SetLabelSize(0.08);
  hframe->GetXaxis()->SetTitleOffset(1.15); hframe->GetYaxis()->SetTitleOffset(0.60);
  hframe->Draw();
  TLine* lref = new TLine(ref_xmin, 1.0, ref_xmax, 1.0);
  lref->SetLineStyle(2); lref->Draw();
  gr_result->Draw("PE SAME");

  c->SaveAs(pdf_name.c_str());

  if (fout && !fout->IsZombie()) {
    c->Write();
    fout->Close();
  }
  delete c;

  delete h_result;
  delete g_result;
  delete gr_result;

  fref->Close(); fdata->Close(); f_norw->Close();

  std::cout << "compare_final_spectra_pp: done -> " << pdf_name << std::endl;
}
