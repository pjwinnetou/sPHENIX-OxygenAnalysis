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
#include "unfolding_workflow_pp.h"

namespace {
  static int g_tmp_cnt = 0;
  std::string tmp_pp(const char* pfx = "tmp") {
    return Form("%s_pp_%d", pfx, g_tmp_cnt++);
  }

  const int kIterColors[5] = {kRed+1, kBlue+1, kGreen+2, kMagenta+1, kOrange+7};

  void draw_label_iter_pp()
  {
    drawText("#bf{#it{sPHENIX}} Internal", 0.58, 0.88, 1, 22);
    drawText("p+p #sqrt{#it{s}} = 200 GeV", 0.58, 0.82, 1, 20);
    drawText("|#eta| < 0.7", 0.58, 0.76, 1, 17);
  }

  void draw_iteration_overlay_pp(const std::vector<TH1D*>& hists, const char* outname)
  {
    if (hists.empty()) return;
    TCanvas* c = new TCanvas(tmp_pp("c_overlay").c_str(), "", 800, 800);
    TPad* p1 = new TPad("p1_ov", "", 0.0, 0.32, 1.0, 1.0);
    TPad* p2 = new TPad("p2_ov", "", 0.0, 0.0, 1.0, 0.32);
    p1->SetTopMargin(0.08); p1->SetBottomMargin(0.0);
    p1->SetLeftMargin(0.14); p1->SetRightMargin(0.04);
    p1->SetTicks(1, 1); p1->SetLogy();
    p2->SetTopMargin(0.0); p2->SetBottomMargin(0.32);
    p2->SetLeftMargin(0.14); p2->SetRightMargin(0.04);
    p2->SetTicks(1, 1); p2->SetGridy();
    c->cd(); p1->Draw(); p2->Draw();

    p1->cd();
    TH1D* hframe = static_cast<TH1D*>(hists.front()->Clone(tmp_pp("hframe").c_str()));
    hframe->SetDirectory(nullptr);
    hframe->SetTitle("");
    hframe->GetXaxis()->SetLabelSize(0.0); hframe->GetXaxis()->SetTitleSize(0.0);
    hframe->GetYaxis()->SetTitle("Counts"); hframe->GetYaxis()->CenterTitle();
    hframe->GetYaxis()->SetLabelSize(0.05); hframe->GetYaxis()->SetTitleSize(0.05);
    hframe->GetYaxis()->SetTitleOffset(1.2);
    double ymax = 0.0, ymin = 1e30;
    for (TH1D* h : hists) {
      for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double v = h->GetBinContent(ib);
        if (v <= 0.0) continue;
        ymax = std::max(ymax, v); ymin = std::min(ymin, v);
      }
    }
    if (ymax <= 0.0) ymax = 1.0;
    if (ymin >= ymax) ymin = ymax * 1e-2;
    hframe->GetYaxis()->SetRangeUser(std::max(1e-10, ymin * 0.5), ymax * 50.0);
    hframe->Draw("E");

    TLegend* leg = new TLegend(0.62, 0.62, 0.86, 0.82);
    SetLegendStyle(leg); leg->SetTextSize(0.035);
    for (int k = 0; k < (int)hists.size(); ++k) {
      const int col = kIterColors[k % 5];
      hists[k]->SetLineColor(col); hists[k]->SetMarkerColor(col);
      hists[k]->SetMarkerStyle(20); hists[k]->SetLineWidth(2);
      hists[k]->Draw("E SAME");
      leg->AddEntry(hists[k], Form("Iter %d", k+1), "lep");
    }
    leg->Draw();
    draw_label_iter_pp();

    p2->cd();
    TH1D* hrframe = static_cast<TH1D*>(hists.front()->Clone(tmp_pp("hrframe").c_str()));
    hrframe->SetDirectory(nullptr); hrframe->Reset();
    hrframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hrframe->GetYaxis()->SetTitle("Iter / Iter1");
    hrframe->GetYaxis()->SetRangeUser(0.4, 1.6);
    hrframe->GetYaxis()->SetNdivisions(505);
    hrframe->GetXaxis()->CenterTitle(); hrframe->GetYaxis()->CenterTitle();
    hrframe->GetXaxis()->SetLabelSize(0.10); hrframe->GetYaxis()->SetLabelSize(0.09);
    hrframe->GetXaxis()->SetTitleSize(0.10); hrframe->GetYaxis()->SetTitleSize(0.10);
    hrframe->GetXaxis()->SetTitleOffset(1.1); hrframe->GetYaxis()->SetTitleOffset(0.55);
    hrframe->Draw();
    TLine* line = new TLine(ptbinjet_truth_pp[0], 1.0, ptbinjet_truth_pp[n_ptbinjet_truth_pp], 1.0);
    line->SetLineStyle(2); line->Draw();

    for (int k = 1; k < (int)hists.size(); ++k) {
      TH1D* hratio = static_cast<TH1D*>(hists[k]->Clone(tmp_pp("hratio").c_str()));
      hratio->SetDirectory(nullptr);
      hratio->Divide(hists.front());
      const int col = kIterColors[k % 5];
      hratio->SetLineColor(col); hratio->SetMarkerColor(col);
      hratio->SetMarkerStyle(20); hratio->SetLineWidth(2);
      hratio->Draw("E SAME");
    }

    c->SaveAs(outname);
    delete c;
  }

  void draw_purity_eff_pp(TH1D* h, const char* outname, const char* ytitle)
  {
    if (!h) return;
    TCanvas* c = new TCanvas(tmp_pp("c_pe").c_str(), "", 750, 600);
    c->SetTopMargin(0.08); c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.14); c->SetRightMargin(0.05);
    c->SetTicks(1, 1);
    TH1D* hd = static_cast<TH1D*>(h->Clone(tmp_pp("hd").c_str()));
    hd->SetDirectory(nullptr);
    hd->SetTitle("");
    hd->SetLineColor(kBlue+1); hd->SetMarkerColor(kBlue+1);
    hd->SetMarkerStyle(20); hd->SetLineWidth(2);
    hd->GetXaxis()->CenterTitle(); hd->GetYaxis()->CenterTitle();
    hd->GetYaxis()->SetTitle(ytitle);
    hd->GetYaxis()->SetTitleOffset(1.2);
    hd->GetYaxis()->SetRangeUser(0.0, std::max(1.1, hd->GetMaximum() * 1.3));
    hd->Draw("E");
    draw_label_iter_pp();
    c->SaveAs(outname);
    delete c;
  }
}

void draw_unfold_iter_pp(bool apply_reco_pt_reweight = false,
                         bool apply_reco_emfrac_cut = false)
{
  gStyle->SetOptStat(0);

  const std::string out_dir = UnfoldingWorkflowPP::option_dir("plots_unfolding", apply_reco_pt_reweight, apply_reco_emfrac_cut);
  gSystem->mkdir(out_dir.c_str(), true);

  TFile* funfold = TFile::Open(UnfoldingWorkflowPP::option_root("unfolding_output", apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str(), "READ");
  TFile* fiter   = TFile::Open(UnfoldingWorkflowPP::option_root("unfold_iter_hists", apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str(), "READ");
  if (!funfold || funfold->IsZombie() || !fiter || fiter->IsZombie()) {
    std::cerr << "Cannot open nominal unfolding files" << std::endl;
    return;
  }

  TH1D* h_purity     = static_cast<TH1D*>(funfold->Get("h_purity_nominal"));
  TH1D* h_efficiency = static_cast<TH1D*>(funfold->Get("h_efficiency_nominal"));

  if (h_purity)
    draw_purity_eff_pp(h_purity, Form("%s/c_purity_all.pdf", out_dir.c_str()),
                       "Purity");
  if (h_efficiency)
    draw_purity_eff_pp(h_efficiency, Form("%s/c_efficiency_all.pdf", out_dir.c_str()),
                       "Efficiency");

  const int kMaxIter = 5;

  // Data unfolded overlays
  {
    std::vector<TH1D*> hists;
    for (int iter = 1; iter <= kMaxIter; ++iter) {
      TH1D* h = static_cast<TH1D*>(fiter->Get(Form("h_data_unfold_final_all_nominal_iter%d", iter)));
      if (h) {
        TH1D* hc = static_cast<TH1D*>(h->Clone(Form("h_data_iter%d_draw", iter)));
        hc->SetDirectory(nullptr);
        hists.push_back(hc);
      }
    }
    if (!hists.empty())
      draw_iteration_overlay_pp(hists, Form("%s/c_iteration_overlay_data_all.pdf", out_dir.c_str()));
    for (TH1D* h : hists) delete h;
  }

  // Full MC closure overlays
  {
    std::vector<TH1D*> hists;
    for (int iter = 1; iter <= kMaxIter; ++iter) {
      TH1D* h = static_cast<TH1D*>(fiter->Get(Form("h_full_unfold_final_all_nominal_iter%d", iter)));
      if (h) {
        TH1D* hc = static_cast<TH1D*>(h->Clone(Form("h_full_iter%d_draw", iter)));
        hc->SetDirectory(nullptr);
        hists.push_back(hc);
      }
    }
    if (!hists.empty())
      draw_iteration_overlay_pp(hists, Form("%s/c_iteration_overlay_full_mc_all.pdf", out_dir.c_str()));
    for (TH1D* h : hists) delete h;
  }

  fiter->Close();
  funfold->Close();

  std::cout << "draw_unfold_iter_pp: done -> " << out_dir << "/" << std::endl;
}
