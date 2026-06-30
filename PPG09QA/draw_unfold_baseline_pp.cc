#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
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
  void draw_label_pp()
  {
    drawText("#bf{#it{sPHENIX}} Internal", 0.58, 0.86, 1, 22);
    drawText("p+p #sqrt{#it{s}} = 200 GeV", 0.58, 0.80, 1, 20);
    drawText("|#eta| < 0.7", 0.58, 0.72, 1, 17);
  }

  void style_ratio_pad(TH1D* h, const char* xtitle, const char* ytitle,
                       double ymin, double ymax)
  {
    h->Reset();
    h->GetXaxis()->SetTitle(xtitle);
    h->GetYaxis()->SetTitle(ytitle);
    h->GetYaxis()->SetRangeUser(ymin, ymax);
    h->GetYaxis()->SetNdivisions(505);
    h->GetXaxis()->CenterTitle();
    h->GetYaxis()->CenterTitle();
    h->GetXaxis()->SetLabelSize(0.10);
    h->GetYaxis()->SetLabelSize(0.09);
    h->GetXaxis()->SetTitleSize(0.10);
    h->GetYaxis()->SetTitleSize(0.10);
    h->GetXaxis()->SetTitleOffset(1.1);
    h->GetYaxis()->SetTitleOffset(0.55);
  }

  void draw_ratio_panel(TH1D* h_total, TH1D* h_matched, TH1D* h_ratio,
                        const char* xtitle, const char* ytitle_top,
                        const char* ytitle_ratio, const char* outname,
                        const char* label_total, const char* label_matched)
  {
    if (!h_total || !h_matched || !h_ratio) return;

    TCanvas* c = new TCanvas(Form("c_rp_%s", outname), "", 800, 800);
    TPad* p1 = new TPad("p1", "", 0.0, 0.32, 1.0, 1.0);
    TPad* p2 = new TPad("p2", "", 0.0, 0.0, 1.0, 0.32);
    p1->SetTopMargin(0.08); p1->SetBottomMargin(0.0);
    p1->SetLeftMargin(0.14); p1->SetRightMargin(0.04);
    p1->SetTicks(1, 1); p1->SetLogy();
    p2->SetTopMargin(0.0); p2->SetBottomMargin(0.32);
    p2->SetLeftMargin(0.14); p2->SetRightMargin(0.04);
    p2->SetTicks(1, 1); p2->SetGridy();
    c->cd(); p1->Draw(); p2->Draw();

    p1->cd();
    TH1D* ht = static_cast<TH1D*>(h_total->Clone(Form("ht_%s", outname)));
    TH1D* hm = static_cast<TH1D*>(h_matched->Clone(Form("hm_%s", outname)));
    ht->SetDirectory(nullptr); hm->SetDirectory(nullptr);
    ht->SetLineColor(kBlack); ht->SetMarkerColor(kBlack); ht->SetMarkerStyle(20); ht->SetLineWidth(2);
    hm->SetLineColor(kBlue+1); hm->SetMarkerColor(kBlue+1); hm->SetMarkerStyle(24); hm->SetLineWidth(2);
    ht->SetTitle("");
    ht->GetXaxis()->SetLabelSize(0.0); ht->GetXaxis()->SetTitleSize(0.0);
    ht->GetYaxis()->SetTitle(ytitle_top);
    ht->GetYaxis()->CenterTitle();
    ht->GetYaxis()->SetLabelSize(0.05); ht->GetYaxis()->SetTitleSize(0.05);
    ht->GetYaxis()->SetTitleOffset(1.2);
    double ymax = std::max(ht->GetMaximum(), hm->GetMaximum());
    double ymin_pos = std::min(ht->GetMinimum(1e-8), hm->GetMinimum(1e-8));
    ht->GetYaxis()->SetRangeUser(std::max(1e-8, ymin_pos * 0.5), ymax * 50.0);
    ht->Draw("E"); hm->Draw("E SAME");

    TLegend* leg = new TLegend(0.18, 0.16, 0.50, 0.32);
    SetLegendStyle(leg); leg->SetTextSize(0.035);
    leg->AddEntry(ht, label_total, "lep");
    leg->AddEntry(hm, label_matched, "lep");
    leg->Draw();
    draw_label_pp();

    p2->cd();
    TH1D* hframe = static_cast<TH1D*>(h_ratio->Clone(Form("hframe_%s", outname)));
    hframe->SetDirectory(nullptr);
    style_ratio_pad(hframe, xtitle, ytitle_ratio, 0.0, 1.2);
    hframe->Draw();
    TH1D* hr = static_cast<TH1D*>(h_ratio->Clone(Form("hr_%s", outname)));
    hr->SetDirectory(nullptr);
    hr->SetLineColor(kRed+1); hr->SetMarkerColor(kRed+1); hr->SetMarkerStyle(20); hr->SetLineWidth(2);
    hr->Draw("E SAME");
    c->SaveAs(outname);
    delete c;
  }

  void draw_closure(TH1D* h_truth, TH1D* h_unfold, const char* outname, const char* unfold_label)
  {
    if (!h_truth || !h_unfold) return;
    TCanvas* c = new TCanvas(Form("c_cl_%s", outname), "", 800, 800);
    TPad* p1 = new TPad("p1", "", 0.0, 0.32, 1.0, 1.0);
    TPad* p2 = new TPad("p2", "", 0.0, 0.0, 1.0, 0.32);
    p1->SetTopMargin(0.08); p1->SetBottomMargin(0.0);
    p1->SetLeftMargin(0.14); p1->SetRightMargin(0.04);
    p1->SetTicks(1, 1); p1->SetLogy();
    p2->SetTopMargin(0.0); p2->SetBottomMargin(0.32);
    p2->SetLeftMargin(0.14); p2->SetRightMargin(0.04);
    p2->SetTicks(1, 1); p2->SetGridy();
    c->cd(); p1->Draw(); p2->Draw();

    p1->cd();
    TH1D* ht = static_cast<TH1D*>(h_truth->Clone("ht_cl")); ht->SetDirectory(nullptr);
    TH1D* hu = static_cast<TH1D*>(h_unfold->Clone("hu_cl")); hu->SetDirectory(nullptr);
    ht->SetLineColor(kBlack); ht->SetMarkerColor(kBlack); ht->SetMarkerStyle(20); ht->SetLineWidth(2);
    hu->SetLineColor(kRed+1); hu->SetMarkerColor(kRed+1); hu->SetMarkerStyle(24); hu->SetLineWidth(2);
    ht->SetTitle("");
    ht->GetXaxis()->SetLabelSize(0.0); ht->GetXaxis()->SetTitleSize(0.0);
    ht->GetYaxis()->SetTitle("Counts"); ht->GetYaxis()->CenterTitle();
    ht->GetYaxis()->SetLabelSize(0.05); ht->GetYaxis()->SetTitleSize(0.05);
    ht->GetYaxis()->SetTitleOffset(1.2);
    double ymax = std::max(ht->GetMaximum(), hu->GetMaximum());
    double ymin_pos = std::min(ht->GetMinimum(1e-8), hu->GetMinimum(1e-8));
    ht->GetYaxis()->SetRangeUser(std::max(1e-8, ymin_pos * 0.5), ymax * 50.0);
    ht->Draw("E"); hu->Draw("E SAME");

    TLegend* leg = new TLegend(0.18, 0.16, 0.50, 0.32);
    SetLegendStyle(leg); leg->SetTextSize(0.035);
    leg->AddEntry(ht, "Truth", "lep");
    leg->AddEntry(hu, unfold_label, "lep");
    leg->Draw();
    draw_label_pp();

    p2->cd();
    TH1D* hframe = static_cast<TH1D*>(h_truth->Clone("hframe_cl")); hframe->SetDirectory(nullptr);
    style_ratio_pad(hframe, "p_{T}^{truth} [GeV]", "Unfold / Truth", 0.4, 1.6);
    hframe->Draw();
    TH1D* hr = static_cast<TH1D*>(h_unfold->Clone("hr_cl")); hr->SetDirectory(nullptr);
    hr->Divide(h_truth);
    hr->SetLineColor(kRed+1); hr->SetMarkerColor(kRed+1); hr->SetMarkerStyle(24); hr->SetLineWidth(2);
    hr->Draw("E SAME");
    c->SaveAs(outname);
    delete c;
  }
}

void draw_unfold_baseline_pp(bool apply_reco_pt_reweight = false,
                             bool apply_reco_emfrac_cut = false,
                             bool apply_truthsmear = false)
{
  gStyle->SetOptStat(0);

  const std::string out_dir = apply_truthsmear
    ? UnfoldingWorkflowPP::option_dir("plots_unfolding_baseline", apply_reco_pt_reweight, apply_reco_emfrac_cut) + "_truthsmear"
    : UnfoldingWorkflowPP::option_dir("plots_unfolding_baseline", apply_reco_pt_reweight, apply_reco_emfrac_cut);
  gSystem->mkdir(out_dir.c_str(), true);

  TFile* funfold = TFile::Open(apply_truthsmear
    ? UnfoldingWorkflowPP::option_root_truthsmear("unfolding_baseline", apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str()
    : UnfoldingWorkflowPP::option_root("unfolding_baseline", apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str(), "READ");
  TFile* finit   = TFile::Open(apply_truthsmear
    ? UnfoldingWorkflowPP::option_root_truthsmear("unfold_iter_baseline", apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str()
    : UnfoldingWorkflowPP::option_root("unfold_iter_baseline", apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str(), "READ");
  if (!funfold || funfold->IsZombie() || !finit || finit->IsZombie()) {
    std::cerr << "Cannot open baseline unfolding files" << std::endl;
    return;
  }

  TH1D* h_purity         = static_cast<TH1D*>(funfold->Get("h_purity_baseline"));
  TH1D* h_efficiency     = static_cast<TH1D*>(funfold->Get("h_efficiency_baseline"));
  TH1D* h_truth_total    = static_cast<TH1D*>(funfold->Get("h_truth_total_baseline"));
  TH1D* h_truth_matched  = static_cast<TH1D*>(funfold->Get("h_truth_matched_baseline"));
  TH1D* h_reco_total     = static_cast<TH1D*>(funfold->Get("h_reco_total_baseline"));
  TH1D* h_reco_matched   = static_cast<TH1D*>(funfold->Get("h_reco_matched_baseline"));
  TH1D* h_truth_half     = static_cast<TH1D*>(funfold->Get("h_truth_total_half_test_baseline"));
  TH1D* h_unfold_final   = static_cast<TH1D*>(finit->Get("h_data_unfold_final_all_baseline_iter1"));
  TH1D* h_full_unfold    = static_cast<TH1D*>(finit->Get("h_full_unfold_final_all_baseline_iter1"));
  TH1D* h_half_unfold    = static_cast<TH1D*>(finit->Get("h_half_unfold_final_all_baseline_iter1"));

  if (!h_purity || !h_efficiency || !h_truth_total || !h_reco_total) {
    std::cerr << "Missing baseline histograms" << std::endl;
    finit->Close(); funfold->Close();
    return;
  }

  // Purity plot
  draw_ratio_panel(h_reco_total, h_reco_matched, h_purity,
                   "p_{T}^{reco,calib} [GeV]", "Counts", "Matched / All",
                   Form("%s/c_purity_all_baseline.pdf", out_dir.c_str()),
                   "MC reco all", "MC reco matched");

  // Efficiency plot
  draw_ratio_panel(h_truth_total, h_truth_matched, h_efficiency,
                   "p_{T}^{truth} [GeV]", "Counts", "Matched / All",
                   Form("%s/c_efficiency_all_baseline.pdf", out_dir.c_str()),
                   "MC truth all", "MC truth matched");

  // Closure plots
  if (h_full_unfold)
    draw_closure(h_truth_total, h_full_unfold,
                 Form("%s/c_closure_full_all_baseline.pdf", out_dir.c_str()),
                 "Full unfold");
  if (h_truth_half && h_half_unfold)
    draw_closure(h_truth_half, h_half_unfold,
                 Form("%s/c_closure_half_all_baseline.pdf", out_dir.c_str()),
                 "Half unfold");

  finit->Close();
  funfold->Close();

  // pT reweight plot (only for ptrecoweight1)
  if (apply_reco_pt_reweight) {
    TFile* fwt = TFile::Open(UnfoldingWorkflowPP::weights_file(apply_reco_pt_reweight, apply_reco_emfrac_cut), "READ");
    if (fwt && !fwt->IsZombie()) {
      TH1D* h_ptrw = static_cast<TH1D*>(fwt->Get("h_pt_ratio_all"));
      TF1*  f_ptrw = static_cast<TF1*> (fwt->Get("f_pt_ratio_all_best"));
      if (h_ptrw) {
        h_ptrw = static_cast<TH1D*>(h_ptrw->Clone("h_pt_ratio_all_draw")); h_ptrw->SetDirectory(nullptr);
        if (f_ptrw) f_ptrw = static_cast<TF1*>(f_ptrw->Clone("f_pt_ratio_all_best_draw"));

        TCanvas* cpt = new TCanvas("c_pt_reweight", "", 700, 500);
        cpt->SetLeftMargin(0.14); cpt->SetRightMargin(0.05);
        cpt->SetTopMargin(0.07);  cpt->SetBottomMargin(0.14);
        cpt->SetTicks(1, 1);

        h_ptrw->SetMarkerStyle(kFullCircle); h_ptrw->SetMarkerSize(1.0);
        h_ptrw->SetMarkerColor(kBlack);      h_ptrw->SetLineColor(kBlack);
        h_ptrw->SetTitle("");
        h_ptrw->GetXaxis()->SetTitle("p_{T}^{reco,calib} [GeV]");
        h_ptrw->GetYaxis()->SetTitle("p_{T} reweight (data / MC reco)");
        h_ptrw->GetXaxis()->CenterTitle(); h_ptrw->GetYaxis()->CenterTitle();
        h_ptrw->GetYaxis()->SetRangeUser(0.0, 1.5);
        h_ptrw->Draw("PE");
        if (f_ptrw) { f_ptrw->SetLineColor(kRed+1); f_ptrw->SetLineWidth(2); f_ptrw->Draw("SAME"); }
        TLine* l1 = new TLine(h_ptrw->GetXaxis()->GetXmin(), 1.0, h_ptrw->GetXaxis()->GetXmax(), 1.0);
        l1->SetLineStyle(2); l1->SetLineColor(kGray+1); l1->Draw();
        draw_label_pp();
        cpt->SaveAs(Form("%s/c_pt_reweight_all_baseline.pdf", out_dir.c_str()));
        delete cpt; delete h_ptrw; if (f_ptrw) delete f_ptrw; delete l1;
      }
      fwt->Close();
    }
  }

  // Prior weight plot
  TFile* fprior = TFile::Open(apply_truthsmear
    ? UnfoldingWorkflowPP::option_root_truthsmear("baseline_prior_weights", apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str()
    : UnfoldingWorkflowPP::option_root("baseline_prior_weights", apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str(), "READ");
  if (fprior && !fprior->IsZombie()) {
    TH1D* h_prior = static_cast<TH1D*>(fprior->Get("h_prior_weight_all"));
    TF1*  f_prior = static_cast<TF1*> (fprior->Get("f_prior_weight_all_sigmoid"));
    if (h_prior) {
      h_prior = static_cast<TH1D*>(h_prior->Clone("h_prior_weight_all_draw"));
      h_prior->SetDirectory(nullptr);
      if (f_prior) f_prior = static_cast<TF1*>(f_prior->Clone("f_prior_weight_all_sigmoid_draw"));

      TCanvas* cp = new TCanvas("c_prior_weight", "", 700, 500);
      cp->SetLeftMargin(0.14); cp->SetRightMargin(0.05);
      cp->SetTopMargin(0.07);  cp->SetBottomMargin(0.14);
      cp->SetTicks(1, 1);

      h_prior->SetMarkerStyle(kFullCircle); h_prior->SetMarkerSize(1.0);
      h_prior->SetMarkerColor(kBlack);      h_prior->SetLineColor(kBlack);
      h_prior->SetTitle("");
      h_prior->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
      h_prior->GetYaxis()->SetTitle("Prior weight");
      h_prior->GetXaxis()->CenterTitle(); h_prior->GetYaxis()->CenterTitle();
      h_prior->GetYaxis()->SetRangeUser(0.0, 3.0);
      h_prior->Draw("PE");

      if (f_prior) {
        f_prior->SetLineColor(kRed+1);
        f_prior->SetLineWidth(2);
        f_prior->Draw("SAME");
      }

      TLine* l1 = new TLine(h_prior->GetXaxis()->GetXmin(), 1.0,
                             h_prior->GetXaxis()->GetXmax(), 1.0);
      l1->SetLineStyle(2); l1->SetLineColor(kGray+1); l1->Draw();

      draw_label_pp();

      cp->SaveAs(Form("%s/c_prior_weight_all_baseline.pdf", out_dir.c_str()));
      delete cp;
      delete h_prior;
      if (f_prior) delete f_prior;
      delete l1;
    }
    fprior->Close();
  }

  std::cout << "draw_unfold_baseline_pp: done -> " << out_dir << "/" << std::endl;
}
