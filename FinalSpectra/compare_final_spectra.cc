#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
#include "../Unfolding/unfolding_workflow.h"

namespace
{
  constexpr int   kNR_local           = 6;
  const     char* kJetRSuffix_local[kNR_local] = { "r03","r04","r05","r06","r07","r08" };
  const     char* kJetRLabel_local  [kNR_local] = { "0.3","0.4","0.5","0.6","0.7","0.8" };

  const char* final_dijet_label(const bool applyDijetCut, const bool applyEmcalFracCut,
                                const bool applyEmcalFracCutNoUpper = false)
  {
    const char* base = applyDijetCut ? "Dijet cut" : "No dijet cut";
    if (applyEmcalFracCutNoUpper) return Form("%s + f_{EM} > %.2f", base, kJetEmcalMinFractionCut);
    if (!applyEmcalFracCut) return base;
    return Form("%s + %.2f < f_{EM} < %.2f", base,
                kJetEmcalMinFractionCut, kJetEmcalMaxFractionCut);
  }
}

void get_raa_overlay(bool apply_reco_pt_reweight = true, bool applyEmcalFracCut = false)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string tag_nodijet  = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, false, applyEmcalFracCut);
  const std::string tag_withdijet = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, true, applyEmcalFracCut);

  TFile* f_nodijet   = TFile::Open(Form("final_spectra_OO_%s.root", tag_nodijet.c_str()),   "READ");
  TFile* f_withdijet = TFile::Open(Form("final_spectra_OO_%s.root", tag_withdijet.c_str()), "READ");
  if (!f_nodijet || f_nodijet->IsZombie() || !f_withdijet || f_withdijet->IsZombie()) {
    std::cerr << "get_raa_overlay: failed to open input files" << std::endl;
    return;
  }

  const std::string overlay_tag = Form("ptrecoweight%d%s", static_cast<int>(apply_reco_pt_reweight),
                                        applyEmcalFracCut ? "_emfraccut" : "");
  TFile* fout = TFile::Open(Form("raa_overlay_dijet_comparison_%s.root", overlay_tag.c_str()), "RECREATE");

  for (int ir = 0; ir < kNR_local; ++ir) {
    const char* rs = kJetRSuffix_local[ir];
    const char* rl = kJetRLabel_local[ir];

    TGraphAsymmErrors* graa_nodijet   = (TGraphAsymmErrors*) f_nodijet->Get(Form("graa_%s", rs));
    TGraphAsymmErrors* graa_withdijet = (TGraphAsymmErrors*) f_withdijet->Get(Form("graa_%s", rs));
    if (!graa_nodijet || !graa_withdijet) {
      std::cerr << "get_raa_overlay: missing graa_" << rs << " in one of the files" << std::endl;
      continue;
    }

    graa_nodijet  = (TGraphAsymmErrors*) graa_nodijet->Clone(Form("graa_nodijet_%s", rs));
    graa_withdijet = (TGraphAsymmErrors*) graa_withdijet->Clone(Form("graa_withdijet_%s", rs));

    graa_nodijet->SetMarkerColor(kBlack);
    graa_nodijet->SetLineColor(kBlack);
    graa_nodijet->SetLineWidth(2);
    graa_nodijet->SetMarkerStyle(kFullCircle);
    graa_nodijet->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    graa_nodijet->GetYaxis()->SetTitle("R_{AA}");
    graa_nodijet->GetXaxis()->CenterTitle();
    graa_nodijet->GetYaxis()->CenterTitle();
    graa_nodijet->GetYaxis()->SetRangeUser(0, 2);

    graa_withdijet->SetMarkerColor(kRed+1);
    graa_withdijet->SetLineColor(kRed+1);
    graa_withdijet->SetLineWidth(2);
    graa_withdijet->SetMarkerStyle(kFullSquare);

    TCanvas* c_raa_overlay = new TCanvas(Form("c_raa_overlay_%s", rs), "", 700, 600);
    c_raa_overlay->cd();
    c_raa_overlay->SetTicks(1, 1);
    c_raa_overlay->SetLeftMargin(0.13);
    c_raa_overlay->SetRightMargin(0.05);
    c_raa_overlay->SetTopMargin(0.05);
    c_raa_overlay->SetBottomMargin(0.10);

    graa_nodijet->Draw("APE");
    graa_withdijet->Draw("PE same");

    TLine* line_unity = new TLine(graa_nodijet->GetXaxis()->GetXmin(), 1.0,
                                  graa_nodijet->GetXaxis()->GetXmax(), 1.0);
    line_unity->SetLineStyle(2);
    line_unity->SetLineWidth(1);
    line_unity->SetLineColor(kGray+1);
    line_unity->Draw("same");

    TLegend* leg = new TLegend(0.24, 0.72, 0.58, 0.87);
    SetLegendStyle(leg);
    leg->SetTextSize(0.028);
    leg->AddEntry(graa_nodijet,   "Inclusive (no dijet cut)", "PE");
    leg->AddEntry(graa_withdijet, "Dijet cut", "PE");
    leg->Draw("same");

    double sphenixposx = 0.63;
    double sphenixposy = 0.87;
    double sphenix_ydiff = 0.07;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText("|#eta^{jet}| < 0.7", sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
    drawText(Form("anti-k_{t} #it{R}=%s", rl), sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);

    c_raa_overlay->SaveAs(Form("c_raa_overlay_dijet_comparison_%s_%s.pdf", overlay_tag.c_str(), rs));

    if (fout && !fout->IsZombie()) {
      fout->cd();
      graa_nodijet->Write();
      graa_withdijet->Write();
      c_raa_overlay->Write();
    }
  }

  if (fout) fout->Close();
  f_nodijet->Close();
  f_withdijet->Close();
}

void get_raa_overlay_emfraccut_vs_dijet1(bool apply_reco_pt_reweight = true)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string tag_emfraccut = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, false, true);
  const std::string tag_dijet1    = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, true,  false);

  TFile* f_emfraccut = TFile::Open(Form("final_spectra_OO_%s.root", tag_emfraccut.c_str()), "READ");
  TFile* f_dijet1    = TFile::Open(Form("final_spectra_OO_%s.root", tag_dijet1.c_str()),    "READ");
  if (!f_emfraccut || f_emfraccut->IsZombie() || !f_dijet1 || f_dijet1->IsZombie()) {
    std::cerr << "get_raa_overlay_emfraccut_vs_dijet1: failed to open input files" << std::endl;
    return;
  }

  TFile* fout = TFile::Open(Form("raa_overlay_comparison_emfraccutdijet0_vs_dijet1_ptrecoweight%d.root",
                                 static_cast<int>(apply_reco_pt_reweight)), "RECREATE");

  for (int ir = 0; ir < kNR_local; ++ir) {
    const char* rs = kJetRSuffix_local[ir];
    const char* rl = kJetRLabel_local[ir];

    TGraphAsymmErrors* graa_emfraccut = (TGraphAsymmErrors*) f_emfraccut->Get(Form("graa_%s", rs));
    TGraphAsymmErrors* graa_dijet1    = (TGraphAsymmErrors*) f_dijet1->Get(Form("graa_%s", rs));
    if (!graa_emfraccut || !graa_dijet1) {
      std::cerr << "get_raa_overlay_emfraccut_vs_dijet1: missing graa_" << rs << " in one of the files" << std::endl;
      continue;
    }

    graa_emfraccut = (TGraphAsymmErrors*) graa_emfraccut->Clone(Form("graa_emfraccut_%s", rs));
    graa_dijet1    = (TGraphAsymmErrors*) graa_dijet1->Clone(Form("graa_dijet1_%s", rs));

    graa_emfraccut->SetMarkerColor(kBlue+1);
    graa_emfraccut->SetLineColor(kBlue+1);
    graa_emfraccut->SetLineWidth(2);
    graa_emfraccut->SetMarkerStyle(kFullCircle);
    graa_emfraccut->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    graa_emfraccut->GetYaxis()->SetTitle("R_{AA}");
    graa_emfraccut->GetXaxis()->CenterTitle();
    graa_emfraccut->GetYaxis()->CenterTitle();
    graa_emfraccut->GetYaxis()->SetRangeUser(0, 2);

    graa_dijet1->SetMarkerColor(kRed+1);
    graa_dijet1->SetLineColor(kRed+1);
    graa_dijet1->SetLineWidth(2);
    graa_dijet1->SetMarkerStyle(kFullSquare);

    TCanvas* c = new TCanvas(Form("c_raa_emfraccut_vs_dijet1_%s", rs), "", 700, 600);
    c->cd();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);
    c->SetBottomMargin(0.10);

    graa_emfraccut->Draw("APE");
    graa_dijet1->Draw("PE same");

    TLine* line_unity = new TLine(graa_emfraccut->GetXaxis()->GetXmin(), 1.0,
                                  graa_emfraccut->GetXaxis()->GetXmax(), 1.0);
    line_unity->SetLineStyle(2);
    line_unity->SetLineWidth(1);
    line_unity->SetLineColor(kGray+1);
    line_unity->Draw("same");

    TLegend* leg = new TLegend(0.24, 0.72, 0.65, 0.87);
    SetLegendStyle(leg);
    leg->SetTextSize(0.028);
    leg->AddEntry(graa_emfraccut, Form("Inclusive + EMCAL frac cut (%.2f < f_{EM} < %.2f)",
                                       kJetEmcalMinFractionCut, kJetEmcalMaxFractionCut), "PE");
    leg->AddEntry(graa_dijet1,    "Dijet cut", "PE");
    leg->Draw("same");

    double sphenixposx = 0.63;
    double sphenixposy = 0.87;
    double sphenix_ydiff = 0.07;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText("|#eta^{jet}| < 0.7", sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
    drawText(Form("anti-k_{t} #it{R}=%s", rl), sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);

    c->SaveAs(Form("c_raa_overlay_comparison_emfraccutdijet0_vs_dijet1_ptrecoweight%d_%s.pdf",
                   static_cast<int>(apply_reco_pt_reweight), rs));

    if (fout && !fout->IsZombie()) {
      fout->cd();
      graa_emfraccut->Write();
      graa_dijet1->Write();
      c->Write();
    }
  }

  if (fout) fout->Close();
  f_emfraccut->Close();
  f_dijet1->Close();
}

void get_raa_overlay_dijet1_emfraccut_vs_dijet1(bool apply_reco_pt_reweight = true)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string tag_dijet1    = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, true, false);
  const std::string tag_emfraccut = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, true, true);

  TFile* f_dijet1    = TFile::Open(Form("final_spectra_OO_%s.root", tag_dijet1.c_str()),    "READ");
  TFile* f_emfraccut = TFile::Open(Form("final_spectra_OO_%s.root", tag_emfraccut.c_str()), "READ");
  if (!f_dijet1 || f_dijet1->IsZombie() || !f_emfraccut || f_emfraccut->IsZombie()) {
    std::cerr << "get_raa_overlay_dijet1_emfraccut_vs_dijet1: failed to open input files" << std::endl;
    return;
  }

  const std::string out_tag = Form("ptrecoweight%d", static_cast<int>(apply_reco_pt_reweight));
  TFile* fout = TFile::Open(Form("raa_overlay_comparison_%s_dijet1_emfraccut.root", out_tag.c_str()), "RECREATE");

  for (int ir = 0; ir < kNR_local; ++ir) {
    const char* rs = kJetRSuffix_local[ir];
    const char* rl = kJetRLabel_local[ir];

    TGraphAsymmErrors* graa_dijet1    = (TGraphAsymmErrors*) f_dijet1->Get(Form("graa_%s", rs));
    TGraphAsymmErrors* graa_emfraccut = (TGraphAsymmErrors*) f_emfraccut->Get(Form("graa_%s", rs));
    if (!graa_dijet1 || !graa_emfraccut) {
      std::cerr << "get_raa_overlay_dijet1_emfraccut_vs_dijet1: missing graa_" << rs
                << " in one of the files" << std::endl;
      continue;
    }

    graa_dijet1    = (TGraphAsymmErrors*) graa_dijet1->Clone(Form("graa_dijet1_%s", rs));
    graa_emfraccut = (TGraphAsymmErrors*) graa_emfraccut->Clone(Form("graa_dijet1_emfraccut_%s", rs));

    graa_dijet1->SetMarkerColor(kRed+1);
    graa_dijet1->SetLineColor(kRed+1);
    graa_dijet1->SetLineWidth(2);
    graa_dijet1->SetMarkerStyle(kFullSquare);
    graa_dijet1->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    graa_dijet1->GetYaxis()->SetTitle("R_{AA}");
    graa_dijet1->GetXaxis()->CenterTitle();
    graa_dijet1->GetYaxis()->CenterTitle();
    graa_dijet1->GetYaxis()->SetRangeUser(0, 2);

    graa_emfraccut->SetMarkerColor(kBlue+1);
    graa_emfraccut->SetLineColor(kBlue+1);
    graa_emfraccut->SetLineWidth(2);
    graa_emfraccut->SetMarkerStyle(kFullCircle);

    TCanvas* c = new TCanvas(Form("c_raa_dijet1_emfraccut_vs_dijet1_%s", rs), "", 700, 600);
    c->cd();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);
    c->SetBottomMargin(0.10);

    graa_dijet1->Draw("APE");
    graa_emfraccut->Draw("PE same");

    TLine* line_unity = new TLine(graa_dijet1->GetXaxis()->GetXmin(), 1.0,
                                  graa_dijet1->GetXaxis()->GetXmax(), 1.0);
    line_unity->SetLineStyle(2);
    line_unity->SetLineWidth(1);
    line_unity->SetLineColor(kGray+1);
    line_unity->Draw("same");

    TLegend* leg = new TLegend(0.24, 0.72, 0.66, 0.87);
    SetLegendStyle(leg);
    leg->SetTextSize(0.028);
    leg->AddEntry(graa_dijet1,    "Dijet cut", "PE");
    leg->AddEntry(graa_emfraccut, Form("Dijet cut + %.2f < f_{EM} < %.2f",
                                       kJetEmcalMinFractionCut, kJetEmcalMaxFractionCut), "PE");
    leg->Draw("same");

    double sphenixposx = 0.63;
    double sphenixposy = 0.87;
    double sphenix_ydiff = 0.07;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText("|#eta^{jet}| < 0.7", sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
    drawText(Form("anti-k_{t} #it{R}=%s", rl), sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);

    c->SaveAs(Form("c_raa_overlay_comparison_%s_dijet1_emfraccut_%s.pdf", out_tag.c_str(), rs));

    if (fout && !fout->IsZombie()) {
      fout->cd();
      graa_dijet1->Write();
      graa_emfraccut->Write();
      c->Write();
    }
  }

  if (fout) fout->Close();
  f_dijet1->Close();
  f_emfraccut->Close();
}

void get_raa_overlay_dijet_emfrac_all(bool apply_reco_pt_reweight = true)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  struct OverlayConfig {
    bool apply_dijet;
    bool apply_emfrac;
    const char* graph_name;
    std::string label;
    int color;
    int marker;
  };

  const OverlayConfig cfg[4] = {
      {false, false, "graa_dijet0_emfrac0", "No dijet cut", kBlack, kFullCircle},
      {true,  false, "graa_dijet1_emfrac0", "Dijet cut", kRed+1, kFullSquare},
      {false, true,  "graa_dijet0_emfrac1", final_dijet_label(false, true), kBlue+1, kOpenCircle},
      {true,  true,  "graa_dijet1_emfrac1", final_dijet_label(true, true), kGreen+2, kOpenSquare}
  };

  TFile* files[4] = {nullptr};
  for (int i = 0; i < 4; ++i) {
    const std::string tag = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight,
                                                          cfg[i].apply_dijet,
                                                          cfg[i].apply_emfrac);
    files[i] = TFile::Open(Form("final_spectra_OO_%s.root", tag.c_str()), "READ");
    if (!files[i] || files[i]->IsZombie()) {
      std::cerr << "get_raa_overlay_dijet_emfrac_all: failed to open final_spectra_OO_"
                << tag << ".root" << std::endl;
      return;
    }
  }

  const std::string out_tag = Form("ptrecoweight%d", static_cast<int>(apply_reco_pt_reweight));
  TFile* fout = TFile::Open(Form("raa_overlay_comparison_%s_all.root", out_tag.c_str()), "RECREATE");

  for (int ir = 0; ir < kNR_local; ++ir) {
    const char* rs = kJetRSuffix_local[ir];
    const char* rl = kJetRLabel_local[ir];

    TGraphAsymmErrors* graphs[4] = {nullptr};
    bool ok = true;
    for (int i = 0; i < 4; ++i) {
      TGraphAsymmErrors* gin = (TGraphAsymmErrors*) files[i]->Get(Form("graa_%s", rs));
      if (!gin) {
        std::cerr << "get_raa_overlay_dijet_emfrac_all: missing graa_" << rs
                  << " in one of the input files" << std::endl;
        ok = false;
        break;
      }
      graphs[i] = (TGraphAsymmErrors*) gin->Clone(Form("%s_%s", cfg[i].graph_name, rs));
      graphs[i]->SetMarkerColor(cfg[i].color);
      graphs[i]->SetLineColor(cfg[i].color);
      graphs[i]->SetLineWidth(2);
      graphs[i]->SetMarkerStyle(cfg[i].marker);
      graphs[i]->SetMarkerSize(1.1);
      graphs[i]->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
      graphs[i]->GetYaxis()->SetTitle("R_{AA}");
      graphs[i]->GetXaxis()->CenterTitle();
      graphs[i]->GetYaxis()->CenterTitle();
      graphs[i]->GetYaxis()->SetRangeUser(0, 2);
    }
    if (!ok) continue;

    TCanvas* c = new TCanvas(Form("c_raa_overlay_dijet_emfrac_all_%s", rs), "", 760, 620);
    c->cd();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);
    c->SetBottomMargin(0.10);

    graphs[0]->Draw("APE");
    for (int i = 1; i < 4; ++i) graphs[i]->Draw("PE same");

    TLine* line_unity = new TLine(graphs[0]->GetXaxis()->GetXmin(), 1.0,
                                  graphs[0]->GetXaxis()->GetXmax(), 1.0);
    line_unity->SetLineStyle(2);
    line_unity->SetLineWidth(1);
    line_unity->SetLineColor(kGray+1);
    line_unity->Draw("same");

    TLegend* leg = new TLegend(0.20, 0.66, 0.66, 0.87);
    SetLegendStyle(leg);
    leg->SetTextSize(0.028);
    for (int i = 0; i < 4; ++i) leg->AddEntry(graphs[i], cfg[i].label.c_str(), "PE");
    leg->Draw("same");

    double sphenixposx = 0.63;
    double sphenixposy = 0.87;
    double sphenix_ydiff = 0.07;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText("|#eta^{jet}| < 0.7", sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
    drawText(Form("anti-k_{t} #it{R}=%s", rl), sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);

    c->SaveAs(Form("c_raa_overlay_comparison_%s_all_%s.pdf", out_tag.c_str(), rs));

    if (fout && !fout->IsZombie()) {
      fout->cd();
      for (int i = 0; i < 4; ++i) graphs[i]->Write();
      c->Write();
    }
  }

  if (fout) fout->Close();
  for (int i = 0; i < 4; ++i) {
    if (files[i]) files[i]->Close();
  }
}

void get_raa_overlay_dijet_emfrac_all_fixediter(bool apply_reco_pt_reweight = true,
                                                int force_iter = 1,
                                                const char* output_suffix = "")
{
  if (force_iter <= 0) {
    std::cerr << "get_raa_overlay_dijet_emfrac_all_fixediter: force_iter must be > 0" << std::endl;
    return;
  }

  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  struct OverlayConfig {
    bool apply_dijet;
    bool apply_emfrac;
    const char* graph_name;
    std::string label;
    int color;
    int marker;
  };

  const OverlayConfig cfg[4] = {
      {false, false, "graa_dijet0_emfrac0", "No dijet cut", kBlack, kFullCircle},
      {true,  false, "graa_dijet1_emfrac0", "Dijet cut", kRed+1, kFullSquare},
      {false, true,  "graa_dijet0_emfrac1", final_dijet_label(false, true), kBlue+1, kOpenCircle},
      {true,  true,  "graa_dijet1_emfrac1", final_dijet_label(true, true), kGreen+2, kOpenSquare}
  };

  const std::string suffix = (output_suffix && output_suffix[0] != '\0')
      ? output_suffix
      : Form("_iter%dcase", force_iter);

  TFile* files[4] = {nullptr};
  for (int i = 0; i < 4; ++i) {
    const std::string tag = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight,
                                                          cfg[i].apply_dijet,
                                                          cfg[i].apply_emfrac);
    files[i] = TFile::Open(Form("final_spectra_OO_%s%s.root", tag.c_str(), suffix.c_str()), "READ");
    if (!files[i] || files[i]->IsZombie()) {
      std::cerr << "get_raa_overlay_dijet_emfrac_all_fixediter: failed to open final_spectra_OO_"
                << tag << suffix << ".root" << std::endl;
      return;
    }
  }

  const std::string out_tag = Form("ptrecoweight%d", static_cast<int>(apply_reco_pt_reweight));
  TFile* fout = TFile::Open(Form("raa_overlay_comparison_%s_all_iter%dcase.root",
                                 out_tag.c_str(), force_iter), "RECREATE");

  for (int ir = 0; ir < kNR_local; ++ir) {
    const char* rs = kJetRSuffix_local[ir];
    const char* rl = kJetRLabel_local[ir];

    TGraphAsymmErrors* graphs[4] = {nullptr};
    bool ok = true;
    for (int i = 0; i < 4; ++i) {
      TGraphAsymmErrors* gin = static_cast<TGraphAsymmErrors*>(files[i]->Get(Form("graa_%s", rs)));
      if (!gin) {
        std::cerr << "get_raa_overlay_dijet_emfrac_all_fixediter: missing graa_" << rs
                  << " in one of the input files" << std::endl;
        ok = false;
        break;
      }
      graphs[i] = static_cast<TGraphAsymmErrors*>(gin->Clone(Form("%s_%s", cfg[i].graph_name, rs)));
      graphs[i]->SetMarkerColor(cfg[i].color);
      graphs[i]->SetLineColor(cfg[i].color);
      graphs[i]->SetLineWidth(2);
      graphs[i]->SetMarkerStyle(cfg[i].marker);
      graphs[i]->SetMarkerSize(1.1);
      graphs[i]->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
      graphs[i]->GetYaxis()->SetTitle("R_{AA}");
      graphs[i]->GetXaxis()->CenterTitle();
      graphs[i]->GetYaxis()->CenterTitle();
      graphs[i]->GetYaxis()->SetRangeUser(0, 2);
    }
    if (!ok) continue;

    const std::string canvas_name =
        Form("c_raa_overlay_dijet_emfrac_all_ptrecoweight%d_iter%d_%s",
             static_cast<int>(apply_reco_pt_reweight), force_iter, rs);
    TCanvas* c = new TCanvas(canvas_name.c_str(), "", 760, 620);
    c->cd();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);
    c->SetBottomMargin(0.10);

    graphs[0]->Draw("APE");
    for (int i = 1; i < 4; ++i) graphs[i]->Draw("PE same");

    TLine* line_unity = new TLine(graphs[0]->GetXaxis()->GetXmin(), 1.0,
                                  graphs[0]->GetXaxis()->GetXmax(), 1.0);
    line_unity->SetLineStyle(2);
    line_unity->SetLineWidth(1);
    line_unity->SetLineColor(kGray+1);
    line_unity->Draw("same");

    TLegend* leg = new TLegend(0.20, 0.66, 0.66, 0.87);
    SetLegendStyle(leg);
    leg->SetTextSize(0.028);
    for (int i = 0; i < 4; ++i) leg->AddEntry(graphs[i], cfg[i].label.c_str(), "PE");
    leg->Draw("same");

    double sphenixposx = 0.63;
    double sphenixposy = 0.87;
    double sphenix_ydiff = 0.07;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText("|#eta^{jet}| < 0.7", sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
    drawText(Form("anti-k_{t} #it{R}=%s", rl), sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);

    c->SaveAs(Form("c_raa_overlay_comparison_%s_all_iter%dcase_%s.pdf", out_tag.c_str(), force_iter, rs));

    if (fout && !fout->IsZombie()) {
      fout->cd();
      for (int i = 0; i < 4; ++i) graphs[i]->Write();
      c->Write();
    }
  }

  if (fout) fout->Close();
  for (int i = 0; i < 4; ++i) {
    if (files[i]) files[i]->Close();
  }
}

void get_raa_overlay_dijet_emfrac_all_ptrecoweight0_special()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  struct OverlayConfig {
    bool apply_dijet;
    bool apply_emfrac;
    bool apply_emfrac_noupper;
    const char* graph_name;
    std::string label;
    int color;
    int marker;
  };

  const bool apply_reco_pt_reweight = false;
  const OverlayConfig cfg[5] = {
      {false, false, false, "graa_dijet0_emfrac0", "No dijet cut", kBlack, kFullCircle},
      {true,  false, false, "graa_dijet1_emfrac0", "Dijet cut", kRed+1, kFullSquare},
      {false, true,  false, "graa_dijet0_emfrac1", final_dijet_label(false, true), kBlue+1, kOpenCircle},
      {true,  true,  false, "graa_dijet1_emfrac1", final_dijet_label(true, true), kGreen+2, kOpenSquare},
      {false, false, true,  "graa_dijet0_emfracgt015", final_dijet_label(false, false, true), kMagenta+2, kFullDiamond}
  };

  TFile* files[5] = {nullptr};
  for (int i = 0; i < 5; ++i) {
    const std::string tag = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight,
                                                          cfg[i].apply_dijet,
                                                          cfg[i].apply_emfrac,
                                                          cfg[i].apply_emfrac_noupper);
    files[i] = TFile::Open(Form("final_spectra_OO_%s.root", tag.c_str()), "READ");
    if (!files[i] || files[i]->IsZombie()) {
      std::cerr << "get_raa_overlay_dijet_emfrac_all_ptrecoweight0_special: failed to open final_spectra_OO_"
                << tag << ".root" << std::endl;
      return;
    }
  }

  TFile* fout = TFile::Open("raa_overlay_comparison_ptrecoweight0_all_special.root", "RECREATE");

  for (int ir = 0; ir < kNR_local; ++ir) {
    const char* rs = kJetRSuffix_local[ir];
    const char* rl = kJetRLabel_local[ir];

    TGraphAsymmErrors* graphs[5] = {nullptr};
    bool ok = true;
    for (int i = 0; i < 5; ++i) {
      TGraphAsymmErrors* gin = static_cast<TGraphAsymmErrors*>(files[i]->Get(Form("graa_%s", rs)));
      if (!gin) {
        std::cerr << "get_raa_overlay_dijet_emfrac_all_ptrecoweight0_special: missing graa_"
                  << rs << " in one of the input files" << std::endl;
        ok = false;
        break;
      }
      graphs[i] = static_cast<TGraphAsymmErrors*>(gin->Clone(Form("%s_%s", cfg[i].graph_name, rs)));
      graphs[i]->SetMarkerColor(cfg[i].color);
      graphs[i]->SetLineColor(cfg[i].color);
      graphs[i]->SetLineWidth(2);
      graphs[i]->SetMarkerStyle(cfg[i].marker);
      graphs[i]->SetMarkerSize(1.2);
      graphs[i]->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
      graphs[i]->GetYaxis()->SetTitle("R_{AA}");
      graphs[i]->GetXaxis()->CenterTitle();
      graphs[i]->GetYaxis()->CenterTitle();
      graphs[i]->GetYaxis()->SetRangeUser(0, 2);
    }
    if (!ok) continue;

    TCanvas* c = new TCanvas(Form("c_raa_overlay_dijet_emfrac_all_ptrecoweight0_special_%s", rs), "", 820, 620);
    c->cd();
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);
    c->SetBottomMargin(0.10);

    graphs[0]->Draw("APE");
    for (int i = 1; i < 5; ++i) graphs[i]->Draw("PE same");

    TLine* line_unity = new TLine(graphs[0]->GetXaxis()->GetXmin(), 1.0,
                                  graphs[0]->GetXaxis()->GetXmax(), 1.0);
    line_unity->SetLineStyle(2);
    line_unity->SetLineWidth(1);
    line_unity->SetLineColor(kGray+1);
    line_unity->Draw("same");

    TLegend* leg = new TLegend(0.18, 0.62, 0.72, 0.87);
    SetLegendStyle(leg);
    leg->SetTextSize(0.028);
    for (int i = 0; i < 5; ++i) leg->AddEntry(graphs[i], cfg[i].label.c_str(), "PE");
    leg->Draw("same");

    double sphenixposx = 0.63;
    double sphenixposy = 0.87;
    double sphenix_ydiff = 0.07;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText("|#eta^{jet}| < 0.7", sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
    drawText(Form("anti-k_{t} #it{R}=%s", rl), sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);

    c->SaveAs(Form("c_raa_overlay_comparison_ptrecoweight0_all_special_%s.pdf", rs));

    if (fout && !fout->IsZombie()) {
      fout->cd();
      for (int i = 0; i < 5; ++i) graphs[i]->Write();
      c->Write();
    }
  }

  if (fout) fout->Close();
  for (int i = 0; i < 5; ++i) {
    if (files[i]) files[i]->Close();
  }
}

void get_spectrum_ratio_dijet(bool apply_reco_pt_reweight = false, bool applyEmcalFracCut = false)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string tag_nodijet  = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, false, applyEmcalFracCut);
  const std::string tag_withdijet = UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, true,  applyEmcalFracCut);

  TFile* f_nodijet   = TFile::Open(Form("final_spectra_OO_%s.root", tag_nodijet.c_str()),   "READ");
  TFile* f_withdijet = TFile::Open(Form("final_spectra_OO_%s.root", tag_withdijet.c_str()), "READ");
  if (!f_nodijet || f_nodijet->IsZombie() || !f_withdijet || f_withdijet->IsZombie()) {
    std::cerr << "get_spectrum_ratio_dijet: failed to open input files" << std::endl;
    return;
  }

  const std::string out_tag = Form("ptrecoweight%d%s", static_cast<int>(apply_reco_pt_reweight),
                                    applyEmcalFracCut ? "_emfraccut" : "");

  const int nSelections = nCentBins + 1;
  const char* sel_labels[nSelections] = {"0-100%", "0-20%", "20-40%", "40-60%", "60-80%"};

  TFile* fout = TFile::Open(Form("spectrum_ratio_dijet_%s.root", out_tag.c_str()), "RECREATE");

  for (int ir = 0; ir < kNR_local; ++ir) {
    const char* rs = kJetRSuffix_local[ir];
    const char* rl = kJetRLabel_local[ir];

    for (int isel = 0; isel < nSelections; ++isel) {
      const std::string suffix = (isel == 0) ? "" : Form("_cent%d", isel - 1);
      const std::string hname  = Form("h_taa_normalized_spectrum%s_%s", suffix.c_str(), rs);

      TH1D* hno = static_cast<TH1D*>(f_nodijet->Get(hname.c_str()));
      TH1D* hw  = static_cast<TH1D*>(f_withdijet->Get(hname.c_str()));
      if (!hno || !hw) {
        std::cerr << "get_spectrum_ratio_dijet: missing " << hname << std::endl;
        continue;
      }
      hno = static_cast<TH1D*>(hno->Clone(Form("hspec_nodijet%s_%s", suffix.c_str(), rs)));
      hw  = static_cast<TH1D*>(hw->Clone(Form("hspec_dijet%s_%s",    suffix.c_str(), rs)));
      hno->SetDirectory(nullptr);
      hw->SetDirectory(nullptr);

      TH1D* hratio = static_cast<TH1D*>(hw->Clone(Form("hratio_dijet%s_%s", suffix.c_str(), rs)));
      hratio->SetDirectory(nullptr);
      hratio->Divide(hno);

      // style
      hno->SetMarkerColor(kBlack);
      hno->SetLineColor(kBlack);
      hno->SetLineWidth(2);
      hno->SetMarkerStyle(kFullCircle);

      hw->SetMarkerColor(kRed+1);
      hw->SetLineColor(kRed+1);
      hw->SetLineWidth(2);
      hw->SetMarkerStyle(kFullSquare);

      hratio->SetMarkerColor(kRed+1);
      hratio->SetLineColor(kRed+1);
      hratio->SetLineWidth(2);
      hratio->SetMarkerStyle(kFullSquare);

      constexpr double xmin = 19.0;
      constexpr double xmax = 60.0;

      const std::string cname = Form("c_spectrum_ratio_dijet%s_%s_%s", suffix.c_str(), out_tag.c_str(), rs);
      TCanvas* c = new TCanvas(cname.c_str(), "", 700, 750);
      c->cd();

      // top pad: spectra overlay
      TPad* pad_top = new TPad(Form("pad_top_%s_%d", rs, isel), "", 0.0, 0.30, 1.0, 1.0);
      pad_top->SetTicks(1, 1);
      pad_top->SetLeftMargin(0.15);
      pad_top->SetRightMargin(0.05);
      pad_top->SetTopMargin(0.07);
      pad_top->SetBottomMargin(0.03);
      pad_top->SetLogy();
      pad_top->Draw();
      pad_top->cd();

      hno->GetXaxis()->SetRangeUser(xmin, xmax);
      hno->GetYaxis()->SetTitle("#frac{1}{T_{AA}} #frac{dN}{dp_{T}d#eta} [pb/GeV]");
      hno->GetYaxis()->CenterTitle();
      hno->GetXaxis()->SetLabelSize(0);
      hno->GetYaxis()->SetTitleSize(0.055);
      hno->GetYaxis()->SetTitleOffset(1.1);
      hno->SetMinimum(1e-5);
      hno->SetMaximum(1e9);
      hno->Draw("e p");
      hw->Draw("e p same");

      TLegend* leg = new TLegend(0.34, 0.62, 0.6, 0.84);
      SetLegendStyle(leg);
      leg->SetTextSize(0.038);
      leg->AddEntry(hno, "No dijet cut (dijet0)", "pl");
      leg->AddEntry(hw,  "Dijet cut (dijet1)",    "pl");
      leg->Draw("same");

      double sphenixposx = 0.65;
      double sphenixposy = 0.86;
      double sphenix_ydiff = 0.08;
      drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
      drawText(Form("%s", sel_labels[isel]), sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
      drawText(Form("|#eta^{jet}| < 0.7, anti-k_{t} #it{R}=%s", rl), sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);
      if (applyEmcalFracCut)
        drawText(Form("%.2f < f_{EM} < %.2f", kJetEmcalMinFractionCut, kJetEmcalMaxFractionCut),
                 sphenixposx, sphenixposy - sphenix_ydiff*4, 1, 18);

      // bottom pad: ratio
      c->cd();
      TPad* pad_bot = new TPad(Form("pad_bot_%s_%d", rs, isel), "", 0.0, 0.0, 1.0, 0.30);
      pad_bot->SetTicks(1, 1);
      pad_bot->SetLeftMargin(0.15);
      pad_bot->SetRightMargin(0.05);
      pad_bot->SetTopMargin(0.03);
      pad_bot->SetBottomMargin(0.30);
      pad_bot->Draw();
      pad_bot->cd();

      hratio->GetXaxis()->SetRangeUser(xmin, xmax);
      hratio->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
      hratio->GetYaxis()->SetTitle("Dijet / No dijet");
      hratio->GetXaxis()->CenterTitle();
      hratio->GetYaxis()->CenterTitle();
      hratio->GetYaxis()->SetRangeUser(0.0, 1.4);
      hratio->GetXaxis()->SetTitleSize(0.13);
      hratio->GetXaxis()->SetLabelSize(0.11);
      hratio->GetYaxis()->SetTitleSize(0.11);
      hratio->GetYaxis()->SetLabelSize(0.09);
      hratio->GetYaxis()->SetTitleOffset(0.55);
      hratio->GetYaxis()->SetNdivisions(504);
      hratio->Draw("e p");

      TLine* line_unity = new TLine(xmin, 1.0, xmax, 1.0);
      line_unity->SetLineStyle(2);
      line_unity->SetLineWidth(1);
      line_unity->SetLineColor(kGray+1);
      line_unity->Draw("same");

      c->SaveAs(Form("%s.pdf", cname.c_str()));

      if (fout && !fout->IsZombie()) {
        fout->cd();
        hno->Write();
        hw->Write();
        hratio->Write();
        c->Write();
      }
    }
  }

  if (fout) fout->Close();
  f_nodijet->Close();
  f_withdijet->Close();
}

void get_spectrum_ratio_dijet_allcent(bool apply_reco_pt_reweight = false,
                                      bool applyEmcalFracCut = false)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string out_tag = Form("ptrecoweight%d%s", static_cast<int>(apply_reco_pt_reweight),
                                    applyEmcalFracCut ? "_emfraccut" : "");

  TFile* fin = TFile::Open(Form("spectrum_ratio_dijet_%s.root", out_tag.c_str()), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "get_spectrum_ratio_dijet_allcent: cannot open spectrum_ratio_dijet_"
              << out_tag << ".root — run get_spectrum_ratio_dijet() first\n";
    return;
  }

  TFile* fout = TFile::Open(Form("spectrum_ratio_dijet_allcent_%s.root", out_tag.c_str()), "RECREATE");

  for (int ir = 0; ir < kNR_local; ++ir) {
    const char* rs = kJetRSuffix_local[ir];
    const char* rl = kJetRLabel_local[ir];

    TH1D* hno[nCentBins]    = {nullptr};
    TH1D* hw[nCentBins]     = {nullptr};
    TH1D* hratio[nCentBins] = {nullptr};
    bool ok = true;
    for (int ic = 0; ic < nCentBins; ++ic) {
      hno[ic]    = static_cast<TH1D*>(fin->Get(Form("hspec_nodijet_cent%d_%s", ic, rs)));
      hw[ic]     = static_cast<TH1D*>(fin->Get(Form("hspec_dijet_cent%d_%s",   ic, rs)));
      hratio[ic] = static_cast<TH1D*>(fin->Get(Form("hratio_dijet_cent%d_%s",  ic, rs)));
      if (!hno[ic] || !hw[ic] || !hratio[ic]) {
        std::cerr << "get_spectrum_ratio_dijet_allcent: missing histograms for cent" << ic
                  << " " << rs << "\n";
        ok = false;
        break;
      }
      hno[ic]    = static_cast<TH1D*>(hno[ic]->Clone(Form("hno_cent%d_%s_draw", ic, rs)));
      hw[ic]     = static_cast<TH1D*>(hw[ic]->Clone(Form("hw_cent%d_%s_draw", ic, rs)));
      hratio[ic] = static_cast<TH1D*>(hratio[ic]->Clone(Form("hratio_cent%d_%s_draw", ic, rs)));
      hno[ic]->SetDirectory(nullptr);
      hw[ic]->SetDirectory(nullptr);
      hratio[ic]->SetDirectory(nullptr);
    }
    if (!ok) continue;

    constexpr double xmin = 19.0;
    constexpr double xmax = 60.0;

    for (int ic = 0; ic < nCentBins; ++ic) {
      // no-dijet: open marker, same color
      hno[ic]->SetMarkerColor(color[ic]);
      hno[ic]->SetLineColor(color[ic]);
      hno[ic]->SetLineWidth(2);
      hno[ic]->SetLineStyle(2);
      hno[ic]->SetMarkerStyle(kOpenCircle);
      // dijet: filled marker, same color
      hw[ic]->SetMarkerColor(color[ic]);
      hw[ic]->SetLineColor(color[ic]);
      hw[ic]->SetLineWidth(2);
      hw[ic]->SetMarkerStyle(kFullCircle);
      // ratio
      hratio[ic]->SetMarkerColor(color[ic]);
      hratio[ic]->SetLineColor(color[ic]);
      hratio[ic]->SetLineWidth(2);
      hratio[ic]->SetMarkerStyle(kFullCircle);
    }

    const std::string cname = Form("c_spectrum_ratio_dijet_allcent_%s_%s", out_tag.c_str(), rs);
    TCanvas* c = new TCanvas(cname.c_str(), "", 700, 750);
    c->cd();

    TPad* pad_top = new TPad(Form("pad_top_ac_%s", rs), "", 0.0, 0.30, 1.0, 1.0);
    pad_top->SetTicks(1, 1);
    pad_top->SetLeftMargin(0.15);
    pad_top->SetRightMargin(0.05);
    pad_top->SetTopMargin(0.07);
    pad_top->SetBottomMargin(0.03);
    pad_top->SetLogy();
    pad_top->Draw();
    pad_top->cd();

    hno[0]->GetXaxis()->SetRangeUser(xmin, xmax);
    hno[0]->GetYaxis()->SetTitle("#frac{1}{T_{AA}} #frac{dN}{dp_{T}d#eta} [pb/GeV]");
    hno[0]->GetYaxis()->CenterTitle();
    hno[0]->GetXaxis()->SetLabelSize(0);
    hno[0]->GetYaxis()->SetTitleSize(0.055);
    hno[0]->GetYaxis()->SetTitleOffset(1.1);
    hno[0]->SetMinimum(1e-5);
    hno[0]->SetMaximum(1e9);
    hno[0]->Draw("e p");
    for (int ic = 1; ic < nCentBins; ++ic) hno[ic]->Draw("e p same");
    for (int ic = 0; ic < nCentBins; ++ic) hw[ic]->Draw("e p same");

    TLegend* leg_no = new TLegend(0.16, 0.44, 0.39, 0.87);
    SetLegendStyle(leg_no);
    leg_no->SetTextSize(0.036);
    leg_no->SetHeader("No dijet", "C");
    for (int ic = 0; ic < nCentBins; ++ic)
      leg_no->AddEntry(hno[ic], cent_str[ic].c_str(), "pl");
    leg_no->Draw("same");

    TLegend* leg_dijet = new TLegend(0.39, 0.44, 0.62, 0.87);
    SetLegendStyle(leg_dijet);
    leg_dijet->SetTextSize(0.036);
    leg_dijet->SetHeader("Dijet cut", "C");
    for (int ic = 0; ic < nCentBins; ++ic)
      leg_dijet->AddEntry(hw[ic], cent_str[ic].c_str(), "pl");
    leg_dijet->Draw("same");

    double sphenixposx = 0.63;
    double sphenixposy = 0.86;
    double sphenix_ydiff = 0.08;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText(Form("|#eta^{jet}| < 0.7, anti-k_{t} #it{R}=%s", rl), sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
    if (applyEmcalFracCut)
      drawText(Form("%.2f < f_{EM} < %.2f", kJetEmcalMinFractionCut, kJetEmcalMaxFractionCut),
               sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);

    // bottom pad: ratios for all centrality bins overlaid
    c->cd();
    TPad* pad_bot = new TPad(Form("pad_bot_ac_%s", rs), "", 0.0, 0.0, 1.0, 0.30);
    pad_bot->SetTicks(1, 1);
    pad_bot->SetLeftMargin(0.15);
    pad_bot->SetRightMargin(0.05);
    pad_bot->SetTopMargin(0.03);
    pad_bot->SetBottomMargin(0.30);
    pad_bot->Draw();
    pad_bot->cd();

    hratio[0]->GetXaxis()->SetRangeUser(xmin, xmax);
    hratio[0]->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    hratio[0]->GetYaxis()->SetTitle("Dijet / No dijet");
    hratio[0]->GetXaxis()->CenterTitle();
    hratio[0]->GetYaxis()->CenterTitle();
    hratio[0]->GetYaxis()->SetRangeUser(0.0, 2.0);
    hratio[0]->GetXaxis()->SetTitleSize(0.13);
    hratio[0]->GetXaxis()->SetLabelSize(0.11);
    hratio[0]->GetYaxis()->SetTitleSize(0.11);
    hratio[0]->GetYaxis()->SetLabelSize(0.09);
    hratio[0]->GetYaxis()->SetTitleOffset(0.55);
    hratio[0]->GetYaxis()->SetNdivisions(504);
    hratio[0]->Draw("e p");
    for (int ic = 1; ic < nCentBins; ++ic) hratio[ic]->Draw("e p same");

    TLine* line_unity = new TLine(xmin, 1.0, xmax, 1.0);
    line_unity->SetLineStyle(2);
    line_unity->SetLineWidth(1);
    line_unity->SetLineColor(kGray+1);
    line_unity->Draw("same");

    c->SaveAs(Form("%s.pdf", cname.c_str()));

    if (fout && !fout->IsZombie()) {
      fout->cd();
      for (int ic = 0; ic < nCentBins; ++ic) {
        hno[ic]->Write();
        hw[ic]->Write();
        hratio[ic]->Write();
      }
      c->Write();
    }
  }

  if (fout) fout->Close();
  fin->Close();
}
