#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "unfolding_workflow_pp.h"

namespace {
  void draw_label_weights_pp()
  {
    drawText("#bf{#it{sPHENIX}} Internal", 0.58, 0.86, 1, 22);
    drawText("p+p #sqrt{#it{s}} = 200 GeV", 0.58, 0.80, 1, 20);
    drawText("|#eta| < 0.7", 0.58, 0.72, 1, 17);
  }
}

void draw_weights_pp(bool apply_reco_pt_reweight = false,
                     bool apply_reco_emfrac_cut = false)
{
  gStyle->SetOptStat(0);

  const std::string out_dir = UnfoldingWorkflowPP::option_dir("plots_weights", apply_reco_pt_reweight, apply_reco_emfrac_cut);
  gSystem->mkdir(out_dir.c_str(), true);

  TFile* fin = TFile::Open(UnfoldingWorkflowPP::weights_file(apply_reco_pt_reweight, apply_reco_emfrac_cut), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open weights file" << std::endl;
    return;
  }

  TH1D* h_vz = static_cast<TH1D*>(fin->Get("h_vz_ratio"));
  if (h_vz) {
    TH1D* h = static_cast<TH1D*>(h_vz->Clone("h_vz_ratio_draw"));
    h->SetDirectory(nullptr);
    TCanvas* c = new TCanvas("c_vz_weight", "", 700, 500);
    c->SetLeftMargin(0.14); c->SetRightMargin(0.05);
    c->SetTopMargin(0.07);  c->SetBottomMargin(0.14);
    c->SetTicks(1, 1);
    h->SetTitle("");
    h->SetMarkerStyle(kFullCircle);
    h->SetMarkerSize(1.0);
    h->SetLineColor(kBlack);
    h->SetMarkerColor(kBlack);
    h->GetXaxis()->SetTitle("v_{z} [cm]");
    h->GetYaxis()->SetTitle("Data / MC weight");
    h->GetXaxis()->CenterTitle();
    h->GetYaxis()->CenterTitle();
    h->GetYaxis()->SetRangeUser(0.0, std::max(2.0, h->GetMaximum() * 1.3));
    h->Draw("PE");
    TLine* l1 = new TLine(h->GetXaxis()->GetXmin(), 1.0, h->GetXaxis()->GetXmax(), 1.0);
    l1->SetLineStyle(2);
    l1->SetLineColor(kGray + 1);
    l1->Draw();
    draw_label_weights_pp();
    c->SaveAs(Form("%s/c_vz_weight.pdf", out_dir.c_str()));
    delete l1;
    delete c;
    delete h;
  }

  fin->Close();
  std::cout << "draw_weights_pp: done -> " << out_dir << "/" << std::endl;
}
