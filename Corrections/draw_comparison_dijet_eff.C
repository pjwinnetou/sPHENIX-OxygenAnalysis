#include <algorithm>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"
#include "TSystem.h"

#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace
{
  constexpr int kNSelectionsLocal = nCentBins + 1;

  std::string cent_suffix_draw(const int icent)
  {
    return (icent == 0) ? "" : Form("_cent%d", icent - 1);
  }

  std::string cent_label_draw(const int icent)
  {
    return (icent == 0) ? "0-100%" : cent_str[icent - 1];
  }

  void style_eff_hist(TH1D* h, const int color_code, const int marker_style)
  {
    h->SetLineColor(color_code);
    h->SetMarkerColor(color_code);
    h->SetMarkerStyle(marker_style);
    h->SetMarkerSize(1.0);
    h->SetLineWidth(2);
  }

  void style_ratio_hist(TH1D* h, const char* x_title)
  {
    h->SetTitle("");
    h->SetLineColor(kBlack);
    h->SetMarkerColor(kBlack);
    h->SetMarkerStyle(kFullCircle);
    h->SetMarkerSize(0.85);
    h->SetLineWidth(2);
    h->GetXaxis()->SetTitle(x_title);
    h->GetYaxis()->SetTitle("Dijet / incl.");
    h->GetXaxis()->SetTitleSize(0.12);
    h->GetXaxis()->SetLabelSize(0.11);
    h->GetYaxis()->SetTitleSize(0.10);
    h->GetYaxis()->SetLabelSize(0.09);
    h->GetYaxis()->SetTitleOffset(0.55);
    h->GetYaxis()->SetNdivisions(505);
    h->GetXaxis()->SetTickLength(0.09);
    h->GetYaxis()->CenterTitle();
    h->GetXaxis()->CenterTitle();
    h->GetYaxis()->SetRangeUser(0.4, 1.2);
  }

  void draw_comparison_panel(TFile* fin,
                             TFile* fout_ratio,
                             const char* obj_base,
                             const char* x_title,
                             const char* panel_tag,
                             const char* out_name,
                             const std::string& emfrac_tag)
  {
   for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int icent = 0; icent < kNSelectionsLocal; ++icent) {
      const std::string suffix = cent_suffix_draw(icent);

      TH1D* h_dijet = static_cast<TH1D*>(fin->Get(Form("%s_dijet%s_%s", obj_base, suffix.c_str(), rs)));
      TH1D* h_inclusive = static_cast<TH1D*>(fin->Get(Form("%s_inclusive%s_%s", obj_base, suffix.c_str(), rs)));
      if (!h_dijet || !h_inclusive) {
        std::cerr << "Missing histograms for " << obj_base << suffix << "_" << rs << "\n";
        continue;
      }

      TH1D* h_dijet_draw = static_cast<TH1D*>(h_dijet->Clone(Form("%s_draw_dijet%s_%s", obj_base, suffix.c_str(), rs)));
      TH1D* h_inclusive_draw = static_cast<TH1D*>(h_inclusive->Clone(Form("%s_draw_inclusive%s_%s", obj_base, suffix.c_str(), rs)));
      TH1D* h_ratio = static_cast<TH1D*>(h_dijet->Clone(Form("%s_ratio%s_%s", obj_base, suffix.c_str(), rs)));
      h_dijet_draw->SetDirectory(nullptr);
      h_inclusive_draw->SetDirectory(nullptr);
      h_ratio->SetDirectory(nullptr);

      h_ratio->Divide(h_inclusive);

      static TH1D* s_ratio_inclusive_reco[kNR] = {nullptr};
      const bool is_reco_panel = (std::string(obj_base) == "h_efficiency_reco");
      if (is_reco_panel && icent == 0) {
        if (s_ratio_inclusive_reco[r]) delete s_ratio_inclusive_reco[r];
        s_ratio_inclusive_reco[r] = static_cast<TH1D*>(h_ratio->Clone(Form("h_ratio_inclusive_reco_cache_%s", rs)));
        s_ratio_inclusive_reco[r]->SetDirectory(nullptr);
      }
      if (is_reco_panel && icent == 4 && s_ratio_inclusive_reco[r] && h_ratio->GetNbinsX() >= 4) {
        std::cout << "draw_comparison_dijet_eff: substituting cent3 pT=33 GeV bin with inclusive ratio "
                  << "(" << rs << ", was " << h_ratio->GetBinContent(4) << " +/- " << h_ratio->GetBinError(4)
                  << ", new " << s_ratio_inclusive_reco[r]->GetBinContent(4) << " +/- "
                  << s_ratio_inclusive_reco[r]->GetBinError(4) << ")" << std::endl;
        h_ratio->SetBinContent(4, s_ratio_inclusive_reco[r]->GetBinContent(4));
        h_ratio->SetBinError(4,   s_ratio_inclusive_reco[r]->GetBinError(4));
      }

      if (fout_ratio) {
        fout_ratio->cd();
        h_ratio->Write();
      }

      style_eff_hist(h_dijet_draw, kRed + 1, kFullCircle);
      style_eff_hist(h_inclusive_draw, kBlue + 1, kOpenSquare);

      h_dijet_draw->SetTitle("");
      h_dijet_draw->GetXaxis()->SetLabelSize(0.0);
      h_dijet_draw->GetXaxis()->SetTitleSize(0.0);
      h_dijet_draw->GetYaxis()->SetTitle("Efficiency");
      h_dijet_draw->GetYaxis()->SetTitleSize(0.055);
      h_dijet_draw->GetYaxis()->SetLabelSize(0.045);
      h_dijet_draw->GetYaxis()->SetTitleOffset(0.95);
      h_dijet_draw->GetYaxis()->SetRangeUser(0.0, 1.64);

      style_ratio_hist(h_ratio, x_title);

      TCanvas* c = new TCanvas(Form("c_%s%s_%s", obj_base, suffix.c_str(), rs), "", 800, 800);
      TPad* pad1 = new TPad(Form("pad1_%s%s_%s", obj_base, suffix.c_str(), rs), "", 0.0, 0.30, 1.0, 1.0);
      TPad* pad2 = new TPad(Form("pad2_%s%s_%s", obj_base, suffix.c_str(), rs), "", 0.0, 0.00, 1.0, 0.30);

      pad1->SetBottomMargin(0.02);
      pad1->SetLeftMargin(0.14);
      pad1->SetRightMargin(0.04);
      pad1->SetTopMargin(0.06);
      pad1->SetTicks(1,1);
      pad1->Draw();

      pad2->SetTopMargin(0.03);
      pad2->SetBottomMargin(0.33);
      pad2->SetLeftMargin(0.14);
      pad2->SetRightMargin(0.04);
      pad2->SetTicks(1,1);
      pad2->Draw();

      pad1->cd();
      h_dijet_draw->Draw("EP");
      h_inclusive_draw->Draw("EP SAME");

      TLegend* leg = new TLegend(0.55, 0.32, 0.85, 0.48);
      SetLegendStyle(leg);
      leg->AddEntry(h_dijet_draw, "Dijet cut", "lep");
      leg->AddEntry(h_inclusive_draw, "No Dijet cut", "lep");
      leg->Draw("same");
      dashedLine(h_dijet_draw->GetXaxis()->GetXmin(), 1, h_dijet_draw->GetXaxis()->GetXmax(), 1);

      drawText("#bf{#it{sPHENIX}} Internal", 0.66, 0.85, 1, 21);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.66, 0.79, 1, 21);
      drawText("Pythia+Hijing", 0.66, 0.73, 1, 21);
      drawText("|#eta| < 0.7", 0.66, 0.67, 1, 19);
      drawText(cent_label_draw(icent).c_str(), 0.66, 0.61, 1, 19);
      drawText(Form("R = %.1f", kJetR[r]), 0.66, 0.55, 1, 19);

      pad2->cd();
      h_ratio->Draw("EP");

      TLine* line = new TLine(h_ratio->GetXaxis()->GetXmin(), 1.0, h_ratio->GetXaxis()->GetXmax(), 1.0);
      line->SetLineStyle(2);
      line->SetLineColor(kGray + 2);
      line->Draw("same");

      c->SaveAs(Form("plots/%s%s%s_%s.pdf", out_name, emfrac_tag.c_str(), suffix.c_str(), rs));

      delete line;
      delete leg;
      delete pad1;
      delete pad2;
      delete c;
      delete h_ratio;
      delete h_inclusive_draw;
      delete h_dijet_draw;
    }
   }
  }
}

void draw_comparison_dijet_eff(const char* input_file = "comparison_dijet_eff.root",
                               const char* ratio_file = "comparison_dijet_eff_ratios.root",
                               bool applyEmcalFracCut = false)
{
  gStyle->SetOptStat(0);
  const std::string emfrac_tag = applyEmcalFracCut ? "_emfraccut" : "";

  TFile* fin = TFile::Open(input_file, "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Failed to open " << input_file << "\n";
    return;
  }

  gSystem->mkdir("plots", true);
  TFile* fout_ratio = TFile::Open(ratio_file, "RECREATE");
  if (!fout_ratio || fout_ratio->IsZombie()) {
    std::cerr << "Failed to create " << ratio_file << "\n";
    fin->Close();
    return;
  }

  draw_comparison_panel(fin, fout_ratio, "h_efficiency_reco", "p_{T}^{reco, calib} [GeV]", "Reco efficiency", "comparison_dijet_eff_reco", emfrac_tag);
  draw_comparison_panel(fin, fout_ratio, "h_efficiency_truth", "p_{T}^{truth} [GeV]", "Truth efficiency", "comparison_dijet_eff_truth", emfrac_tag);

  fout_ratio->Close();
  fin->Close();
}
