#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"
#include "../../Headers/analysiscuts.h"

// Cross-check: nodijet / dijet final-spectra ratio, with and without bkg
// subtraction on the nodijet side. Three inputs:
//   - dijet1 (with dijet cut, live nominal)
//   - dijet0 with bkg sub (live nominal, since the nominal pipeline now bakes
//     in the BkgPurity window-method multiplication)
//   - dijet0 without bkg sub (freshly produced via the env-tagged chain in
//     this directory; see make_nobkgremoved_input.cc and chain_nobkg.log)

namespace
{
  const char* kDijetPath        = "../../FinalSpectra/final_spectra_OO_dijet1_ptrecoweight0.root";
  const char* kNominalNoDijet   = "../../FinalSpectra/final_spectra_OO_dijet0_ptrecoweight0.root";
  const char* kNoBkgRemovedFile = "final_spectra_OO_dijet0_ptrecoweight0_nobkgremoved.root";
  const char* kOutTag           = "ptrecoweight0";

  TH1D* fetch(TFile* f, const std::string& hname, const std::string& clone_name)
  {
    if (!f || f->IsZombie()) return nullptr;
    TH1D* h = static_cast<TH1D*>(f->Get(hname.c_str()));
    if (!h) return nullptr;
    TH1D* c = static_cast<TH1D*>(h->Clone(clone_name.c_str()));
    c->SetDirectory(nullptr);
    return c;
  }
}

void draw_dijet_ratio_bkgsub_comparison()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  TFile* f_dijet      = TFile::Open(kDijetPath, "READ");
  TFile* f_nodijet_bk = TFile::Open(kNominalNoDijet, "READ");
  TFile* f_nodijet_nb = TFile::Open(kNoBkgRemovedFile, "READ");
  if (!f_dijet || f_dijet->IsZombie() ||
      !f_nodijet_bk || f_nodijet_bk->IsZombie() ||
      !f_nodijet_nb || f_nodijet_nb->IsZombie()) {
    std::cerr << "draw_dijet_ratio_bkgsub_comparison: failed to open input files\n";
    return;
  }

  const int nSelections = nCentBins + 1;
  const char* sel_labels[nSelections] = {"0-100%", "0-20%", "20-40%", "40-60%", "60-80%"};

  TFile* fout = TFile::Open(Form("dijet_ratio_bkgsub_comparison_%s.root", kOutTag), "RECREATE");

  // Stash ratios for the combined plot.
  TH1D* ratio_bk[nSelections] = {nullptr};
  TH1D* ratio_nb[nSelections] = {nullptr};

  constexpr double xmin = 19.0;
  constexpr double xmax = 60.0;

  for (int isel = 0; isel < nSelections; ++isel) {
    const std::string suffix = (isel == 0) ? "" : Form("_cent%d", isel - 1);
    const std::string hname  = Form("h_taa_normalized_spectrum%s", suffix.c_str());

    TH1D* hdijet     = fetch(f_dijet,      hname, Form("hdijet%s",     suffix.c_str()));
    TH1D* hnodijet_b = fetch(f_nodijet_bk, hname, Form("hnodijet_bk%s", suffix.c_str()));
    TH1D* hnodijet_n = fetch(f_nodijet_nb, hname, Form("hnodijet_nb%s", suffix.c_str()));
    if (!hdijet || !hnodijet_b || !hnodijet_n) {
      std::cerr << "Missing " << hname << " in one of the inputs (isel=" << isel << ")\n";
      continue;
    }

    TH1D* hr_bk = static_cast<TH1D*>(hnodijet_b->Clone(Form("hratio_nodijet_over_dijet_withbkgsub%s", suffix.c_str())));
    TH1D* hr_nb = static_cast<TH1D*>(hnodijet_n->Clone(Form("hratio_nodijet_over_dijet_nobkgsub%s",   suffix.c_str())));
    hr_bk->SetDirectory(nullptr);
    hr_nb->SetDirectory(nullptr);
    hr_bk->Divide(hdijet);
    hr_nb->Divide(hdijet);

    ratio_bk[isel] = hr_bk;
    ratio_nb[isel] = hr_nb;

    // Style: bkg-sub on = blue filled circle, bkg-sub off = black filled square.
    hr_bk->SetMarkerColor(kAzure+2);
    hr_bk->SetLineColor(kAzure+2);
    hr_bk->SetLineWidth(2);
    hr_bk->SetMarkerStyle(kFullCircle);

    hr_nb->SetMarkerColor(kBlack);
    hr_nb->SetLineColor(kBlack);
    hr_nb->SetLineWidth(2);
    hr_nb->SetMarkerStyle(kFullSquare);

    const std::string cname = Form("c_dijet_ratio_bkgsub_compare%s_%s", suffix.c_str(), kOutTag);
    TCanvas* c = new TCanvas(cname.c_str(), "", 700, 600);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.15);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.07);
    c->SetBottomMargin(0.14);
    c->cd();

    TH1D* frame = static_cast<TH1D*>(hr_bk->Clone(Form("frame%s", suffix.c_str())));
    frame->SetDirectory(nullptr);
    frame->Reset();
    frame->GetXaxis()->SetRangeUser(xmin, xmax);
    frame->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    frame->GetXaxis()->CenterTitle();
    frame->GetYaxis()->SetTitle("No-dijet / Dijet");
    frame->GetYaxis()->CenterTitle();
    frame->GetYaxis()->SetRangeUser(0.0, 2.0);
    frame->GetXaxis()->SetTitleSize(0.05);
    frame->GetXaxis()->SetLabelSize(0.045);
    frame->GetYaxis()->SetTitleSize(0.05);
    frame->GetYaxis()->SetLabelSize(0.045);
    frame->GetYaxis()->SetTitleOffset(1.3);
    frame->Draw("axis");

    TLine* line_unity = new TLine(xmin, 1.0, xmax, 1.0);
    line_unity->SetLineStyle(2);
    line_unity->SetLineWidth(1);
    line_unity->SetLineColor(kGray+1);
    line_unity->Draw("same");

    hr_bk->Draw("e p same");
    hr_nb->Draw("e p same");

    TLegend* leg = new TLegend(0.18, 0.70, 0.55, 0.88);
    SetLegendStyle(leg);
    leg->SetTextSize(0.036);
    leg->AddEntry(hr_bk, "With bkg subtraction", "pl");
    leg->AddEntry(hr_nb, "Without bkg subtraction", "pl");
    leg->Draw("same");

    const double sphenixposx  = 0.60;
    const double sphenixposy  = 0.86;
    const double sphenix_ydiff = 0.06;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText(Form("Centrality %s", sel_labels[isel]), sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
    drawText("|#eta^{jet}| < 0.7, anti-k_{t} R=0.4", sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);

    c->SaveAs(Form("%s.pdf", cname.c_str()));

    if (fout && !fout->IsZombie()) {
      fout->cd();
      hr_bk->Write();
      hr_nb->Write();
      c->Write();
    }

    // Print the ratio values for the user.
    std::cout << "--- " << sel_labels[isel] << " (isel=" << isel << ") nodijet/dijet ---" << std::endl;
    std::cout << "  pT-bin   |   with bkg sub   |   without bkg sub" << std::endl;
    for (int ib = 1; ib <= hr_bk->GetNbinsX(); ++ib) {
      const double xc = hr_bk->GetBinCenter(ib);
      if (xc < xmin || xc > xmax) continue;
      printf("  [%5.1f]  |   %8.4f       |   %8.4f\n",
             xc, hr_bk->GetBinContent(ib), hr_nb->GetBinContent(ib));
    }
  }

  // All-centralities overlay: ratios colored by centrality, solid = with bkg sub,
  // dashed open = without bkg sub.
  {
    const std::string cname = Form("c_dijet_ratio_bkgsub_compare_allcent_%s", kOutTag);
    TCanvas* c = new TCanvas(cname.c_str(), "", 800, 600);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.12);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.07);
    c->SetBottomMargin(0.14);
    c->cd();

    // Build axes from cent0 with-bkgsub ratio if available.
    TH1D* frame = nullptr;
    for (int ic = 0; ic < nCentBins; ++ic) {
      if (ratio_bk[ic + 1]) { frame = static_cast<TH1D*>(ratio_bk[ic + 1]->Clone("frame_all")); break; }
    }
    if (!frame) {
      std::cerr << "All-cent overlay: no ratio histograms available, skipping\n";
    } else {
      frame->SetDirectory(nullptr);
      frame->Reset();
      frame->GetXaxis()->SetRangeUser(xmin, xmax);
      frame->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
      frame->GetXaxis()->CenterTitle();
      frame->GetYaxis()->SetTitle("No-dijet / Dijet");
      frame->GetYaxis()->CenterTitle();
      frame->GetYaxis()->SetRangeUser(0.0, 2.0);
      frame->GetXaxis()->SetTitleSize(0.05);
      frame->GetXaxis()->SetLabelSize(0.045);
      frame->GetYaxis()->SetTitleSize(0.05);
      frame->GetYaxis()->SetLabelSize(0.045);
      frame->GetYaxis()->SetTitleOffset(1.0);
      frame->Draw("axis");

      TLine* line_unity = new TLine(xmin, 1.0, xmax, 1.0);
      line_unity->SetLineStyle(2);
      line_unity->SetLineWidth(1);
      line_unity->SetLineColor(kGray+1);
      line_unity->Draw("same");

      TLegend* leg_bk = new TLegend(0.16, 0.72, 0.40, 0.92);
      SetLegendStyle(leg_bk);
      leg_bk->SetTextSize(0.030);
      leg_bk->SetHeader("With bkg sub.", "C");

      TLegend* leg_nb = new TLegend(0.40, 0.72, 0.64, 0.92);
      SetLegendStyle(leg_nb);
      leg_nb->SetTextSize(0.030);
      leg_nb->SetHeader("Without bkg sub.", "C");

      for (int ic = 0; ic < nCentBins; ++ic) {
        const int isel = ic + 1;
        if (!ratio_bk[isel] || !ratio_nb[isel]) continue;
        ratio_bk[isel]->SetMarkerColor(color[ic]);
        ratio_bk[isel]->SetLineColor(color[ic]);
        ratio_bk[isel]->SetMarkerStyle(kFullCircle);
        ratio_bk[isel]->SetLineWidth(2);
        ratio_bk[isel]->SetLineStyle(1);
        ratio_bk[isel]->Draw("e p same");
        leg_bk->AddEntry(ratio_bk[isel], cent_str[ic].c_str(), "pl");

        ratio_nb[isel]->SetMarkerColor(color[ic]);
        ratio_nb[isel]->SetLineColor(color[ic]);
        ratio_nb[isel]->SetMarkerStyle(kOpenSquare);
        ratio_nb[isel]->SetLineWidth(2);
        ratio_nb[isel]->SetLineStyle(2);
        ratio_nb[isel]->Draw("e p same");
        leg_nb->AddEntry(ratio_nb[isel], cent_str[ic].c_str(), "pl");
      }
      leg_bk->Draw("same");
      leg_nb->Draw("same");

      const double sphenixposx  = 0.70;
      const double sphenixposy  = 0.86;
      const double sphenix_ydiff = 0.06;
      drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
      drawText("|#eta^{jet}| < 0.7, anti-k_{t} R=0.4", sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);

      c->SaveAs(Form("%s.pdf", cname.c_str()));
      if (fout && !fout->IsZombie()) {
        fout->cd();
        c->Write();
      }
    }
  }

  if (fout) fout->Close();
  f_dijet->Close();
  f_nodijet_bk->Close();
  f_nodijet_nb->Close();
}
