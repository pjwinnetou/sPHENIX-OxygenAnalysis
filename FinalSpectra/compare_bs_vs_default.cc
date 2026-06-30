#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"

namespace
{
  // Build the relative-error histogram from a spectrum hist (err/content per bin).
  TH1D* make_relerr_hist(const TH1D* h, const char* name)
  {
    TH1D* hr = (TH1D*) h->Clone(name);
    hr->SetDirectory(nullptr);
    hr->Reset("ICES");
    for (int b = 1; b <= h->GetNbinsX(); ++b) {
      const double c = h->GetBinContent(b);
      const double e = h->GetBinError(b);
      if (c != 0.0) hr->SetBinContent(b, e / std::abs(c));
      else          hr->SetBinContent(b, 0.0);
      hr->SetBinError(b, 0.0);
    }
    return hr;
  }

  // Build content-ratio histogram (new / old) for the central-value sanity check.
  TH1D* make_central_ratio(const TH1D* h_new, const TH1D* h_old, const char* name)
  {
    TH1D* hr = (TH1D*) h_new->Clone(name);
    hr->SetDirectory(nullptr);
    hr->Reset("ICES");
    for (int b = 1; b <= h_new->GetNbinsX(); ++b) {
      const double cn = h_new->GetBinContent(b);
      const double co = h_old->GetBinContent(b);
      if (co != 0.0) hr->SetBinContent(b, cn / co);
      else           hr->SetBinContent(b, 0.0);
      hr->SetBinError(b, 0.0);
    }
    return hr;
  }

  void style_spectrum(TH1D* h, int col, int marker)
  {
    h->SetMarkerColor(col);
    h->SetLineColor(col);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(1.0);
    h->SetLineWidth(2);
  }

  void style_relerr(TH1D* h, int col, int marker)
  {
    h->SetMarkerColor(col);
    h->SetLineColor(col);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(1.1);
    h->SetLineWidth(2);
  }
}

void compare_bs_vs_default(const char* tag = "dijet0_ptrecoweight0")
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string f_new_name = Form("final_spectra_OO_%s.root", tag);
  const std::string f_old_name = Form("final_spectra_OO_%s_back_default.root", tag);

  TFile* f_new = TFile::Open(f_new_name.c_str(), "READ");
  TFile* f_old = TFile::Open(f_old_name.c_str(), "READ");
  if (!f_new || f_new->IsZombie() || !f_old || f_old->IsZombie()) {
    std::cerr << "Failed to open inputs: " << f_new_name << " or " << f_old_name << std::endl;
    return;
  }

  const int nCent = 4;
  const char* cent_label[nCent + 1] = {"all (MB)", "0-20%", "20-40%", "40-60%", "60-80%"};
  const char* cent_suffix[nCent + 1] = {"", "_cent0", "_cent1", "_cent2", "_cent3"};

  const std::string outpdf = Form("c_compare_bs_vs_default_%s.pdf", tag);

  TCanvas* c = new TCanvas("c_compare", "", 1100, 800);
  c->Print(Form("%s[", outpdf.c_str()));   // open multi-page PDF

  // --- One page per centrality: top = central-value ratio (new/old, sanity),
  //     bottom = relative stat error overlay (old vs new).
  for (int isel = 0; isel <= nCent; ++isel) {
    const std::string hname = Form("h_cross_section%s", cent_suffix[isel]);
    TH1D* h_new = (TH1D*) f_new->Get(hname.c_str());
    TH1D* h_old = (TH1D*) f_old->Get(hname.c_str());
    if (!h_new || !h_old) {
      std::cerr << "Missing " << hname << " in one of the files" << std::endl;
      continue;
    }

    TH1D* h_ratio = make_central_ratio(h_new, h_old, Form("h_central_ratio%s", cent_suffix[isel]));
    TH1D* h_relerr_old = make_relerr_hist(h_old, Form("h_relerr_old%s", cent_suffix[isel]));
    TH1D* h_relerr_new = make_relerr_hist(h_new, Form("h_relerr_new%s", cent_suffix[isel]));

    style_spectrum(h_ratio, kBlack, 20);
    style_relerr(h_relerr_old, kRed + 1, 20);   // old = circle
    style_relerr(h_relerr_new, kBlue + 1, 21);  // new = square (no triangles)

    c->Clear();
    c->Divide(1, 2, 0, 0.02);

    // -- top: central-value ratio new/old (should be ~1)
    c->cd(1);
    gPad->SetTopMargin(0.10);
    gPad->SetBottomMargin(0.02);
    gPad->SetLeftMargin(0.13);
    gPad->SetRightMargin(0.05);
    h_ratio->GetXaxis()->SetRangeUser(15, 70);
    h_ratio->GetYaxis()->SetRangeUser(0.95, 1.05);
    h_ratio->GetYaxis()->SetTitle("nominal new / nominal old");
    h_ratio->GetYaxis()->SetTitleSize(0.07);
    h_ratio->GetYaxis()->SetTitleOffset(0.85);
    h_ratio->GetYaxis()->SetLabelSize(0.06);
    h_ratio->GetXaxis()->SetLabelSize(0.0);
    h_ratio->SetTitle("");
    h_ratio->Draw("P");
    TLine* lone = new TLine(15, 1.0, 70, 1.0);
    lone->SetLineStyle(2); lone->SetLineColor(kGray + 2);
    lone->Draw();

    TLatex tex; tex.SetNDC(); tex.SetTextSize(0.07);
    tex.DrawLatex(0.15, 0.93, Form("centrality: %s    tag: %s", cent_label[isel], tag));

    // -- bottom: relative stat error overlay
    c->cd(2);
    gPad->SetTopMargin(0.02);
    gPad->SetBottomMargin(0.16);
    gPad->SetLeftMargin(0.13);
    gPad->SetRightMargin(0.05);
    double ymax = std::max(h_relerr_old->GetMaximum(), h_relerr_new->GetMaximum());
    h_relerr_old->GetXaxis()->SetRangeUser(15, 70);
    h_relerr_old->GetYaxis()->SetRangeUser(0, ymax * 1.4);
    h_relerr_old->GetYaxis()->SetTitle("relative stat error");
    h_relerr_old->GetYaxis()->SetTitleSize(0.07);
    h_relerr_old->GetYaxis()->SetTitleOffset(0.85);
    h_relerr_old->GetYaxis()->SetLabelSize(0.06);
    h_relerr_old->GetXaxis()->SetTitle("p_{T}^{reco} (GeV)");
    h_relerr_old->GetXaxis()->SetTitleSize(0.07);
    h_relerr_old->GetXaxis()->SetTitleOffset(1.05);
    h_relerr_old->GetXaxis()->SetLabelSize(0.06);
    h_relerr_old->SetTitle("");
    h_relerr_old->Draw("P");
    h_relerr_new->Draw("P SAME");

    TLegend* leg = new TLegend(0.18, 0.74, 0.55, 0.93);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.055);
    leg->AddEntry(h_relerr_old, "default (RooUnfold err)", "lp");
    leg->AddEntry(h_relerr_new, "bootstrap RMS", "lp");
    leg->Draw();

    c->Print(outpdf.c_str());

    // Per-bin print
    std::cout << "\n=== " << hname << "  [" << cent_label[isel] << "] ===" << std::endl;
    std::cout << "  bin  pT_center    nom_old        nom_new        ratio    relerr_old   relerr_new   new/old" << std::endl;
    for (int b = 1; b <= h_new->GetNbinsX(); ++b) {
      const double pt = h_new->GetBinCenter(b);
      const double co = h_old->GetBinContent(b);
      const double cn = h_new->GetBinContent(b);
      const double eo = h_old->GetBinError(b);
      const double en = h_new->GetBinError(b);
      if (co == 0 || cn == 0) continue;
      if (pt < 15 || pt > 70) continue;
      const double ro = std::abs(eo / co);
      const double rn = std::abs(en / cn);
      printf("  %3d  %8.2f  %12.4e  %12.4e   %6.4f   %8.4f   %8.4f   %6.3f\n",
             b, pt, co, cn, cn / co, ro, rn, (ro > 0 ? rn / ro : 0.0));
    }
  }

  // --- R_CP comparison page(s) ---
  for (int ic = 0; ic < nCent - 1; ++ic) {
    const std::string hname = Form("h_rcp_%d", ic);
    TH1D* h_new = (TH1D*) f_new->Get(hname.c_str());
    TH1D* h_old = (TH1D*) f_old->Get(hname.c_str());
    if (!h_new || !h_old) continue;

    TH1D* h_ratio = make_central_ratio(h_new, h_old, Form("h_rcp_central_ratio_%d", ic));
    TH1D* h_relerr_old = make_relerr_hist(h_old, Form("h_rcp_relerr_old_%d", ic));
    TH1D* h_relerr_new = make_relerr_hist(h_new, Form("h_rcp_relerr_new_%d", ic));

    style_spectrum(h_ratio, kBlack, 20);
    style_relerr(h_relerr_old, kRed + 1, 20);
    style_relerr(h_relerr_new, kBlue + 1, 21);

    c->Clear();
    c->Divide(1, 2, 0, 0.02);
    c->cd(1);
    gPad->SetTopMargin(0.10);
    gPad->SetBottomMargin(0.02);
    gPad->SetLeftMargin(0.13);
    gPad->SetRightMargin(0.05);
    h_ratio->GetXaxis()->SetRangeUser(15, 70);
    h_ratio->GetYaxis()->SetRangeUser(0.95, 1.05);
    h_ratio->GetYaxis()->SetTitle("R_{CP} nominal new / old");
    h_ratio->GetYaxis()->SetTitleSize(0.07);
    h_ratio->GetYaxis()->SetTitleOffset(0.85);
    h_ratio->GetYaxis()->SetLabelSize(0.06);
    h_ratio->GetXaxis()->SetLabelSize(0.0);
    h_ratio->SetTitle("");
    h_ratio->Draw("P");
    TLine* lone = new TLine(15, 1.0, 70, 1.0);
    lone->SetLineStyle(2); lone->SetLineColor(kGray + 2);
    lone->Draw();

    TLatex tex; tex.SetNDC(); tex.SetTextSize(0.07);
    tex.DrawLatex(0.15, 0.93, Form("R_{CP}  cent%d / cent3   tag: %s", ic, tag));

    c->cd(2);
    gPad->SetTopMargin(0.02);
    gPad->SetBottomMargin(0.16);
    gPad->SetLeftMargin(0.13);
    gPad->SetRightMargin(0.05);
    double ymax = std::max(h_relerr_old->GetMaximum(), h_relerr_new->GetMaximum());
    h_relerr_old->GetXaxis()->SetRangeUser(15, 70);
    h_relerr_old->GetYaxis()->SetRangeUser(0, ymax * 1.4);
    h_relerr_old->GetYaxis()->SetTitle("relative stat error on R_{CP}");
    h_relerr_old->GetYaxis()->SetTitleSize(0.07);
    h_relerr_old->GetYaxis()->SetTitleOffset(0.85);
    h_relerr_old->GetYaxis()->SetLabelSize(0.06);
    h_relerr_old->GetXaxis()->SetTitle("p_{T}^{reco} (GeV)");
    h_relerr_old->GetXaxis()->SetTitleSize(0.07);
    h_relerr_old->GetXaxis()->SetTitleOffset(1.05);
    h_relerr_old->GetXaxis()->SetLabelSize(0.06);
    h_relerr_old->SetTitle("");
    h_relerr_old->Draw("P");
    h_relerr_new->Draw("P SAME");

    TLegend* leg = new TLegend(0.18, 0.74, 0.55, 0.93);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.055);
    leg->AddEntry(h_relerr_old, "default (uncorr. Divide)", "lp");
    leg->AddEntry(h_relerr_new, "bootstrap replica-wise", "lp");
    leg->Draw();

    c->Print(outpdf.c_str());

    std::cout << "\n=== R_CP  cent" << ic << " / cent3 ===" << std::endl;
    std::cout << "  bin  pT_center    rcp_old        rcp_new        ratio    relerr_old   relerr_new   new/old" << std::endl;
    for (int b = 1; b <= h_new->GetNbinsX(); ++b) {
      const double pt = h_new->GetBinCenter(b);
      const double co = h_old->GetBinContent(b);
      const double cn = h_new->GetBinContent(b);
      const double eo = h_old->GetBinError(b);
      const double en = h_new->GetBinError(b);
      if (co == 0 || cn == 0) continue;
      if (pt < 15 || pt > 70) continue;
      const double ro = std::abs(eo / co);
      const double rn = std::abs(en / cn);
      printf("  %3d  %8.2f  %12.4e  %12.4e   %6.4f   %8.4f   %8.4f   %6.3f\n",
             b, pt, co, cn, cn / co, ro, rn, (ro > 0 ? rn / ro : 0.0));
    }
  }

  c->Print(Form("%s]", outpdf.c_str()));   // close multi-page PDF
  std::cout << "\nSaved: " << outpdf << std::endl;
}
