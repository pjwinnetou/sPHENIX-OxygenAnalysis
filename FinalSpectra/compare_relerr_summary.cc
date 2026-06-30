#include <cmath>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TPad.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"

namespace
{
  TH1D* make_relerr(const TH1D* h, const char* name)
  {
    TH1D* hr = (TH1D*) h->Clone(name);
    hr->SetDirectory(nullptr);
    hr->Reset("ICES");
    for (int b = 1; b <= h->GetNbinsX(); ++b) {
      const double c = h->GetBinContent(b);
      const double e = h->GetBinError(b);
      hr->SetBinContent(b, (c != 0.0) ? std::abs(e / c) : 0.0);
      hr->SetBinError(b, 0.0);
    }
    return hr;
  }

  void style_relerr(TH1D* h, int col, int marker, double msize = 1.2)
  {
    h->SetMarkerColor(col);
    h->SetLineColor(col);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(msize);
    h->SetLineWidth(2);
  }

  double max_abs_diff_content(const TH1D* a, const TH1D* b)
  {
    double m = 0.0;
    for (int i = 1; i <= a->GetNbinsX(); ++i) {
      const double va = a->GetBinContent(i);
      const double vb = b->GetBinContent(i);
      if (va == 0.0 && vb == 0.0) continue;
      const double denom = std::max(std::abs(va), std::abs(vb));
      if (denom == 0.0) continue;
      const double rel = std::abs(va - vb) / denom;
      if (rel > m) m = rel;
    }
    return m;
  }

  void draw_relerr_pad(TPad* pad, TH1D* h_old, TH1D* h_new, const char* cent_title,
                       double xmin, double xmax)
  {
    pad->cd();
    pad->SetLeftMargin(0.16);
    pad->SetRightMargin(0.05);
    pad->SetBottomMargin(0.16);
    pad->SetTopMargin(0.09);

    const double ymax = std::max(h_old->GetMaximum(), h_new->GetMaximum());
    h_old->GetXaxis()->SetRangeUser(xmin, xmax);
    h_old->GetYaxis()->SetRangeUser(0.0, ymax * 1.45);
    h_old->GetYaxis()->SetTitle("relative stat error");
    h_old->GetYaxis()->SetTitleSize(0.065);
    h_old->GetYaxis()->SetTitleOffset(1.10);
    h_old->GetYaxis()->SetLabelSize(0.055);
    h_old->GetXaxis()->SetTitle("p_{T} (GeV)");
    h_old->GetXaxis()->SetTitleSize(0.065);
    h_old->GetXaxis()->SetTitleOffset(1.05);
    h_old->GetXaxis()->SetLabelSize(0.055);
    h_old->SetTitle("");

    h_old->Draw("P");
    h_new->Draw("P SAME");

    TLatex tex; tex.SetNDC(); tex.SetTextSize(0.075);
    tex.DrawLatex(0.20, 0.84, cent_title);

    TLegend* leg = new TLegend(0.20, 0.66, 0.62, 0.80);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.055);
    leg->AddEntry(h_old, "default (RooUnfold cov.)", "lp");
    leg->AddEntry(h_new, "bootstrap RMS (1000 rep.)", "lp");
    leg->Draw();
  }
}

void compare_relerr_summary(const char* tag = "dijet0_ptrecoweight0")
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string f_new_name = Form("final_spectra_OO_%s.root", tag);
  const std::string f_old_name = Form("final_spectra_OO_%s_back_default.root", tag);
  TFile* f_new = TFile::Open(f_new_name.c_str(), "READ");
  TFile* f_old = TFile::Open(f_old_name.c_str(), "READ");
  if (!f_new || f_new->IsZombie() || !f_old || f_old->IsZombie()) {
    std::cerr << "Failed to open inputs" << std::endl;
    return;
  }

  const int nCent = 4;
  const char* cent_title[nCent + 1] = {"all (MB)", "0-20%", "20-40%", "40-60%", "60-80%"};
  const char* cent_suffix[nCent + 1] = {"", "_cent0", "_cent1", "_cent2", "_cent3"};

  const std::string outpdf = Form("c_relerr_summary_%s.pdf", tag);

  // ===== Page 1: spectra relerr grid (3 x 2) =====
  TCanvas* c1 = new TCanvas("c1_relerr_spec", "", 1500, 900);
  c1->Divide(3, 2, 0.01, 0.03);

  std::cout << "\n=== Exact-equality check on NOMINAL CENTRAL VALUES (cross sections) ===" << std::endl;
  std::cout << "  selection           max |new-old| / max(|new|,|old|)" << std::endl;
  for (int isel = 0; isel <= nCent; ++isel) {
    const std::string hname = Form("h_cross_section%s", cent_suffix[isel]);
    TH1D* h_new = (TH1D*) f_new->Get(hname.c_str());
    TH1D* h_old = (TH1D*) f_old->Get(hname.c_str());
    if (!h_new || !h_old) continue;

    const double maxd = max_abs_diff_content(h_new, h_old);
    printf("  %-18s  %.3e\n", cent_title[isel], maxd);

    TH1D* h_relerr_old = make_relerr(h_old, Form("h_relerr_old%s", cent_suffix[isel]));
    TH1D* h_relerr_new = make_relerr(h_new, Form("h_relerr_new%s", cent_suffix[isel]));
    style_relerr(h_relerr_old, kRed + 1, 20);    // circle
    style_relerr(h_relerr_new, kBlue + 1, 21);   // square

    draw_relerr_pad((TPad*) c1->cd(isel + 1), h_relerr_old, h_relerr_new,
                    cent_title[isel], 15, 70);
  }
  // Pad 6 left blank intentionally
  c1->cd(6);
  TLatex texg; texg.SetNDC(); texg.SetTextSize(0.06);
  texg.DrawLatex(0.10, 0.85, Form("tag: %s", tag));
  texg.SetTextSize(0.05);
  texg.DrawLatex(0.10, 0.75, "spectra: per-centrality OO cross section");
  texg.DrawLatex(0.10, 0.68, "default = RooUnfoldBayes covariance");
  texg.DrawLatex(0.10, 0.61, "bootstrap = RMS over 1000 unfolded replicas");

  c1->Print((outpdf + "(").c_str());

  // ===== Page 2: R_CP relerr (3 pads in one row) =====
  TCanvas* c2 = new TCanvas("c2_relerr_rcp", "", 1500, 500);
  c2->Divide(3, 1, 0.01, 0.03);

  std::cout << "\n=== Exact-equality check on R_CP NOMINAL VALUES ===" << std::endl;
  std::cout << "  ratio                max |new-old| / max(|new|,|old|)" << std::endl;
  for (int ic = 0; ic < nCent - 1; ++ic) {
    const std::string hname = Form("h_rcp_%d", ic);
    TH1D* h_new = (TH1D*) f_new->Get(hname.c_str());
    TH1D* h_old = (TH1D*) f_old->Get(hname.c_str());
    if (!h_new || !h_old) continue;

    const double maxd = max_abs_diff_content(h_new, h_old);
    printf("  cent%d / cent3        %.3e\n", ic, maxd);

    TH1D* h_relerr_old = make_relerr(h_old, Form("h_rcp_relerr_old_%d", ic));
    TH1D* h_relerr_new = make_relerr(h_new, Form("h_rcp_relerr_new_%d", ic));
    style_relerr(h_relerr_old, kRed + 1, 20);
    style_relerr(h_relerr_new, kBlue + 1, 21);

    const std::string ptitle = Form("R_{CP}: cent%d / cent3", ic);
    draw_relerr_pad((TPad*) c2->cd(ic + 1), h_relerr_old, h_relerr_new,
                    ptitle.c_str(), 15, 70);
  }
  c2->Print((outpdf + ")").c_str());

  std::cout << "\nSaved: " << outpdf << std::endl;
}
