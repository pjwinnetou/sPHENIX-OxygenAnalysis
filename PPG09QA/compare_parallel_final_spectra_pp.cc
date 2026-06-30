#include <cmath>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"

void compare_parallel_final_spectra_pp(const char* before_file = "parallel_compare_backup/final_spectra_pp_pp_ptrecoweight0.root",
                                       const char* after_file = "final_spectra_pp_pp_ptrecoweight0.root",
                                       const char* out_pdf = "c_compare_parallel_final_spectra_pp_ptrecoweight0.pdf")
{
  gStyle->SetOptStat(0);

  TFile* fbefore = TFile::Open(before_file, "READ");
  TFile* fafter = TFile::Open(after_file, "READ");
  if (!fbefore || fbefore->IsZombie() || !fafter || fafter->IsZombie()) {
    std::cerr << "Failed to open comparison inputs" << std::endl;
    return;
  }

  TH1D* h_before_in = static_cast<TH1D*>(fbefore->Get("h_cross_section_pp_all"));
  TH1D* h_after_in = static_cast<TH1D*>(fafter->Get("h_cross_section_pp_all"));
  if (!h_before_in || !h_after_in) {
    std::cerr << "Missing h_cross_section_pp_all in one comparison file" << std::endl;
    return;
  }

  TH1D* h_before = static_cast<TH1D*>(h_before_in->Clone("h_cross_section_before"));
  TH1D* h_after = static_cast<TH1D*>(h_after_in->Clone("h_cross_section_after"));
  h_before->SetDirectory(nullptr);
  h_after->SetDirectory(nullptr);

  if (h_before->GetNbinsX() != h_after->GetNbinsX()) {
    std::cerr << "Histogram binning mismatch" << std::endl;
    return;
  }

  double max_abs_diff = 0.0;
  double max_rel_diff = 0.0;
  bool identical = true;

  for (int ib = 1; ib <= h_before->GetNbinsX(); ++ib) {
    const double a = h_before->GetBinContent(ib);
    const double b = h_after->GetBinContent(ib);
    const double abs_diff = std::abs(a - b);
    const double rel_diff = (a != 0.0) ? abs_diff / std::abs(a) : abs_diff;
    if (abs_diff > max_abs_diff) max_abs_diff = abs_diff;
    if (rel_diff > max_rel_diff) max_rel_diff = rel_diff;
    if (a != b || h_before->GetBinError(ib) != h_after->GetBinError(ib)) {
      identical = false;
      std::cout << "Bin " << ib
                << " center=" << h_before->GetBinCenter(ib)
                << " before=" << a
                << " after=" << b
                << " err_before=" << h_before->GetBinError(ib)
                << " err_after=" << h_after->GetBinError(ib)
                << std::endl;
    }
  }

  std::cout << "Exact identical bins: " << (identical ? "yes" : "no") << std::endl;
  std::cout << "Max absolute diff: " << max_abs_diff << std::endl;
  std::cout << "Max relative diff: " << max_rel_diff << std::endl;

  TH1D* h_ratio = static_cast<TH1D*>(h_after->Clone("h_ratio_after_before"));
  h_ratio->SetDirectory(nullptr);
  h_ratio->Divide(h_before);

  h_before->SetLineColor(kBlack);
  h_before->SetMarkerColor(kBlack);
  h_before->SetMarkerStyle(kOpenCircle);
  h_before->SetLineWidth(2);

  h_after->SetLineColor(kRed + 1);
  h_after->SetMarkerColor(kRed + 1);
  h_after->SetMarkerStyle(kFullCircle);
  h_after->SetLineWidth(2);

  TCanvas* c = new TCanvas("c_compare_parallel_final_pp", "", 800, 820);
  TPad* pad1 = new TPad("pad1_parallel_final_pp", "", 0.0, 0.33, 1.0, 1.0);
  TPad* pad2 = new TPad("pad2_parallel_final_pp", "", 0.0, 0.0, 1.0, 0.33);
  pad1->SetTopMargin(0.08);
  pad1->SetBottomMargin(0.0);
  pad1->SetLeftMargin(0.14);
  pad1->SetRightMargin(0.04);
  pad1->SetTicks(1, 1);
  pad1->SetLogy();
  pad2->SetTopMargin(0.0);
  pad2->SetBottomMargin(0.30);
  pad2->SetLeftMargin(0.14);
  pad2->SetRightMargin(0.04);
  pad2->SetTicks(1, 1);
  pad2->SetGridy();
  c->cd();
  pad1->Draw();
  pad2->Draw();

  pad1->cd();
  h_before->GetXaxis()->SetLabelSize(0.0);
  h_before->GetXaxis()->SetTitleSize(0.0);
  h_before->GetYaxis()->SetTitle("d^{2}#sigma/dp_{T}d#eta [pb/GeV]");
  h_before->GetYaxis()->CenterTitle();
  h_before->GetYaxis()->SetTitleSize(0.05);
  h_before->GetYaxis()->SetLabelSize(0.045);
  h_before->GetYaxis()->SetTitleOffset(1.3);
  h_before->SetMinimum(1e-9);
  h_before->SetMaximum(std::max(h_before->GetMaximum(), h_after->GetMaximum()) * 5.0);
  h_before->Draw("EP");
  h_after->Draw("EP SAME");

  TLegend* leg = new TLegend(0.56, 0.72, 0.93, 0.87);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.03);
  leg->AddEntry(h_before, "Before parallel", "lep");
  leg->AddEntry(h_after, "After parallel", "lep");
  leg->Draw();

  pad2->cd();
  TH1D* h_frame = static_cast<TH1D*>(h_ratio->Clone("h_ratio_frame"));
  h_frame->Reset();
  h_frame->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  h_frame->GetYaxis()->SetTitle("After/Before");
  h_frame->GetXaxis()->CenterTitle();
  h_frame->GetYaxis()->CenterTitle();
  h_frame->GetYaxis()->SetRangeUser(0.995, 1.005);
  h_frame->GetYaxis()->SetNdivisions(505);
  h_frame->GetXaxis()->SetTitleSize(0.10);
  h_frame->GetYaxis()->SetTitleSize(0.10);
  h_frame->GetXaxis()->SetLabelSize(0.09);
  h_frame->GetYaxis()->SetLabelSize(0.08);
  h_frame->GetXaxis()->SetTitleOffset(1.15);
  h_frame->GetYaxis()->SetTitleOffset(0.60);
  h_frame->Draw();

  h_ratio->SetLineColor(kBlue + 1);
  h_ratio->SetMarkerColor(kBlue + 1);
  h_ratio->SetMarkerStyle(kFullCircle);
  h_ratio->SetLineWidth(2);
  h_ratio->Draw("EP SAME");

  TLine* line = new TLine(h_ratio->GetXaxis()->GetXmin(), 1.0,
                          h_ratio->GetXaxis()->GetXmax(), 1.0);
  line->SetLineStyle(2);
  line->Draw();

  c->SaveAs(out_pdf);
}
