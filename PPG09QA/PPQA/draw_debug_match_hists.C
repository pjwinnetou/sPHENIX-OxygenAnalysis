#include <iostream>
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

void draw_debug_match_hists()
{
  TFile* fin = TFile::Open("debug_match_hists.root", "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open debug_match_hists.root\n";
    return;
  }

  TH1D* h_absdeta_valid   = static_cast<TH1D*>(fin->Get("h_absdeta_valid"));
  TH1D* h_absdeta_invalid = static_cast<TH1D*>(fin->Get("h_absdeta_invalid"));
  TH1D* h_absdphi_valid   = static_cast<TH1D*>(fin->Get("h_absdphi_valid"));
  TH1D* h_absdphi_invalid = static_cast<TH1D*>(fin->Get("h_absdphi_invalid"));

  h_absdeta_valid->SetDirectory(nullptr);
  h_absdeta_invalid->SetDirectory(nullptr);
  h_absdphi_valid->SetDirectory(nullptr);
  h_absdphi_invalid->SetDirectory(nullptr);
  fin->Close();

  gStyle->SetOptStat(0);

  auto draw_overlay = [](TH1D* h_valid, TH1D* h_invalid, const char* outname) {
    TH1D* hv = static_cast<TH1D*>(h_valid->Clone(Form("hv_%s", outname)));
    TH1D* hi = static_cast<TH1D*>(h_invalid->Clone(Form("hi_%s", outname)));
    hv->SetDirectory(nullptr);
    hi->SetDirectory(nullptr);

    if (hv->Integral() > 0) hv->Scale(1.0 / hv->Integral());
    if (hi->Integral() > 0) hi->Scale(1.0 / hi->Integral());

    hv->SetLineColor(kBlue + 1); hv->SetLineWidth(2); hv->SetFillStyle(0);
    hi->SetLineColor(kRed  + 1); hi->SetLineWidth(2); hi->SetFillStyle(0);

    const double ymax = std::max(hv->GetMaximum(), hi->GetMaximum());
    hv->GetYaxis()->SetRangeUser(0, ymax * 1.3);
    hv->SetTitle("");

    TCanvas c(Form("c_%s", outname), "", 800, 700);
    c.SetLeftMargin(0.13);
    c.SetRightMargin(0.05);
    c.SetTicks(1,1);
    c.SetLogy();

    hv->GetXaxis()->SetRangeUser(0,2.5);
    hi->GetXaxis()->SetRangeUser(0,2.5);
    hv->SetMinimum(5e-05);
    hi->SetMinimum(5e-05);
    hv->Draw("HIST");
    hi->Draw("HIST SAME");

    TLegend *leg = new TLegend(0.30, 0.72, 0.62, 0.88);
    SetLegendStyle(leg);
    leg->AddEntry(hv, "Valid MBD v_{z}",   "l");
    leg->AddEntry(hi, "No reconstructed MBD v_{z}", "l");
    leg->Draw("same");
    
    double posx = 0.70;
    double posy = 0.82;
    double ydiff = 0.07;
    drawText("#it{#bf{sPHENIX}} Internal",posx,posy,1,20);
    drawText("p+p #sqrt{s} = 200 GeV",posx,posy-ydiff,1,20);
    drawText("|#eta| < 0.7",posx,posy-2*ydiff,1,18);

    c.SaveAs(Form("plots_debug_match/%s.pdf", outname));
  };

  draw_overlay(h_absdeta_valid, h_absdeta_invalid, "absdeta_match");
  draw_overlay(h_absdphi_valid, h_absdphi_invalid, "absdphi_match");

  // --- 2D: |dphi| vs reconstructed vz ---
  {
    TFile* f2d = TFile::Open("debug_match_hists.root", "READ");
    TH2D* h2 = static_cast<TH2D*>(f2d->Get("h2_dphi_vz"));
    h2->SetDirectory(nullptr);
    f2d->Close();

    TCanvas c2d("c2d_dphi_vz", "", 900, 700);
    c2d.SetLeftMargin(0.13);
    c2d.SetRightMargin(0.15);
    c2d.SetTicks(1, 1);
    c2d.SetLogz();

    gStyle->SetPalette(kBird);
    h2->SetTitle("");
    h2->SetMinimum(1e-6);
    h2->SetMaximum(h2->GetMaximum());
    h2->Draw("COLZ");

    double posx = 0.18, posy = 0.88, ydiff = 0.07;
    drawText("#it{#bf{sPHENIX}} Internal", posx, posy,           1, 20);
    drawText("p+p #sqrt{s} = 200 GeV",     posx, posy - ydiff,   1, 20);
    drawText("|#eta| < 0.7, valid MBD v_{z}", posx, posy - 2*ydiff, 1, 18);

    gSystem->mkdir("plots_debug_match", true);
    c2d.SaveAs("plots_debug_match/h2_dphi_vz.pdf");
  }

  // --- Purity comparison: DR-based vs dphi-only ---
  TFile* fin2 = TFile::Open("debug_match_hists.root", "READ");
  TH1D* h_purity_dr         = static_cast<TH1D*>(fin2->Get("h_purity_dr"));
  TH1D* h_purity_dphi       = static_cast<TH1D*>(fin2->Get("h_purity_dphi"));
  TH1D* h_purity_dphi_teta10= static_cast<TH1D*>(fin2->Get("h_purity_dphi_teta10"));
  h_purity_dr->SetDirectory(nullptr);
  h_purity_dphi->SetDirectory(nullptr);
  if (h_purity_dphi_teta10) h_purity_dphi_teta10->SetDirectory(nullptr);
  fin2->Close();

  {
    TH1D* hdr   = static_cast<TH1D*>(h_purity_dr->Clone("hdr_pur"));
    TH1D* hdphi = static_cast<TH1D*>(h_purity_dphi->Clone("hdphi_pur"));
    hdr->SetDirectory(nullptr);
    hdphi->SetDirectory(nullptr);

    hdr->SetLineColor(kBlue + 1);   hdr->SetLineWidth(2);   hdr->SetMarkerColor(kBlue + 1);   hdr->SetMarkerStyle(20);
    hdphi->SetLineColor(kRed  + 1); hdphi->SetLineWidth(2); hdphi->SetMarkerColor(kRed  + 1); hdphi->SetMarkerStyle(24);

    hdr->SetTitle("");
    hdr->GetYaxis()->SetRangeUser(0, 1.2);
    hdr->GetYaxis()->SetTitle("Purity");

    TCanvas c_pur("c_purity_compare", "", 800, 700);
    c_pur.SetLeftMargin(0.13);
    c_pur.SetRightMargin(0.05);
    c_pur.SetTicks(1, 1);

    hdr->GetXaxis()->SetTitle("reco calib. p_{T}^{jet} [GeV]");

    hdr->Draw("E1");
    hdphi->Draw("E1 SAME");

    TLegend* leg2 = new TLegend(0.18, 0.20, 0.60, 0.36);
    SetLegendStyle(leg2);
    leg2->AddEntry(hdr,   "|#Delta R| < 0.3 (Default)", "lp");
    leg2->AddEntry(hdphi, "|#Delta#phi| < 0.3",    "lp");
    leg2->Draw("same");

    double posx = 0.55, posy = 0.82, ydiff = 0.07;
    drawText("#it{#bf{sPHENIX}} Internal", posx, posy,           1, 20);
    drawText("p+p #sqrt{s} = 200 GeV",     posx, posy - ydiff,   1, 20);
    drawText("|#eta| < 0.7",               posx, posy - 2*ydiff, 1, 18);

    gSystem->mkdir("plots_debug_match", true);
    c_pur.SaveAs("plots_debug_match/purity_dr_vs_dphi.pdf");
  }

  // --- Purity: dphi-only, truth |eta|<0.7 vs truth |eta|<1.0 ---
  if (h_purity_dphi_teta10) {
    TH1D* h07 = static_cast<TH1D*>(h_purity_dphi->Clone("hdphi07_pur"));
    TH1D* h10 = static_cast<TH1D*>(h_purity_dphi_teta10->Clone("hdphi10_pur"));
    h07->SetDirectory(nullptr);
    h10->SetDirectory(nullptr);

    h07->SetLineColor(kBlue+1);  h07->SetLineWidth(2); h07->SetMarkerColor(kBlue+1);  h07->SetMarkerStyle(20);
    h10->SetLineColor(kRed+1);   h10->SetLineWidth(2); h10->SetMarkerColor(kRed+1);   h10->SetMarkerStyle(24);

    h07->SetTitle("");
    h07->GetYaxis()->SetRangeUser(0, 1.2);
    h07->GetYaxis()->SetTitle("Purity");

    TCanvas c_teta("c_purity_teta", "", 800, 700);
    c_teta.SetLeftMargin(0.13);
    c_teta.SetRightMargin(0.05);
    c_teta.SetTicks(1, 1);

    h07->GetXaxis()->SetTitle("reco calib. p_{T}^{jet} [GeV]");
    h07->Draw("E1");
    h10->Draw("E1 SAME");

    TLegend* leg3 = new TLegend(0.18, 0.20, 0.68, 0.36);
    SetLegendStyle(leg3);
    leg3->AddEntry(h07, "|#Delta#phi| < 0.3, truth |#eta| < 0.7", "lp");
    leg3->AddEntry(h10, "|#Delta#phi| < 0.3, truth |#eta| < 1.0", "lp");
    leg3->Draw("same");

    double posx = 0.55, posy = 0.82, ydiff = 0.07;
    drawText("#it{#bf{sPHENIX}} Internal", posx, posy,           1, 20);
    drawText("p+p #sqrt{s} = 200 GeV",     posx, posy - ydiff,   1, 20);
    drawText("reco |#eta| < 0.7",          posx, posy - 2*ydiff, 1, 18);

    c_teta.SaveAs("plots_debug_match/purity_dphi_teta_compare.pdf");
  }

  std::cout << "draw_debug_match_hists: done -> plots_debug_match/\n";
}
