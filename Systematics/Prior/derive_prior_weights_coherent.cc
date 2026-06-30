#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace
{
  const char* labels[5] = {"all", "cent0", "cent1", "cent2", "cent3"};
  const char* cent_labels[5] = {"0-100%", "0-20%", "20-40%", "40-60%", "60-80%"};
  constexpr const char* kFormSigmoid5 = "([0] + [1]/(1.+exp((x-[2])/[3]))) * (1. + [4]*x)";

  TF1* fetch_nominal_fit(TFile* f, const char* label)
  {
    const char* candidates[] = {"sigmoid", "lin_gauss", "poly2_gaus", "pol3", "pol4"};
    for (const char* sfx : candidates) {
      TF1* fn = static_cast<TF1*>(f->Get(Form("f_prior_weight_%s_%s", label, sfx)));
      if (fn) return fn;
    }
    return nullptr;
  }

  TH1D* shifted_hist(TH1D* h, const char* name, const double sign)
  {
    TH1D* out = static_cast<TH1D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    for (int ib = 1; ib <= out->GetNbinsX(); ++ib) {
      const double y = h->GetBinContent(ib);
      const double e = h->GetBinError(ib);
      out->SetBinContent(ib, std::max(1e-6, y + sign * e));
      out->SetBinError(ib, e);
    }
    return out;
  }

  void draw_fit(TH1D* hnom, TH1D* hshift, TF1* fnom, TF1* fshift,
                const char* var, const char* label, const int dijet_num)
  {
    gSystem->mkdir(Form("plots_prior_coherent_%s_dijet%d_ptrecoweight0", var, dijet_num), true);
    TCanvas* c = new TCanvas(Form("c_prior_coherent_%s_%s_dijet%d", var, label, dijet_num), "", 800, 600);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.04);
    c->SetTopMargin(0.06);
    c->SetBottomMargin(0.13);

    hshift->SetTitle("");
    hshift->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hshift->GetYaxis()->SetTitle("Prior weight");
    hshift->GetXaxis()->CenterTitle();
    hshift->GetYaxis()->CenterTitle();
    hshift->GetYaxis()->SetTitleOffset(1.15);
    hshift->SetMarkerColor(kRed + 1);
    hshift->SetLineColor(kRed + 1);
    hshift->SetMarkerStyle(24);
    hshift->SetMinimum(std::max(0.0, 0.75 * std::min(hnom->GetMinimum(), hshift->GetMinimum())));
    hshift->SetMaximum(1.30 * std::max(hnom->GetMaximum(), hshift->GetMaximum()));
    hshift->Draw("E");

    hnom->SetMarkerColor(kBlack);
    hnom->SetLineColor(kBlack);
    hnom->SetMarkerStyle(20);
    hnom->Draw("E SAME");

    if (fnom) {
      fnom->SetLineColor(kBlack);
      fnom->SetLineStyle(2);
      fnom->Draw("SAME");
    }
    if (fshift) {
      fshift->SetLineColor(kBlue + 1);
      fshift->SetLineWidth(2);
      fshift->Draw("SAME");
    }

    TLegend* leg = new TLegend(0.18, 0.70, 0.51, 0.89);
    SetLegendStyle(leg);
    leg->SetTextSize(0.032);
    leg->AddEntry(hnom, "Nominal points", "lep");
    leg->AddEntry(hshift, Form("Coherent %s points", var), "lep");
    if (fnom) leg->AddEntry(fnom, "Nominal fit", "l");
    if (fshift) leg->AddEntry(fshift, "Refit", "l");
    leg->Draw();

    int isel = 0;
    for (; isel < 5; ++isel) {
      if (std::string(label) == labels[isel]) break;
    }
    drawText("#bf{#it{sPHENIX}} Internal",       0.71, 0.87, kBlack, 20);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", 0.71, 0.82, kBlack, 17);
    drawText(isel < 5 ? cent_labels[isel] : label, 0.71, 0.77, kBlack, 16);
    drawText(dijet_num == 0 ? "No dijet cut" : "Dijet cut", 0.71, 0.72, kBlack, 16);

    c->SaveAs(Form("plots_prior_coherent_%s_dijet%d_ptrecoweight0/c_prior_weight_%s.pdf",
                   var, dijet_num, label));
    c->SaveAs(Form("plots_prior_coherent_%s_dijet%d_ptrecoweight0/c_prior_weight_%s_%s_dijet%d_ptrecoweight0.pdf",
                   var, dijet_num, var, label, dijet_num));
    delete c;
  }
}

void derive_prior_weights_coherent(const char* var = "up", bool applyDijetCut = false)
{
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  gStyle->SetOptTitle(0);

  const std::string svar = var ? var : "";
  if (svar != "up" && svar != "down") {
    std::cerr << "derive_prior_weights_coherent: var must be up or down" << std::endl;
    return;
  }

  const double sign = (svar == "down") ? -1.0 : +1.0;
  const int dijet_num = applyDijetCut ? 1 : 0;

  TFile* fin = TFile::Open(
      Form("../../Unfolding/baseline_prior_weights_dijet%d_ptrecoweight0.root", dijet_num), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "derive_prior_weights_coherent: missing nominal prior file for dijet"
              << dijet_num << std::endl;
    return;
  }

  TFile* fout = TFile::Open(
      Form("baseline_prior_weights_coherent_%s_dijet%d_ptrecoweight0.root", var, dijet_num), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "derive_prior_weights_coherent: cannot create coherent prior output" << std::endl;
    fin->Close();
    return;
  }

  for (int isel = 0; isel < 5; ++isel) {
    TH1D* hnom = static_cast<TH1D*>(fin->Get(Form("h_prior_weight_%s", labels[isel])));
    TF1* fnom_in = fetch_nominal_fit(fin, labels[isel]);
    if (!hnom || !fnom_in) {
      std::cerr << "derive_prior_weights_coherent: missing nominal prior inputs for "
                << labels[isel] << std::endl;
      continue;
    }

    TH1D* hshift = shifted_hist(hnom, Form("h_prior_weight_%s", labels[isel]), sign);

    const bool use_cent3_down_sigmoid = (sign < 0.0 && isel == 4);
    const char* fit_suffix = use_cent3_down_sigmoid ? "sigmoid" : (isel == 4 ? "lin_gauss" : "sigmoid");
    TF1* fshift = nullptr;
    if (use_cent3_down_sigmoid) {
      fshift = new TF1(Form("f_prior_weight_%s_%s", labels[isel], fit_suffix), kFormSigmoid5, 10.0, 80.0);
      fshift->SetParameters(0.45, 0.48, 34.0, 6.5, 0.006);
      fshift->SetParLimits(0, 0.20, 1.20);
      fshift->SetParLimits(1, 0.00, 2.00);
      fshift->SetParLimits(2, 20.0, 70.0);
      fshift->SetParLimits(3, 1.0, 30.0);
      fshift->SetParLimits(4, -0.01, 0.01);
    } else {
      fshift = static_cast<TF1*>(fnom_in->Clone(Form("f_prior_weight_%s_%s", labels[isel], fit_suffix)));
    }
    fshift->SetRange(10.0, 80.0);
    hshift->Fit(fshift, "QR0");

    TF1* fnom = static_cast<TF1*>(fnom_in->Clone(Form("f_nominal_draw_%s", labels[isel])));
    draw_fit(hnom, hshift, fnom, fshift, var, labels[isel], dijet_num);

    fout->cd();
    hshift->Write();
    fshift->Write();
  }

  fout->Close();
  fin->Close();

  std::cout << "Wrote baseline_prior_weights_coherent_" << var
            << "_dijet" << dijet_num << "_ptrecoweight0.root" << std::endl;
}
