#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"

namespace
{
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

  void draw_fit(TH1D* hnom, TH1D* hshift, TF1* fnom, TF1* fshift, const char* var)
  {
    const std::string plot_dir = Form("plots_prior_coherent_%s_pp", var);
    gSystem->mkdir(plot_dir.c_str(), true);

    TCanvas* c = new TCanvas(Form("c_prior_coherent_%s_pp", var), "", 800, 600);
    c->SetTicks(1, 1);

    hshift->SetTitle("");
    hshift->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hshift->GetYaxis()->SetTitle("Prior weight");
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

    TLegend* leg = new TLegend(0.55, 0.68, 0.88, 0.88);
    SetLegendStyle(leg);
    leg->AddEntry(hnom, "Nominal points", "lep");
    leg->AddEntry(hshift, Form("Coherent %s points", var), "lep");
    if (fnom) leg->AddEntry(fnom, "Nominal fit", "l");
    if (fshift) leg->AddEntry(fshift, "Refit", "l");
    leg->Draw();

    c->SaveAs(Form("%s/c_prior_weight_pp.pdf", plot_dir.c_str()));
    delete c;
  }
}

void derive_prior_weights_coherent_pp(const char* var = "up")
{
  const std::string svar = var ? var : "";
  if (svar != "up" && svar != "down") {
    std::cerr << "derive_prior_weights_coherent_pp: var must be up or down" << std::endl;
    return;
  }

  const double sign = (svar == "down") ? -1.0 : +1.0;
  TFile* fin = TFile::Open("../../Unfolding/baseline_prior_pp.root", "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "derive_prior_weights_coherent_pp: missing nominal pp prior file" << std::endl;
    return;
  }

  TH1D* hnom = static_cast<TH1D*>(fin->Get("h_prior_weight"));
  TF1* fnom_in = static_cast<TF1*>(fin->Get("f_prior_weight_pp_sigmoid"));
  if (!hnom || !fnom_in) {
    std::cerr << "derive_prior_weights_coherent_pp: missing nominal prior inputs" << std::endl;
    fin->Close();
    return;
  }

  TH1D* hshift = shifted_hist(hnom, "h_prior_weight", sign);
  TF1* fshift = static_cast<TF1*>(fnom_in->Clone("f_prior_weight_pp_sigmoid"));
  fshift->SetRange(10.0, 80.0);
  hshift->Fit(fshift, "QR0");

  TFile* fout = TFile::Open(Form("baseline_prior_weights_coherent_%s_pp.root", var), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "derive_prior_weights_coherent_pp: cannot create output" << std::endl;
    fin->Close();
    return;
  }
  hshift->Write();
  fshift->Write();
  fout->Close();

  TF1* fnom = static_cast<TF1*>(fnom_in->Clone("f_nominal_draw_pp"));
  draw_fit(hnom, hshift, fnom, fshift, var);
  fin->Close();

  std::cout << "Wrote baseline_prior_weights_coherent_" << var << "_pp.root" << std::endl;
}
