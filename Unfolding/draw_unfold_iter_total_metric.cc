#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TParameter.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"

namespace
{
  const char* cent_text(const int isel)
  {
    return (isel == 0) ? "0-100%" : cent_str[isel - 1].c_str();
  }

  const char* selection_label(const int isel)
  {
    return (isel == 0) ? "all" : Form("cent%d", isel - 1);
  }

  void style_hist(TH1D* h, const int color, const int marker = 20)
  {
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(1.0);
    h->SetLineWidth(2);
  }

  TH1D* normalized_clone(TH1D* h, const char* newname, const double scale)
  {
    TH1D* out = static_cast<TH1D*>(h->Clone(newname));
    out->SetDirectory(nullptr);
    if (scale > 0.0) out->Scale(scale);
    for (int ib = 1; ib <= out->GetNbinsX(); ++ib) out->SetBinError(ib, 0.0);
    return out;
  }

  void draw_scalar_metrics(TH1D* h_iter, TH1D* h_data, TH1D* h_mc, TH1D* h_total,
                           const char* centlabel, const int best_iter, const char* outname)
  {
    TCanvas* c = new TCanvas(Form("c_%s", h_total->GetName()), "", 800, 650);
    c->SetTopMargin(0.08);
    c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.15);
    c->SetRightMargin(0.05);
    c->SetTicks(1, 1);

    style_hist(h_iter, kBlue + 1, 20);
    style_hist(h_data, kRed + 1, 24);
    style_hist(h_mc, kGreen + 2, 25);
    style_hist(h_total, kBlack, 21);

    const double ymax = std::max({h_iter->GetMaximum(), h_data->GetMaximum(),
                                  h_mc->GetMaximum(), h_total->GetMaximum()});
    h_total->SetTitle("");
    h_total->GetXaxis()->SetTitle("n_{iter}");
    h_total->GetYaxis()->SetTitle("#sqrt{#Sigma#sigma^{2}}");
    h_total->GetXaxis()->CenterTitle();
    h_total->GetYaxis()->CenterTitle();
    h_total->GetXaxis()->SetTitleSize(0.05);
    h_total->GetYaxis()->SetTitleSize(0.05);
    h_total->GetYaxis()->SetTitleOffset(1.35);
    h_total->GetYaxis()->SetRangeUser(0.0, std::max(1e-6, 1.35 * ymax));
    h_total->GetXaxis()->SetRangeUser(0.5, h_total->GetNbinsX() + 0.5);
    h_total->Draw("PL");
    h_iter->Draw("PL SAME");
    h_data->Draw("PL SAME");
    h_mc->Draw("PL SAME");

    TLegend* leg = new TLegend(0.28, 0.64, 0.55, 0.84);
    SetLegendStyle(leg);
    leg->SetTextSize(0.034);
    leg->AddEntry(h_total, "#sigma_{tot}", "lep");
    leg->AddEntry(h_iter, "#delta_{iter}", "lep");
    leg->AddEntry(h_data, "#sigma_{data}", "lep");
    leg->AddEntry(h_mc, "#sigma_{MC}", "lep");
    leg->Draw();

    double xpos = 0.65, ypos = 0.87;
    double ydiff = 0.06;
    drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 24);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", xpos, ypos - ydiff, 1, 22);
    drawText(centlabel, xpos, ypos - 2*ydiff, 1, 18);
    drawText(Form("N_{iter}^{best} = %d", best_iter), xpos, ypos - 3*ydiff, 1, 18);

    c->SaveAs(outname);
    delete c;
  }
}

void draw_unfold_iter_total_metric(const char* root_file,
                                   const char* plot_dir)
{
  TFile* f = TFile::Open(root_file, "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "Failed to open " << root_file << std::endl;
    return;
  }

  gSystem->mkdir(plot_dir, true);

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int isel = 0; isel <= nCentBins; ++isel) {
      const char* slabel = selection_label(isel);

      TH1D* h_iter = static_cast<TH1D*>(f->Get(Form("h_iter_variation_scalar_%s_%s", slabel, rs)));
      TH1D* h_data = static_cast<TH1D*>(f->Get(Form("h_data_stat_scalar_%s_%s", slabel, rs)));
      TH1D* h_mc = static_cast<TH1D*>(f->Get(Form("h_mc_stat_scalar_%s_%s", slabel, rs)));
      TH1D* h_total = static_cast<TH1D*>(f->Get(Form("h_total_metric_scalar_%s_%s", slabel, rs)));
      auto* pfirst = static_cast<TParameter<int>*>(f->Get(Form("active_first_bin_%s_%s", slabel, rs)));
      auto* plast = static_cast<TParameter<int>*>(f->Get(Form("active_last_bin_%s_%s", slabel, rs)));
      auto* pbest = static_cast<TParameter<int>*>(f->Get(Form("selected_iter_total_metric_%s_%s", slabel, rs)));

      if (!h_iter || !h_data || !h_mc || !h_total || !pfirst || !plast || !pbest) {
        std::cerr << "Missing objects for " << slabel << " " << rs << " in " << root_file << std::endl;
        continue;
      }

      const int first_bin = pfirst->GetVal();
      const int last_bin = plast->GetVal();
      const int nbins = std::max(1, last_bin - first_bin + 1);
      const double scale = 1.0 / std::sqrt(static_cast<double>(nbins));

      TH1D* h_iter_norm = normalized_clone(h_iter, Form("%s_norm", h_iter->GetName()), scale);
      TH1D* h_data_norm = normalized_clone(h_data, Form("%s_norm", h_data->GetName()), scale);
      TH1D* h_mc_norm = normalized_clone(h_mc, Form("%s_norm", h_mc->GetName()), scale);
      TH1D* h_total_norm = normalized_clone(h_total, Form("%s_norm", h_total->GetName()), scale);

      draw_scalar_metrics(h_iter_norm, h_data_norm, h_mc_norm, h_total_norm,
                          cent_text(isel), pbest->GetVal(),
                          Form("%s/c_total_metric_%s_%s.pdf", plot_dir, slabel, rs));

      delete h_iter_norm;
      delete h_data_norm;
      delete h_mc_norm;
      delete h_total_norm;
    }
  }

  f->Close();
}

void draw_unfold_iter_total_metric()
{
  draw_unfold_iter_total_metric("itertotal_dijet0_ptrecoweight0_fullrange.root",
                                "plots_unfolding_itertotal_dijet0_ptrecoweight0/fullrange");
  draw_unfold_iter_total_metric("itertotal_dijet0_ptrecoweight0_bin4to9.root",
                                "plots_unfolding_itertotal_dijet0_ptrecoweight0/bin4to9");
}
