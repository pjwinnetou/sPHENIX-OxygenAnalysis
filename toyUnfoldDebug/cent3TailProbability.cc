#include <algorithm>
#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLine.h"
#include "TLatex.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TSystem.h"

namespace
{
  void draw_marked(TH1D* h, const double observed, const char* xtitle, const char* outname)
  {
    TCanvas* c = new TCanvas(Form("c_%s", h->GetName()), "", 800, 650);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetBottomMargin(0.12);
    h->SetTitle("");
    h->GetXaxis()->SetTitle(xtitle);
    h->GetYaxis()->SetTitle("Pseudo-experiments");
    h->GetXaxis()->CenterTitle();
    h->GetYaxis()->CenterTitle();
    h->SetLineColor(kBlue + 1);
    h->SetLineWidth(2);
    h->Draw("HIST");
    TLine* line = new TLine(observed, 0.0, observed, 0.9 * h->GetMaximum());
    line->SetLineColor(kRed + 1);
    line->SetLineWidth(3);
    line->Draw("SAME");
    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(0.035);
    latex.DrawLatex(0.58, 0.84, Form("observed = %.3g", observed));
    c->SaveAs(outname);
    delete line;
    delete c;
  }

  void draw_marked2(TH2D* h, const double observed_x, const double observed_y, const char* outname)
  {
    TCanvas* c = new TCanvas(Form("c_%s", h->GetName()), "", 800, 700);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetBottomMargin(0.12);
    c->SetRightMargin(0.16);
    h->SetTitle("");
    h->GetXaxis()->SetTitle("Reco bin 6 count [43,51]");
    h->GetYaxis()->SetTitle("Reco bin 7 count [51,60]");
    h->GetXaxis()->CenterTitle();
    h->GetYaxis()->CenterTitle();
    h->Draw("COLZ");
    TLine* lx = new TLine(observed_x, h->GetYaxis()->GetXmin(), observed_x, h->GetYaxis()->GetXmax());
    TLine* ly = new TLine(h->GetXaxis()->GetXmin(), observed_y, h->GetXaxis()->GetXmax(), observed_y);
    lx->SetLineColor(kRed + 1);
    ly->SetLineColor(kRed + 1);
    lx->SetLineWidth(2);
    ly->SetLineWidth(2);
    lx->Draw("SAME");
    ly->Draw("SAME");
    c->SaveAs(outname);
    delete lx;
    delete ly;
    delete c;
  }
}

void cent3TailProbability(const int n_pseudo = 1000000,
                          const int seed = 24680)
{
  gStyle->SetOptStat(0);
  const char* outdir = "plots/cent3_tail_probability";
  gSystem->mkdir("plots", true);
  gSystem->mkdir(outdir, true);

  TFile* fun = TFile::Open("../Unfolding/unfolding_output_dijet0_ptrecoweight0.root", "READ");
  TFile* fdata = TFile::Open("../HistMaker/inputdatarecohist_jet_isMB0_dijet0.root", "READ");
  if (!fun || fun->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "Failed to open inputs" << std::endl;
    return;
  }

  TH1D* h_data = static_cast<TH1D*>(fdata->Get("h_sub_jet_pt_calib_cent_3"));
  TH1D* h_reco_mc = static_cast<TH1D*>(fun->Get("h_reco_total_cent3_nominal"));
  if (!h_data || !h_reco_mc) {
    std::cerr << "Missing Cent3 reco inputs" << std::endl;
    return;
  }

  const double scale = h_data->Integral(1, 5) / h_reco_mc->Integral(1, 5);
  const double mu6 = scale * h_reco_mc->GetBinContent(6);
  const double mu7 = scale * h_reco_mc->GetBinContent(7);
  const double obs6 = h_data->GetBinContent(6);
  const double obs7 = h_data->GetBinContent(7);
  const double obs_ratio = obs7 / obs6;

  TH1D* h_b6 = new TH1D("h_pseudo_b6", ";Reco bin 6 count [43,51];Pseudo-experiments", 120, 0, 120);
  TH1D* h_b7 = new TH1D("h_pseudo_b7", ";Reco bin 7 count [51,60];Pseudo-experiments", 60, 0, 60);
  TH1D* h_ratio = new TH1D("h_pseudo_b7_over_b6", ";Reco bin 7 / bin 6;Pseudo-experiments", 120, 0, 0.8);
  TH2D* h_b7_b6 = new TH2D("h_pseudo_b7_vs_b6", ";Reco bin 6 count [43,51];Reco bin 7 count [51,60]",
                           120, 0, 120, 60, 0, 60);

  TRandom3 rng(seed);
  int n_b6_low = 0;
  int n_b7_high = 0;
  int n_both = 0;
  int n_ratio_high = 0;
  int n_ratio_high_b7_high = 0;

  for (int i = 0; i < n_pseudo; ++i) {
    const double b6 = rng.PoissonD(mu6);
    const double b7 = rng.PoissonD(mu7);
    const double ratio = b7 / std::max(1.0, b6);
    h_b6->Fill(b6);
    h_b7->Fill(b7);
    h_ratio->Fill(ratio);
    h_b7_b6->Fill(b6, b7);
    if (b6 <= obs6) ++n_b6_low;
    if (b7 >= obs7) ++n_b7_high;
    if (b6 <= obs6 && b7 >= obs7) ++n_both;
    if (ratio >= obs_ratio) ++n_ratio_high;
    if (ratio >= obs_ratio && b7 >= obs7) ++n_ratio_high_b7_high;
  }

  std::cout << "Cent3 smooth-MC expectation after scaling bins 1-5:" << std::endl;
  std::cout << "  mu6 [43,51] = " << mu6 << " observed = " << obs6 << std::endl;
  std::cout << "  mu7 [51,60] = " << mu7 << " observed = " << obs7 << std::endl;
  std::cout << "  expected b7/b6 = " << mu7 / mu6 << " observed = " << obs_ratio << std::endl;
  std::cout << "Pseudo probabilities from " << n_pseudo << " toys:" << std::endl;
  std::cout << "  P(b6 <= observed) = " << static_cast<double>(n_b6_low) / n_pseudo << std::endl;
  std::cout << "  P(b7 >= observed) = " << static_cast<double>(n_b7_high) / n_pseudo << std::endl;
  std::cout << "  P(b6 <= observed && b7 >= observed) = " << static_cast<double>(n_both) / n_pseudo << std::endl;
  std::cout << "  P(b7/b6 >= observed ratio) = " << static_cast<double>(n_ratio_high) / n_pseudo << std::endl;
  std::cout << "  P(b7/b6 >= observed ratio && b7 >= observed) = " << static_cast<double>(n_ratio_high_b7_high) / n_pseudo << std::endl;

  draw_marked(h_b6, obs6, "Reco bin 6 count [43,51]", Form("%s/b6_count_probability.pdf", outdir));
  draw_marked(h_b7, obs7, "Reco bin 7 count [51,60]", Form("%s/b7_count_probability.pdf", outdir));
  draw_marked(h_ratio, obs_ratio, "Reco bin 7 / bin 6", Form("%s/b7_over_b6_probability.pdf", outdir));
  draw_marked2(h_b7_b6, obs6, obs7, Form("%s/b7_vs_b6_probability.pdf", outdir));

  TFile* fout = TFile::Open("cent3TailProbability.root", "RECREATE");
  h_b6->Write();
  h_b7->Write();
  h_ratio->Write();
  h_b7_b6->Write();
  fout->Close();

  delete h_b6;
  delete h_b7;
  delete h_ratio;
  delete h_b7_b6;
  fun->Close();
  fdata->Close();
}
