// quantify_correlations.cc
//
// Diagnose how much num/den correlation is realized for each systematic source.
// Per pT bin, per centrality, per source:
//   delta_num    : relative shift of numerator (OO at cent_num)
//   delta_den    : relative shift of denominator (pp for RAA; OO at cent_den for RCP)
//   delta_coh    : (1 + delta_num)/(1 + delta_den) - 1  (the coherent residual)
//   delta_uncorr : sqrt(delta_num^2 + delta_den^2)      (uncorrelated assumption)
//   delta_corr   : | |delta_num| - |delta_den| |        (fully-correlated lower bound)
//   eta_cancel   : 1 - |delta_coh| / delta_uncorr       (cancellation efficiency)
//
// Outputs:
//   correlation_quantification_dijet<N>_ptrecoweight0.root
//   plots/correlations/dijet<N>/band_<obs>_<src>.pdf
//   plots/correlations/dijet<N>/eta_<obs>.pdf
//   correlation_summary_dijet<N>.txt

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace
{
  struct SysSource {
    std::string name;
    std::string label;
    std::string oo_file;
    std::string pp_file;
    int color;
  };

  struct ObsEntry {
    std::string key;
    std::string plot_label;
    std::string oo_num_sel;
    std::string oo_den_sel;
    bool use_pp_den;
  };

  TH1D* get_oo_unc(TFile* f, const std::string& src, const std::string& var, const std::string& sel)
  {
    TH1D* h = static_cast<TH1D*>(
        f->Get(Form("h_unc_oo_yield_%s_%s_%s", src.c_str(), var.c_str(), sel.c_str())));
    if (h) return h;
    return static_cast<TH1D*>(
        f->Get(Form("h_unc_spectrum_%s_%s_%s", src.c_str(), var.c_str(), sel.c_str())));
  }

  TH1D* get_pp_unc(TFile* f, const std::string& src, const std::string& var)
  {
    return static_cast<TH1D*>(f->Get(Form("h_unc_xs_%s_%s", src.c_str(), var.c_str())));
  }

  TH1D* clone_owned(TH1D* h, const char* name)
  {
    TH1D* out = static_cast<TH1D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    return out;
  }

  void fill_quantities(TH1D* dnum_up, TH1D* dnum_down,
                       TH1D* dden_up, TH1D* dden_down,
                       TH1D* h_dnum, TH1D* h_dden,
                       TH1D* h_dcoh, TH1D* h_duncorr,
                       TH1D* h_dcorr, TH1D* h_eta)
  {
    for (int ib = 1; ib <= h_dnum->GetNbinsX(); ++ib) {
      const double nu = dnum_up->GetBinContent(ib);
      const double nd = dnum_down->GetBinContent(ib);
      const double du = dden_up   ? dden_up->GetBinContent(ib)   : 0.0;
      const double dd = dden_down ? dden_down->GetBinContent(ib) : 0.0;

      // coherent residual: take the larger-magnitude direction
      const double coh_up   = (1.0 + nu) / (1.0 + du) - 1.0;
      const double coh_down = (1.0 + nd) / (1.0 + dd) - 1.0;
      const double dcoh = std::max(std::abs(coh_up), std::abs(coh_down));

      // symmetrized per-direction magnitudes
      const double dnum = std::max(std::abs(nu), std::abs(nd));
      const double dden = std::max(std::abs(du), std::abs(dd));

      const double duncorr = std::sqrt(dnum * dnum + dden * dden);
      const double dcorr   = std::abs(dnum - dden);
      const double eta     = (duncorr > 0.0) ? (1.0 - dcoh / duncorr) : 0.0;

      h_dnum   ->SetBinContent(ib, dnum);    h_dnum   ->SetBinError(ib, 0.0);
      h_dden   ->SetBinContent(ib, dden);    h_dden   ->SetBinError(ib, 0.0);
      h_dcoh   ->SetBinContent(ib, dcoh);    h_dcoh   ->SetBinError(ib, 0.0);
      h_duncorr->SetBinContent(ib, duncorr); h_duncorr->SetBinError(ib, 0.0);
      h_dcorr  ->SetBinContent(ib, dcorr);   h_dcorr  ->SetBinError(ib, 0.0);
      h_eta    ->SetBinContent(ib, eta);     h_eta    ->SetBinError(ib, 0.0);
    }
  }

  double avg_in_range(TH1D* h, double pt_lo, double pt_hi)
  {
    double sum = 0.0;
    int n = 0;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double pt = h->GetBinCenter(ib);
      if (pt < pt_lo || pt > pt_hi) continue;
      sum += h->GetBinContent(ib);
      ++n;
    }
    return (n > 0) ? sum / n : 0.0;
  }
}

void quantify_correlations(bool applyDijetCut = false)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const int dijet_num = applyDijetCut ? 1 : 0;
  const std::string plot_dir = Form("plots/correlations/dijet%d", dijet_num);
  gSystem->mkdir(plot_dir.c_str(), true);

  std::vector<SysSource> sources = {
    {"jes",    "JES",            Form("JES/jes_systematics_dijet%d_ptrecoweight0.root", dijet_num),
                                 "../ppAnalysis/Systematics/JES/jes_systematics_pp.root",        kBlue   + 1},
    {"jer",    "JER",            Form("JER/jer_systematics_dijet%d_ptrecoweight0.root", dijet_num),
                                 "../ppAnalysis/Systematics/JER/jer_systematics_pp.root",        kRed    + 1},
    {"unfold", "Iteration",      Form("Unfolding/unfolding_systematics_dijet%d_ptrecoweight0.root", dijet_num),
                                 "../ppAnalysis/Systematics/Unfolding/unfolding_systematics_pp.root", kGreen + 2},
    {"prior",  "Prior",          Form("Prior/prior_systematics_dijet%d_ptrecoweight0.root", dijet_num),
                                 "../ppAnalysis/Systematics/Prior/prior_systematics_pp.root",    kOrange + 7},
    {"mbdeff", "MBD Efficiency", Form("MBDEff/mbdeff_systematics_dijet%d_ptrecoweight0.root", dijet_num),
                                 "",                                                              kCyan   + 2},
  };
  if (!applyDijetCut) {
    sources.push_back({"background", "Background",
        Form("Background/background_systematics_dijet%d_ptrecoweight0.root", dijet_num),
        "", kMagenta + 1});
  }

  std::vector<TFile*> f_oo, f_pp;
  for (const auto& s : sources) {
    TFile* foo = TFile::Open(s.oo_file.c_str(), "READ");
    if (!foo || foo->IsZombie()) {
      std::cerr << "quantify_correlations: cannot open " << s.oo_file << std::endl;
      return;
    }
    f_oo.push_back(foo);

    TFile* fpp = nullptr;
    if (!s.pp_file.empty()) {
      fpp = TFile::Open(s.pp_file.c_str(), "READ");
      if (!fpp || fpp->IsZombie()) {
        std::cerr << "quantify_correlations: cannot open " << s.pp_file << std::endl;
        return;
      }
    }
    f_pp.push_back(fpp);
  }

  const std::vector<ObsEntry> observables = {
    {"raa_incl", "R_{AA} 0-100%",          "all",  "",     true},
    {"raa_020",  "R_{AA} 0-20%",           "020",  "",     true},
    {"raa_2040", "R_{AA} 20-40%",          "2040", "",     true},
    {"raa_4060", "R_{AA} 40-60%",          "4060", "",     true},
    {"raa_6080", "R_{AA} 60-80%",          "6080", "",     true},
    {"rcp_020",  "R_{CP} 0-20%/60-80%",    "020",  "6080", false},
    {"rcp_2040", "R_{CP} 20-40%/60-80%",   "2040", "6080", false},
    {"rcp_4060", "R_{CP} 40-60%/60-80%",   "4060", "6080", false},
    {"rcp_lowcent_020",  "R_{CP} 0-20%/40-60%",  "020",  "4060", false},
    {"rcp_lowcent_2040", "R_{CP} 20-40%/40-60%", "2040", "4060", false},
  };

  const std::string fout_name = Form("correlation_quantification_dijet%d_ptrecoweight0.root", dijet_num);
  TFile* fout = TFile::Open(fout_name.c_str(), "RECREATE");

  std::vector<std::vector<TH1D*>> H_dnum   (observables.size(), std::vector<TH1D*>(sources.size(), nullptr));
  std::vector<std::vector<TH1D*>> H_dden   (observables.size(), std::vector<TH1D*>(sources.size(), nullptr));
  std::vector<std::vector<TH1D*>> H_dcoh   (observables.size(), std::vector<TH1D*>(sources.size(), nullptr));
  std::vector<std::vector<TH1D*>> H_duncorr(observables.size(), std::vector<TH1D*>(sources.size(), nullptr));
  std::vector<std::vector<TH1D*>> H_dcorr  (observables.size(), std::vector<TH1D*>(sources.size(), nullptr));
  std::vector<std::vector<TH1D*>> H_eta    (observables.size(), std::vector<TH1D*>(sources.size(), nullptr));

  for (size_t io = 0; io < observables.size(); ++io) {
    const ObsEntry& obs = observables[io];
    for (size_t is = 0; is < sources.size(); ++is) {
      const SysSource& src = sources[is];

      TH1D* dnum_up   = get_oo_unc(f_oo[is], src.name, "up",   obs.oo_num_sel);
      TH1D* dnum_down = get_oo_unc(f_oo[is], src.name, "down", obs.oo_num_sel);
      if (!dnum_up || !dnum_down) {
        std::cerr << "  missing numerator for " << obs.key << " / " << src.name << std::endl;
        continue;
      }

      TH1D* dden_up = nullptr;
      TH1D* dden_down = nullptr;
      if (obs.use_pp_den) {
        if (f_pp[is]) {
          dden_up   = get_pp_unc(f_pp[is], src.name, "up");
          dden_down = get_pp_unc(f_pp[is], src.name, "down");
        }
        // OO-only source for RAA: dden stays nullptr -> treated as zero
      } else {
        dden_up   = get_oo_unc(f_oo[is], src.name, "up",   obs.oo_den_sel);
        dden_down = get_oo_unc(f_oo[is], src.name, "down", obs.oo_den_sel);
        if (!dden_up || !dden_down) {
          std::cerr << "  missing OO denominator for " << obs.key << " / " << src.name << std::endl;
          continue;
        }
      }

      TH1D* h_dnum    = clone_owned(dnum_up, Form("h_dnum_%s_%s",    src.name.c_str(), obs.key.c_str()));
      TH1D* h_dden    = clone_owned(dnum_up, Form("h_dden_%s_%s",    src.name.c_str(), obs.key.c_str()));
      TH1D* h_dcoh    = clone_owned(dnum_up, Form("h_dcoh_%s_%s",    src.name.c_str(), obs.key.c_str()));
      TH1D* h_duncorr = clone_owned(dnum_up, Form("h_duncorr_%s_%s", src.name.c_str(), obs.key.c_str()));
      TH1D* h_dcorr   = clone_owned(dnum_up, Form("h_dcorr_%s_%s",   src.name.c_str(), obs.key.c_str()));
      TH1D* h_eta     = clone_owned(dnum_up, Form("h_eta_%s_%s",     src.name.c_str(), obs.key.c_str()));
      for (auto* h : {h_dnum, h_dden, h_dcoh, h_duncorr, h_dcorr, h_eta}) h->Reset();

      fill_quantities(dnum_up, dnum_down, dden_up, dden_down,
                      h_dnum, h_dden, h_dcoh, h_duncorr, h_dcorr, h_eta);

      fout->cd();
      h_dnum->Write(); h_dden->Write(); h_dcoh->Write();
      h_duncorr->Write(); h_dcorr->Write(); h_eta->Write();

      H_dnum   [io][is] = h_dnum;
      H_dden   [io][is] = h_dden;
      H_dcoh   [io][is] = h_dcoh;
      H_duncorr[io][is] = h_duncorr;
      H_dcorr  [io][is] = h_dcorr;
      H_eta    [io][is] = h_eta;
    }
  }

  // Plot 1: three-band overlay per (obs, src)
  for (size_t io = 0; io < observables.size(); ++io) {
    const ObsEntry& obs = observables[io];
    for (size_t is = 0; is < sources.size(); ++is) {
      if (!H_dcoh[io][is]) continue;
      const SysSource& src = sources[is];

      TCanvas* c = new TCanvas(Form("c_band_%s_%s", obs.key.c_str(), src.name.c_str()), "", 700, 600);
      c->SetTicks(1, 1);
      c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
      c->SetTopMargin(0.05);  c->SetBottomMargin(0.12);

      TH1D* hcoh    = H_dcoh   [io][is];
      TH1D* huncorr = H_duncorr[io][is];
      TH1D* hcorr   = H_dcorr  [io][is];

      const double ymax = std::max({hcoh->GetMaximum(), huncorr->GetMaximum(), hcorr->GetMaximum(), 1e-3});

      TH1D* frame = clone_owned(hcoh, "frame_band_tmp");
      frame->Reset("ICES");
      frame->SetMinimum(0.0);
      frame->SetMaximum(1.4 * ymax);
      frame->SetTitle("");
      frame->GetXaxis()->SetTitle("p_{T} [GeV]");
      frame->GetYaxis()->SetTitle("Relative uncertainty");
      frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
      frame->GetXaxis()->SetRangeUser(19, 60);
      frame->GetXaxis()->SetTitleSize(0.045); frame->GetYaxis()->SetTitleSize(0.045);
      frame->GetXaxis()->SetTitleOffset(1.2); frame->GetYaxis()->SetTitleOffset(1.2);
      frame->GetXaxis()->SetLabelSize(0.045); frame->GetYaxis()->SetLabelSize(0.045);
      frame->Draw("AXIS");

      huncorr->SetLineColor(kRed + 1); huncorr->SetLineStyle(2); huncorr->SetLineWidth(2);
      huncorr->GetXaxis()->SetRangeUser(19, 60);
      huncorr->Draw("HIST SAME");

      hcorr->SetLineColor(kBlue + 1); hcorr->SetLineStyle(2); hcorr->SetLineWidth(2);
      hcorr->GetXaxis()->SetRangeUser(19, 60);
      hcorr->Draw("HIST SAME");

      hcoh->SetLineColor(kBlack); hcoh->SetLineWidth(3);
      hcoh->GetXaxis()->SetRangeUser(19, 60);
      hcoh->Draw("HIST SAME");

      TLegend* leg = new TLegend(0.50, 0.70, 0.93, 0.92);
      SetLegendStyle(leg);
      leg->SetTextSize(0.033);
      leg->AddEntry(hcoh,    "Coherent residual (current)", "L");
      leg->AddEntry(huncorr, "Uncorrelated upper bound",    "L");
      leg->AddEntry(hcorr,   "Correlated lower bound",      "L");
      leg->Draw();

      drawText("#bf{#it{sPHENIX}} Internal",                       0.18, 0.88, kBlack, 22);
      drawText(Form("%s, %s", obs.plot_label.c_str(), src.label.c_str()), 0.18, 0.83, kBlack, 19);

      c->SaveAs(Form("%s/band_%s_%s.pdf", plot_dir.c_str(), obs.key.c_str(), src.name.c_str()));
      delete frame;
      delete c;
    }
  }

  // Plot 2: eta vs pT, all sources overlaid, one canvas per observable
  for (size_t io = 0; io < observables.size(); ++io) {
    const ObsEntry& obs = observables[io];

    TH1D* anyhist = nullptr;
    for (size_t is = 0; is < sources.size(); ++is)
      if (H_eta[io][is]) { anyhist = H_eta[io][is]; break; }
    if (!anyhist) continue;

    TCanvas* c = new TCanvas(Form("c_eta_%s", obs.key.c_str()), "", 700, 600);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);  c->SetBottomMargin(0.12);

    TH1D* frame = clone_owned(anyhist, "frame_eta_tmp");
    frame->Reset("ICES");
    frame->SetMinimum(-0.5);
    frame->SetMaximum( 1.2);
    frame->SetTitle("");
    frame->GetXaxis()->SetTitle("p_{T} [GeV]");
    frame->GetYaxis()->SetTitle("Cancellation efficiency #eta");
    frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetRangeUser(19, 60);
    frame->GetXaxis()->SetTitleSize(0.045); frame->GetYaxis()->SetTitleSize(0.045);
    frame->GetXaxis()->SetTitleOffset(1.2); frame->GetYaxis()->SetTitleOffset(1.2);
    frame->GetXaxis()->SetLabelSize(0.045); frame->GetYaxis()->SetLabelSize(0.045);
    frame->Draw("AXIS");

    TLine* l0 = new TLine(19, 0.0, 60, 0.0); l0->SetLineColor(kGray + 1); l0->Draw();
    TLine* l1 = new TLine(19, 1.0, 60, 1.0); l1->SetLineColor(kGray + 1); l1->SetLineStyle(2); l1->Draw();

    TLegend* leg = new TLegend(0.55, 0.62, 0.93, 0.92);
    SetLegendStyle(leg);
    leg->SetTextSize(0.033);

    for (size_t is = 0; is < sources.size(); ++is) {
      TH1D* h = H_eta[io][is];
      if (!h) continue;
      h->SetLineColor(sources[is].color);
      h->SetLineWidth(2);
      h->GetXaxis()->SetRangeUser(19, 60);
      h->Draw("HIST SAME");
      leg->AddEntry(h, sources[is].label.c_str(), "L");
    }
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.18, 0.88, kBlack, 22);
    drawText(obs.plot_label.c_str(),       0.18, 0.83, kBlack, 19);

    c->SaveAs(Form("%s/eta_%s.pdf", plot_dir.c_str(), obs.key.c_str()));
    delete frame;
    delete c;
  }

  // Summary table averaged over 19-60 GeV
  const double pt_lo = 19.0;
  const double pt_hi = 60.0;

  std::ofstream fout_txt(Form("correlation_summary_dijet%d.txt", dijet_num));
  fout_txt << "# Correlation quantification summary (dijet" << dijet_num
           << "), averaged over pT in [" << pt_lo << ", " << pt_hi << "] GeV\n\n";
  fout_txt << "| Observable | Source | <|d_num|> | <|d_den|> | <|d_coh|> | <|d_uncorr|> | <|d_corr|> | <eta> |\n";
  fout_txt << "|---|---|---|---|---|---|---|---|\n";

  for (size_t io = 0; io < observables.size(); ++io) {
    const ObsEntry& obs = observables[io];
    for (size_t is = 0; is < sources.size(); ++is) {
      if (!H_eta[io][is]) continue;
      fout_txt << std::fixed << std::setprecision(4)
               << "| " << obs.plot_label
               << " | " << sources[is].label
               << " | " << avg_in_range(H_dnum   [io][is], pt_lo, pt_hi)
               << " | " << avg_in_range(H_dden   [io][is], pt_lo, pt_hi)
               << " | " << avg_in_range(H_dcoh   [io][is], pt_lo, pt_hi)
               << " | " << avg_in_range(H_duncorr[io][is], pt_lo, pt_hi)
               << " | " << avg_in_range(H_dcorr  [io][is], pt_lo, pt_hi)
               << " | " << avg_in_range(H_eta    [io][is], pt_lo, pt_hi)
               << " |\n";
    }
  }
  fout_txt.close();

  fout->Close();
  for (auto* f : f_oo) if (f) f->Close();
  for (auto* f : f_pp) if (f) f->Close();

  std::cout << "Done.\n";
  std::cout << "  -> " << fout_name << "\n";
  std::cout << "  -> " << plot_dir << "/band_*.pdf, " << plot_dir << "/eta_*.pdf\n";
  std::cout << "  -> correlation_summary_dijet" << dijet_num << ".txt\n";
}
