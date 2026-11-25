
#include <algorithm>
#include <cmath>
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
#include "../Headers/jettreesetup.h"

namespace
{
  enum class RaaMode { kCorrelatedRatio, kUncorrelated, kOOOnly };

  struct SysSource {
    std::string name;
    std::string label;
    std::string file;
    int color;
    RaaMode raa_mode;
    std::string pp_file;
  };

  struct Observable {
    std::string key;
    std::string plot_label;
    double ymin;
    double ymax;
  };

  bool is_rcp_observable(const std::string& key)
  {
    return key.substr(0, 4) == "rcp_";
  }

  bool is_ratio_observable(const std::string& key)
  {
    return is_rcp_observable(key) || key.substr(0, 4) == "raa_";
  }

  const char* cent_tag(const int ic)
  {
    static const char* tags[4] = {"020", "2040", "4060", "6080"};
    return tags[ic];
  }

  std::string selection_key_from_obs(const std::string& obs)
  {
    if (obs == "oo_yield_incl" || obs == "raa_incl") return "all";
    const size_t pos = obs.rfind('_');
    return (pos == std::string::npos) ? obs : obs.substr(pos + 1);
  }

  std::string get_rcp_histname(const std::string& src_name,
                               const std::string& obs,
                               const std::string& var,
                               const char* rSuffix)
  {
    if (obs.substr(0, 12) == "rcp_lowcent_") {
      const std::string cent = obs.substr(12);
      return Form("h_unc_rcp_lowcent_%s_%s_%s_%s",
                  src_name.c_str(), var.c_str(), cent.c_str(), rSuffix);
    }

    const std::string cent = obs.substr(4);
    return Form("h_unc_rcp_%s_%s_%s_%s",
                src_name.c_str(), var.c_str(), cent.c_str(), rSuffix);
  }

  std::vector<std::string> get_oo_yield_histnames(const std::string& src_name,
                                                  const std::string& obs,
                                                  const std::string& var,
                                                  const char* rSuffix)
  {
    const std::string sel = selection_key_from_obs(obs);
    return {
      Form("h_unc_oo_yield_%s_%s_%s_%s", src_name.c_str(), var.c_str(), sel.c_str(), rSuffix),
      Form("h_unc_spectrum_%s_%s_%s_%s", src_name.c_str(), var.c_str(), sel.c_str(), rSuffix)
    };
  }

  std::vector<std::string> get_pp_histnames(const std::string& src_name, const std::string& var,
                                            const char* rSuffix)
  {
    return {
      Form("h_unc_xs_%s_%s_%s", src_name.c_str(), var.c_str(), rSuffix),
      Form("h_unc_xs_%s_%s",    src_name.c_str(), var.c_str())
    };
  }

  TH1D* get_first_hist(TFile* f, const std::vector<std::string>& names)
  {
    for (const std::string& name : names) {
      TH1D* h = static_cast<TH1D*>(f->Get(name.c_str()));
      if (h) return h;
    }
    return nullptr;
  }

  TH1D* clone_owned(TH1D* h, const char* name)
  {
    TH1D* out = static_cast<TH1D*>(h->Clone(name));
    out->SetDirectory(nullptr);
    return out;
  }

  void make_total(const std::vector<TH1D*>& hs_up, const std::vector<TH1D*>& hs_down,
                  TH1D* htot_up, TH1D* htot_down)
  {
    for (int ib = 1; ib <= htot_up->GetNbinsX(); ++ib) {
      double sum2_pos = 0.0;
      double sum2_neg = 0.0;

      for (size_t is = 0; is < hs_up.size(); ++is) {
        const double vu = hs_up[is]->GetBinContent(ib);
        const double vd = hs_down[is]->GetBinContent(ib);

        double pos = 0.0;
        double neg = 0.0;
        if (vu > 0.0 && vd > 0.0) {
          pos = std::max(vu, vd);
        } else if (vu < 0.0 && vd < 0.0) {
          neg = std::min(vu, vd);
        } else {
          pos = std::max({vu, vd, 0.0});
          neg = std::min({vu, vd, 0.0});
        }
        sum2_pos += pos * pos;
        sum2_neg += neg * neg;
      }

      htot_up->SetBinContent(ib, std::sqrt(sum2_pos));
      htot_up->SetBinError(ib, 0.0);
      htot_down->SetBinContent(ib, -std::sqrt(sum2_neg));
      htot_down->SetBinError(ib, 0.0);
    }
  }

  void draw_sys_canvas(const Observable& obs,
                       const std::vector<TH1D*>& hs_up,
                       const std::vector<TH1D*>& hs_down,
                       TH1D* htot_up,
                       TH1D* htot_down,
                       const std::vector<SysSource>& sources,
                       const std::string& plot_dir,
                       const char* rSuffix,
                       float rValue)
  {
    TCanvas* c = new TCanvas(Form("c_sys_%s_%s", obs.key.c_str(), rSuffix),
                             Form("c_sys_%s_%s", obs.key.c_str(), rSuffix), 700, 600);
    const bool is_ratio = is_ratio_observable(obs.key);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(is_ratio ? 0.05 : 0.24);
    c->SetTopMargin(0.05);
    c->SetBottomMargin(0.12);

    TH1D* hframe = clone_owned(htot_up, Form("hframe_tmp_%s", rSuffix));
    hframe->Reset("ICES");
    hframe->SetMinimum(obs.ymin);
    hframe->SetMaximum(obs.ymax);
    hframe->SetTitle("");
    hframe->GetXaxis()->SetTitle("p_{T} [GeV]");
    hframe->GetYaxis()->SetTitle("Relative uncertainty");
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetYaxis()->SetTitleSize(0.045);
    hframe->GetXaxis()->SetTitleSize(0.045);
    hframe->GetXaxis()->SetTitleOffset(1.2);
    hframe->GetYaxis()->SetTitleOffset(1.2);
    hframe->GetYaxis()->SetLabelSize(0.045);
    hframe->GetXaxis()->SetLabelSize(0.045);
    hframe->GetXaxis()->SetRangeUser(19, 60);
    hframe->Draw("AXIS");

    TLine* l0 = new TLine(19, 0.0, 60, 0.0);
    l0->SetLineColor(kGray + 1);
    l0->Draw();

    for (size_t is = 0; is < sources.size(); ++is) {
      hs_up[is]->GetXaxis()->SetRangeUser(19, 60);
      hs_up[is]->SetLineColor(sources[is].color);
      hs_up[is]->SetLineWidth(2);
      hs_up[is]->Draw("HIST SAME");

      hs_down[is]->GetXaxis()->SetRangeUser(19, 60);
      hs_down[is]->SetLineColor(sources[is].color);
      hs_down[is]->SetLineWidth(2);
      hs_down[is]->Draw("HIST SAME");
    }

    htot_up->GetXaxis()->SetRangeUser(19, 60);
    htot_up->SetLineColor(kBlack);
    htot_up->SetLineWidth(3);
    htot_up->Draw("HIST SAME");

    htot_down->GetXaxis()->SetRangeUser(19, 60);
    htot_down->SetLineColor(kBlack);
    htot_down->SetLineWidth(3);
    htot_down->Draw("HIST SAME");

    TLegend* leg = is_ratio
        ? new TLegend(0.20, 0.15, 0.60, 0.43)
        : new TLegend(0.81, 0.44, 0.95, 0.75);
    SetLegendStyle(leg);
    leg->SetTextSize(is_ratio ? 0.035 : 0.035);
    if (is_ratio) leg->SetNColumns(2);
    leg->AddEntry(htot_up, "Total", "L");
    for (size_t is = 0; is < sources.size(); ++is)
      leg->AddEntry(hs_up[is], sources[is].label.c_str(), "L");
    leg->Draw();

    const double lx = 0.21;
    const double ly = 0.88;
    const double dy = 0.065;
    drawText("#bf{#it{sPHENIX}} Preliminary", lx, ly,       kBlack, 24);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", lx, ly - dy,   kBlack, 21);
    drawText(obs.plot_label.c_str(),                      lx, ly - 2*dy, kBlack, 21);
    drawText(Form("anti-k_{t} #kern[-0.64]{#it{R}}=%.1f", rValue),
             lx, ly - 3*dy, kBlack, 21);

    gSystem->mkdir(plot_dir.c_str(), true);
    c->SaveAs(Form("%s/c_sys_%s_%s.pdf", plot_dir.c_str(), obs.key.c_str(), rSuffix));
    delete hframe;
    delete c;
  }

  TH1D* make_correlated_raa_shift(TH1D* hoo, TH1D* hpp, const char* name)
  {
    TH1D* h = clone_owned(hoo, name);
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      const double doo = hoo->GetBinContent(ib);
      const double dpp = hpp->GetBinContent(ib);
      const double denom = 1.0 + dpp;
      h->SetBinContent(ib, (denom > 0.0) ? ((1.0 + doo) / denom - 1.0) : 0.0);
      h->SetBinError(ib, 0.0);
    }
    return h;
  }

  void make_uncorrelated_raa_pair(TH1D* hoo_up, TH1D* hoo_down,
                                  TH1D* hpp_up, TH1D* hpp_down,
                                  TH1D* hout_up, TH1D* hout_down)
  {
    for (int ib = 1; ib <= hout_up->GetNbinsX(); ++ib) {
      const double doo = std::max(std::abs(hoo_up->GetBinContent(ib)),
                                  std::abs(hoo_down->GetBinContent(ib)));
      const double dpp = hpp_up
          ? std::max(std::abs(hpp_up->GetBinContent(ib)), std::abs(hpp_down->GetBinContent(ib)))
          : 0.0;
      const double sigma = std::sqrt(doo * doo + dpp * dpp);
      hout_up->SetBinContent(ib, sigma);
      hout_up->SetBinError(ib, 0.0);
      hout_down->SetBinContent(ib, -sigma);
      hout_down->SetBinError(ib, 0.0);
    }
  }

  void write_source_and_total(const Observable& obs,
                              const std::vector<SysSource>& sources,
                              const std::vector<TH1D*>& hs_up,
                              const std::vector<TH1D*>& hs_down,
                              TFile* fout,
                              const std::string& plot_dir,
                              const char* rSuffix,
                              float rValue)
  {
    fout->cd();
    for (size_t is = 0; is < sources.size(); ++is) {
      hs_up[is]->Write();
      hs_down[is]->Write();
    }

    TH1D* htot_up = clone_owned(hs_up[0], Form("h_sys_total_up_%s_%s", obs.key.c_str(), rSuffix));
    TH1D* htot_down = clone_owned(hs_up[0], Form("h_sys_total_down_%s_%s", obs.key.c_str(), rSuffix));
    htot_up->Reset();
    htot_down->Reset();
    make_total(hs_up, hs_down, htot_up, htot_down);
    htot_up->Write();
    htot_down->Write();

    draw_sys_canvas(obs, hs_up, hs_down, htot_up, htot_down, sources, plot_dir, rSuffix, rValue);
  }
}

void combine_systematics(bool applyDijetCut = false)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const int dijet_num = applyDijetCut ? 1 : 0;
  const std::string plot_dir = Form("plots/dijet%d", dijet_num);

  std::vector<SysSource> sources = {
    {"jes", "JES", Form("JES/jes_systematics_dijet%d_ptrecoweight0.root", dijet_num),
     kBlue + 1, RaaMode::kCorrelatedRatio, "../ppAnalysis/Systematics/JES/jes_systematics_pp.root"},
    {"jer", "JER", Form("JER/jer_systematics_dijet%d_ptrecoweight0.root", dijet_num),
     kRed + 1, RaaMode::kCorrelatedRatio, "../ppAnalysis/Systematics/JER/jer_systematics_pp.root"},
    {"unfold", "Iteration", Form("Unfolding/unfolding_systematics_dijet%d_ptrecoweight0.root", dijet_num),
     kGreen + 2, RaaMode::kUncorrelated, "../ppAnalysis/Systematics/Unfolding/unfolding_systematics_pp.root"},
    {"prior", "Prior", Form("Prior/prior_systematics_dijet%d_ptrecoweight0.root", dijet_num),
     kOrange + 7, RaaMode::kUncorrelated, "../ppAnalysis/Systematics/Prior/prior_systematics_pp.root"},
    {"mbdeff", "MBD Efficiency", Form("MBDEff/mbdeff_systematics_dijet%d_ptrecoweight0.root", dijet_num),
     kCyan + 2, RaaMode::kOOOnly, ""},
  };
  if (!applyDijetCut) {
    sources.push_back({"background", "Background",
        Form("Background/background_systematics_dijet%d_ptrecoweight0.root", dijet_num),
        kMagenta + 1, RaaMode::kOOOnly, ""});
  }

  std::vector<TFile*> f_oo;
  std::vector<TFile*> f_pp;
  for (const auto& src : sources) {
    TFile* foo = TFile::Open(src.file.c_str(), "READ");
    if (!foo || foo->IsZombie()) {
      std::cerr << "combine_systematics: cannot open " << src.file << std::endl;
      return;
    }
    f_oo.push_back(foo);

    TFile* fpp = nullptr;
    if (!src.pp_file.empty()) {
      fpp = TFile::Open(src.pp_file.c_str(), "READ");
      if (!fpp || fpp->IsZombie()) {
        std::cerr << "combine_systematics: cannot open " << src.pp_file << std::endl;
        return;
      }
    }
    f_pp.push_back(fpp);
  }

  const std::string fout_name = Form("systematics_combined_dijet%d_ptrecoweight0.root", dijet_num);
  TFile* fout = TFile::Open(fout_name.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "combine_systematics: cannot create " << fout_name << std::endl;
    return;
  }

  const std::vector<Observable> rcp_observables = {
    {"rcp_020",         "R_{CP}  0-20% / 60-80%", -0.5, 0.5},
    {"rcp_2040",        "R_{CP} 20-40% / 60-80%", -0.5, 0.5},
    {"rcp_4060",        "R_{CP} 40-60% / 60-80%", -0.5, 0.5},
    {"rcp_lowcent_020", "R_{CP}  0-20% / 40-60%", -0.5, 0.5},
    {"rcp_lowcent_2040","R_{CP} 20-40% / 40-60%", -0.5, 0.5},
  };

  const std::vector<Observable> oo_observables = {
    {"oo_yield_incl", "OO yield inclusive", -1.0, 2.0},
    {"oo_yield_020",  "OO yield 0-20%",     -1.0, 2.0},
    {"oo_yield_2040", "OO yield 20-40%",    -1.0, 2.0},
    {"oo_yield_4060", "OO yield 40-60%",    -1.0, 2.0},
    {"oo_yield_6080", "OO yield 60-80%",    -1.0, 2.0},
  };

  const std::vector<Observable> raa_observables = {
    {"raa_incl", "R_{AA} 0-100%", -0.5, 0.5},
    {"raa_020",  "R_{AA} 0-20%",  -1.0, 1.0},
    {"raa_2040", "R_{AA} 20-40%", -1.0, 1.0},
    {"raa_4060", "R_{AA} 40-60%", -1.0, 1.0},
    {"raa_6080", "R_{AA} 60-80%", -1.0, 1.0},
  };

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    const float  rv = kJetR[r];

    // RCP observables
    for (const auto& obs : rcp_observables) {
      std::vector<TH1D*> hs_up;
      std::vector<TH1D*> hs_down;
      for (size_t is = 0; is < sources.size(); ++is) {
        TH1D* hup = static_cast<TH1D*>(f_oo[is]->Get(get_rcp_histname(sources[is].name, obs.key, "up", rs).c_str()));
        TH1D* hdn = static_cast<TH1D*>(f_oo[is]->Get(get_rcp_histname(sources[is].name, obs.key, "down", rs).c_str()));
        if (!hup || !hdn) {
          std::cerr << "combine_systematics: missing RCP histograms for "
                    << sources[is].name << " " << obs.key << " " << rs << std::endl;
          return;
        }
        hs_up.push_back(clone_owned(hup, Form("h_sys_%s_up_%s_%s", sources[is].name.c_str(), obs.key.c_str(), rs)));
        hs_down.push_back(clone_owned(hdn, Form("h_sys_%s_down_%s_%s", sources[is].name.c_str(), obs.key.c_str(), rs)));
      }
      write_source_and_total(obs, sources, hs_up, hs_down, fout, plot_dir, rs, rv);
    }

    // OO-yield observables
    for (const auto& obs : oo_observables) {
      std::vector<TH1D*> hs_up;
      std::vector<TH1D*> hs_down;
      for (size_t is = 0; is < sources.size(); ++is) {
        TH1D* hup = get_first_hist(f_oo[is], get_oo_yield_histnames(sources[is].name, obs.key, "up", rs));
        TH1D* hdn = get_first_hist(f_oo[is], get_oo_yield_histnames(sources[is].name, obs.key, "down", rs));
        if (!hup || !hdn) {
          std::cerr << "combine_systematics: missing OO-yield histograms for "
                    << sources[is].name << " " << obs.key << " " << rs << std::endl;
          return;
        }
        hs_up.push_back(clone_owned(hup, Form("h_sys_%s_up_%s_%s", sources[is].name.c_str(), obs.key.c_str(), rs)));
        hs_down.push_back(clone_owned(hdn, Form("h_sys_%s_down_%s_%s", sources[is].name.c_str(), obs.key.c_str(), rs)));
      }
      write_source_and_total(obs, sources, hs_up, hs_down, fout, plot_dir, rs, rv);
    }

    // RAA observables
    for (const auto& obs : raa_observables) {
      std::vector<TH1D*> hs_up;
      std::vector<TH1D*> hs_down;
      const std::string oo_obs = (obs.key == "raa_incl")
          ? "oo_yield_incl"
          : Form("oo_yield_%s", selection_key_from_obs(obs.key).c_str());

      for (size_t is = 0; is < sources.size(); ++is) {
        TH1D* hoo_up = get_first_hist(f_oo[is], get_oo_yield_histnames(sources[is].name, oo_obs, "up", rs));
        TH1D* hoo_down = get_first_hist(f_oo[is], get_oo_yield_histnames(sources[is].name, oo_obs, "down", rs));
        if (!hoo_up || !hoo_down) {
          std::cerr << "combine_systematics: missing OO-yield inputs for RAA "
                    << sources[is].name << " " << obs.key << " " << rs << std::endl;
          return;
        }

        TH1D* hsrc_up = nullptr;
        TH1D* hsrc_down = nullptr;
        if (sources[is].raa_mode == RaaMode::kCorrelatedRatio) {
          TH1D* hpp_up = get_first_hist(f_pp[is], get_pp_histnames(sources[is].name, "up", rs));
          TH1D* hpp_down = get_first_hist(f_pp[is], get_pp_histnames(sources[is].name, "down", rs));
          if (!hpp_up || !hpp_down) {
            std::cerr << "combine_systematics: missing pp inputs for correlated RAA "
                      << sources[is].name << " " << rs << std::endl;
            return;
          }
          hsrc_up = make_correlated_raa_shift(
              hoo_up, hpp_up, Form("h_sys_%s_up_%s_%s", sources[is].name.c_str(), obs.key.c_str(), rs));
          hsrc_down = make_correlated_raa_shift(
              hoo_down, hpp_down, Form("h_sys_%s_down_%s_%s", sources[is].name.c_str(), obs.key.c_str(), rs));
        } else {
          TH1D* hpp_up = nullptr;
          TH1D* hpp_down = nullptr;
          if (sources[is].raa_mode == RaaMode::kUncorrelated) {
            hpp_up = get_first_hist(f_pp[is], get_pp_histnames(sources[is].name, "up", rs));
            hpp_down = get_first_hist(f_pp[is], get_pp_histnames(sources[is].name, "down", rs));
            if (!hpp_up || !hpp_down) {
              std::cerr << "combine_systematics: missing pp inputs for uncorrelated RAA "
                        << sources[is].name << " " << rs << std::endl;
              return;
            }
          }
          hsrc_up = clone_owned(hoo_up, Form("h_sys_%s_up_%s_%s", sources[is].name.c_str(), obs.key.c_str(), rs));
          hsrc_down = clone_owned(hoo_up, Form("h_sys_%s_down_%s_%s", sources[is].name.c_str(), obs.key.c_str(), rs));
          hsrc_up->Reset();
          hsrc_down->Reset();
          make_uncorrelated_raa_pair(hoo_up, hoo_down, hpp_up, hpp_down, hsrc_up, hsrc_down);
        }

        hs_up.push_back(hsrc_up);
        hs_down.push_back(hsrc_down);
      }
      write_source_and_total(obs, sources, hs_up, hs_down, fout, plot_dir, rs, rv);
    }
  }

  fout->Close();
  for (auto* f : f_oo) f->Close();
  for (auto* f : f_pp) if (f) f->Close();

  std::cout << "Done -> " << fout_name << " + " << plot_dir << "/c_sys_*_r0X.pdf" << std::endl;
}
