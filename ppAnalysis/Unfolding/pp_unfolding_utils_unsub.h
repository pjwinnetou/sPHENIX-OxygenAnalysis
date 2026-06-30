#ifndef PPANALYSIS_PP_UNFOLDING_UTILS_UNSUB_H
#define PPANALYSIS_PP_UNFOLDING_UTILS_UNSUB_H

// Unsubtracted-jet variant of pp_unfolding_utils.h.
// Same logic; only the input/output paths and the data histogram name change.
// Separate namespace so a TU can include both headers without symbol clashes.

#include <cmath>
#include <iostream>
#include <string>

#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TObject.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jersmear.h"

namespace PPUnfoldingUnsub
{
constexpr int kMaxJets = 10000;
constexpr float kMatchDR = 0.3f;
constexpr int kBaselinePriorIter = 1;
constexpr int kDefaultMaxIter = 8;

inline const char* mc_tree_path()
{
  return "../../TTrees/ppMC/outree_skimjet_thisana_inclusive_jet_merged.root";
}

inline const char* data_hist_path()
{
  return "../HistMaker/inputdatarecohist_pp_unsub.root";
}

inline const char* data_hist_name()
{
  return "h_jet_pt_calib_unsub";
}

inline const char* vz_weight_path()
{
  return "../Corrections/weightoutput/out_weights_datamc_vzweight.root";
}

inline const char* baseline_output_path()
{
  return "unfolding_baseline_pp_unsub.root";
}

inline const char* prior_output_path()
{
  return "baseline_prior_pp_unsub.root";
}

inline const char* baseline_iter_output_path()
{
  return "unfold_iter_baseline_pp_unsub.root";
}

inline const char* nominal_output_path()
{
  return "unfolding_output_pp_unsub.root";
}

inline const char* iter_output_path()
{
  return "iteration_scan_pp_unsub.root";
}

inline const char* jer_lookup_path()
{
  return "../../JER/jer_lookup.root";
}

inline double get_hist_weight(TH1D* h, const double x)
{
  if (!h) return 1.0;
  const int bin = h->FindBin(x);
  const double value = h->GetBinContent(bin);
  return (value > 0.0 && std::isfinite(value)) ? value : 1.0;
}

inline double get_fit_weight(TF1* f, const double x)
{
  if (!f) return 1.0;
  const double value = f->Eval(x);
  return (value > 0.0 && std::isfinite(value)) ? value : 1.0;
}

inline bool in_reco_range(const double pt)
{
  return pt >= ptbinjet_calib_jettrig[0] && pt < ptbinjet_calib_jettrig[n_ptbinjet_jettrig_calib];
}

inline bool in_truth_range(const double pt)
{
  return pt >= ptbinjet_truth[0] && pt < ptbinjet_truth[n_ptbinjet_truth];
}

struct MatchPair
{
  int ireco = -1;
  int itruth = -1;
  float dr = 999.f;
};

struct HistSet
{
  TH1D* h_reco_total = nullptr;
  TH1D* h_truth_total = nullptr;
  TH1D* h_reco_matched = nullptr;
  TH1D* h_truth_matched = nullptr;
  TH1D* h_reco_fake = nullptr;
  TH1D* h_truth_miss = nullptr;
  TH1D* h_purity = nullptr;
  TH1D* h_efficiency = nullptr;
  TH2D* h_response = nullptr;
  TH1D* h_reco_total_sumw2 = nullptr;
  TH1D* h_truth_total_sumw2 = nullptr;
};

inline HistSet book_hist_set(const char* suffix, const bool make_response_hist)
{
  HistSet hs;
  const std::string sfx = (suffix && suffix[0] != '\0') ? suffix : "";

  hs.h_reco_total = new TH1D(("h_reco_total" + sfx).c_str(), ";p_{T}^{reco, calib} [GeV];counts", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
  hs.h_truth_total = new TH1D(("h_truth_total" + sfx).c_str(), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
  hs.h_reco_matched = new TH1D(("h_reco_matched" + sfx).c_str(), ";p_{T}^{reco, calib} [GeV];counts", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
  hs.h_truth_matched = new TH1D(("h_truth_matched" + sfx).c_str(), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
  hs.h_reco_fake = new TH1D(("h_reco_fake" + sfx).c_str(), ";p_{T}^{reco, calib} [GeV];counts", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
  hs.h_truth_miss = new TH1D(("h_truth_miss" + sfx).c_str(), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
  hs.h_purity = new TH1D(("h_purity" + sfx).c_str(), ";p_{T}^{reco, calib} [GeV];Purity", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
  hs.h_efficiency = new TH1D(("h_efficiency" + sfx).c_str(), ";p_{T}^{truth} [GeV];Efficiency", n_ptbinjet_truth, ptbinjet_truth);
  hs.h_reco_total_sumw2 = new TH1D(("h_reco_total_sumw2" + sfx).c_str(), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
  hs.h_truth_total_sumw2 = new TH1D(("h_truth_total_sumw2" + sfx).c_str(), "", n_ptbinjet_truth, ptbinjet_truth);
  if (make_response_hist) {
    hs.h_response = new TH2D(("h_response" + sfx).c_str(), ";p_{T}^{reco, calib} [GeV];p_{T}^{truth} [GeV]",
                             n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig, n_ptbinjet_truth, ptbinjet_truth);
  }

  hs.h_reco_total->Sumw2();
  hs.h_truth_total->Sumw2();
  hs.h_reco_matched->Sumw2();
  hs.h_truth_matched->Sumw2();
  hs.h_reco_fake->Sumw2();
  hs.h_truth_miss->Sumw2();
  hs.h_purity->Sumw2();
  hs.h_efficiency->Sumw2();
  hs.h_reco_total_sumw2->Sumw2();
  hs.h_truth_total_sumw2->Sumw2();
  if (hs.h_response) hs.h_response->Sumw2();
  return hs;
}

inline void finalize_hist_set(HistSet& hs)
{
  for (int ib = 1; ib <= hs.h_reco_total->GetNbinsX(); ++ib) {
    const double reco_total = hs.h_reco_total->GetBinContent(ib);
    double purity = 0.0;
    double error = 0.0;
    if (reco_total > 0.0) {
      purity = hs.h_reco_matched->GetBinContent(ib) / reco_total;
      const double reco_sumw2 = hs.h_reco_total_sumw2->GetBinContent(ib);
      if (reco_sumw2 > 0.0) {
        const double neff = reco_total * reco_total / reco_sumw2;
        error = std::sqrt(purity * (1.0 - purity) / neff);
      }
    }
    hs.h_purity->SetBinContent(ib, purity);
    hs.h_purity->SetBinError(ib, error);
  }

  for (int ib = 1; ib <= hs.h_truth_total->GetNbinsX(); ++ib) {
    const double truth_total = hs.h_truth_total->GetBinContent(ib);
    double eff = 0.0;
    double error = 0.0;
    if (truth_total > 0.0) {
      eff = hs.h_truth_matched->GetBinContent(ib) / truth_total;
      const double truth_sumw2 = hs.h_truth_total_sumw2->GetBinContent(ib);
      if (truth_sumw2 > 0.0) {
        const double neff = truth_total * truth_total / truth_sumw2;
        error = std::sqrt(eff * (1.0 - eff) / neff);
      }
    }
    hs.h_efficiency->SetBinContent(ib, eff);
    hs.h_efficiency->SetBinError(ib, error);
  }
}

inline void write_hist_set(const HistSet& hs)
{
  hs.h_reco_total->Write("", TObject::kOverwrite);
  hs.h_truth_total->Write("", TObject::kOverwrite);
  hs.h_reco_matched->Write("", TObject::kOverwrite);
  hs.h_truth_matched->Write("", TObject::kOverwrite);
  hs.h_reco_fake->Write("", TObject::kOverwrite);
  hs.h_truth_miss->Write("", TObject::kOverwrite);
  hs.h_purity->Write("", TObject::kOverwrite);
  hs.h_efficiency->Write("", TObject::kOverwrite);
  hs.h_reco_total_sumw2->Write("", TObject::kOverwrite);
  hs.h_truth_total_sumw2->Write("", TObject::kOverwrite);
  if (hs.h_response) hs.h_response->Write("", TObject::kOverwrite);
}

inline TH1D* make_normalized_copy(TH1D* h, const char* name)
{
  TH1D* out = static_cast<TH1D*>(h->Clone(name));
  out->SetDirectory(nullptr);
  const double integral = out->Integral();
  if (integral > 0.0) out->Scale(1.0 / integral);
  return out;
}

inline double find_positive_minimum(TH1D* h)
{
  double ymin = 0.0;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
    const double value = h->GetBinContent(ib);
    if (value <= 0.0) continue;
    if (ymin <= 0.0 || value < ymin) ymin = value;
  }
  return (ymin > 0.0) ? ymin : 1e-8;
}

inline RooUnfoldResponse* build_response(TH1D* h_reco_matched, TH1D* h_truth_matched, TH2D* h_response, const char* name)
{
  RooUnfoldResponse* response = new RooUnfoldResponse(h_reco_matched, h_truth_matched, h_response, name, name);
  return response;
}
}

#endif
