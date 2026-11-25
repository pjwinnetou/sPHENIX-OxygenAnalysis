#ifndef jersmear_h
#define jersmear_h

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

#include "TFile.h"
#include "TH1D.h"
#include "TRandom3.h"

#include "basicplotutils.h"

static constexpr float kJERMatchDR   = 0.3;
static constexpr float kJERTruthPtLo = 7.0;
static constexpr float kJERTruthPtHi = 81.0;

static const char* kJERSmearTemplateFile =
    "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/JER/jerband_smearing_templates.root";

inline const TH1D* jer_smear_template(int variation = 0)
{
  static TH1D* h_tmpl[3] = {nullptr, nullptr, nullptr};   // [0]=nominal, [1]=sysup, [2]=sysdown
  static bool loaded = false;
  if (!loaded) {
    loaded = true;
    TFile* f = TFile::Open(kJERSmearTemplateFile, "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "jersmear: cannot open JER smearing template " << kJERSmearTemplateFile << std::endl;
      std::abort();
    }
    const char* names[3] = {"h_jer_smear_r04_pileup_EMfracJES_nominal",
                            "h_jer_smear_r04_pileup_EMfracJES_sysup",
                            "h_jer_smear_r04_pileup_EMfracJES_sysdown"};
    for (int i = 0; i < 3; ++i) {
      TH1D* h = static_cast<TH1D*>(f->Get(names[i]));
      if (!h) {
        std::cerr << "jersmear: " << names[i] << " not found in " << kJERSmearTemplateFile << std::endl;
        std::abort();
      }
      h_tmpl[i] = static_cast<TH1D*>(h->Clone(Form("%s_jersmear_copy", names[i])));
      h_tmpl[i]->SetDirectory(nullptr);
    }
    f->Close();
  }
  return h_tmpl[variation > 0 ? 1 : (variation < 0 ? 2 : 0)];
}

inline double jer_smear_frac(double pt_truth, int variation = 0)
{
  const TH1D* h = jer_smear_template(variation);
  const int bin = h->FindFixBin(pt_truth);
  if (bin < 1 || bin > h->GetNbinsX()) return 0.0;
  return h->GetBinContent(bin);
}

inline TH1D* load_jer_lookup_by_name(const char* hist_name, const char* path)
{
  TFile* f = TFile::Open(path, "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "jersmear: cannot open " << path << std::endl;
    return nullptr;
  }
  TH1D* h = static_cast<TH1D*>(f->Get(hist_name));
  if (!h) {
    std::cerr << "jersmear: " << hist_name << " not found in " << path << std::endl;
    f->Close();
    return nullptr;
  }
  h->SetDirectory(nullptr);
  f->Close();
  return h;
}

inline TH1D* load_jer_lookup(const char* path = "../JER/jer_lookup.root")
{
  return load_jer_lookup_by_name("h_jer_sigma_rel_all", path);
}

inline TH1D* load_jer_lookup_r(const char* rSuffix, const char* path = "../JER/jer_lookup.root")
{
  const std::string name = std::string("h_jer_sigma_rel_all_") + rSuffix;
  return load_jer_lookup_by_name(name.c_str(), path);
}

inline double jer_sigma_rel(const TH1D* h, double pt_truth)
{
  if (!h) return 0.0;
  const int bin = h->FindFixBin(pt_truth);
  if (bin < 1 || bin > h->GetNbinsX()) return 0.0;
  return h->GetBinContent(bin);
}

inline float jer_smear_pt(float pt_reco, float pt_truth, double /*sigma_0_unused*/)
{
  static TRandom3 rng(123);
  const double sigma = jer_smear_frac(pt_truth, 0) * static_cast<double>(pt_truth);
  if (sigma <= 0.0) return pt_reco;
  const double shift  = rng.Gaus(0.0, sigma);
  const double pt_new = static_cast<double>(pt_reco) + shift;
  return pt_new > 0.0 ? static_cast<float>(pt_new) : 0.0;
}

inline float jer_smear_pt_var(float pt_reco, float pt_truth, double /*sigma_0_unused*/, double additional_smear)
{
  static TRandom3 rng(123);
  const double sigma = additional_smear * static_cast<double>(pt_truth);
  if (sigma <= 0.0) return pt_reco;
  const double shift  = rng.Gaus(0.0, sigma);
  const double pt_new = static_cast<double>(pt_reco) + shift;
  return pt_new > 0.0 ? static_cast<float>(pt_new) : 0.0;
}

inline float jer_smear_pt_sys(float pt_reco, float pt_truth, int variation)
{
  static TRandom3 rng(123);
  const double sigma = jer_smear_frac(pt_truth, variation) * static_cast<double>(pt_truth);
  if (sigma <= 0.0) return pt_reco;
  const double shift  = rng.Gaus(0.0, sigma);
  const double pt_new = static_cast<double>(pt_reco) + shift;
  return pt_new > 0.0 ? static_cast<float>(pt_new) : 0.0;
}

inline void jer_fill_truth_match(int nReco, const float* reco_eta, const float* reco_phi, int nTruth, const float* truth_pt, const float* truth_eta, const float* truth_phi, std::vector<int>& match_idx)
{
  match_idx.assign(nReco, -1);

  struct Pair { int ir, it; float dr; };
  std::vector<Pair> pairs;
  pairs.reserve(static_cast<size_t>(nReco) * static_cast<size_t>(nTruth));

  for (int ir = 0; ir < nReco; ++ir) {
    for (int it = 0; it < nTruth; ++it) {
      if (truth_pt[it] < kJERTruthPtLo || truth_pt[it] >= kJERTruthPtHi) continue;
      double dphi = reco_phi[ir] - truth_phi[it];
      while (dphi >  M_PI) dphi -= 2.0 * M_PI;
      while (dphi < -M_PI) dphi += 2.0 * M_PI;
      const double deta = reco_eta[ir] - truth_eta[it];
      const float  dr   = static_cast<float>(std::sqrt(dphi * dphi + deta * deta));
      if (dr < kJERMatchDR) pairs.push_back({ir, it, dr});
    }
  }
  std::sort(pairs.begin(), pairs.end(), [](const Pair& a, const Pair& b){ return a.dr < b.dr; });

  std::vector<bool> reco_used(nReco,   false);
  std::vector<bool> truth_used(nTruth, false);
  for (const Pair& p : pairs) {
    if (reco_used[p.ir] || truth_used[p.it]) continue;
    reco_used[p.ir]   = true;
    truth_used[p.it]  = true;
    match_idx[p.ir]   = p.it;
  }
}

inline void jer_smear_event(
    int nReco, const float* pt_calib, const float* reco_eta, const float* reco_phi,
    int nTruth, const float* truth_pt, const float* truth_eta, const float* truth_phi,
    const TH1D* h_jer, float* pt_smeared)
{
  std::vector<int> match_idx;
  jer_fill_truth_match(nReco, reco_eta, reco_phi,
                       nTruth, truth_pt, truth_eta, truth_phi,
                       match_idx);
  for (int ir = 0; ir < nReco; ++ir) {
    if (match_idx[ir] >= 0) {
      const double sigma_0 = jer_sigma_rel(h_jer, truth_pt[match_idx[ir]]);
      pt_smeared[ir] = jer_smear_pt(pt_calib[ir], truth_pt[match_idx[ir]], sigma_0);
    } else {
      pt_smeared[ir] = pt_calib[ir];
    }
  }
}

inline void jer_smear_event_var( int nReco, const float* pt_calib, const float* reco_eta, const float* reco_phi, int nTruth, const float* truth_pt, const float* truth_eta, const float* truth_phi,
    const TH1D* h_jer, float* pt_smeared, double additional_smear)
{
  std::vector<int> match_idx;
  jer_fill_truth_match(nReco, reco_eta, reco_phi,nTruth, truth_pt, truth_eta, truth_phi,match_idx);

  for (int ir = 0; ir < nReco; ++ir) {
    if (match_idx[ir] >= 0) {
      const double sigma_0 = jer_sigma_rel(h_jer, truth_pt[match_idx[ir]]);
      pt_smeared[ir] = jer_smear_pt_var(pt_calib[ir], truth_pt[match_idx[ir]], sigma_0, additional_smear);
    }
    else {
      pt_smeared[ir] = pt_calib[ir];
    }
  }
}

inline void jer_smear_event_sys(
    int nReco, const float* pt_calib, const float* reco_eta, const float* reco_phi,
    int nTruth, const float* truth_pt, const float* truth_eta, const float* truth_phi,
    float* pt_smeared, int variation)
{
  std::vector<int> match_idx;
  jer_fill_truth_match(nReco, reco_eta, reco_phi,
                       nTruth, truth_pt, truth_eta, truth_phi,
                       match_idx);
  for (int ir = 0; ir < nReco; ++ir) {
    if (match_idx[ir] >= 0) {
      pt_smeared[ir] = jer_smear_pt_sys(pt_calib[ir], truth_pt[match_idx[ir]], variation);
    } else {
      pt_smeared[ir] = pt_calib[ir];
    }
  }
}

#endif // jersmear_h
