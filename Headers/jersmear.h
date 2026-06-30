#ifndef jersmear_h
#define jersmear_h

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "TFile.h"
#include "TH1D.h"
#include "TRandom3.h"

#include "basicplotutils.h"

static constexpr float kJERMatchDR   = 0.3f;
static constexpr float kJERTruthPtLo = 11.0f;
static constexpr float kJERTruthPtHi = 81.0f;

inline TH1D* load_jer_lookup(const char* path = "../JER/jer_lookup.root")
{
  TFile* f = TFile::Open(path, "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "jersmear: cannot open " << path << std::endl;
    return nullptr;
  }
  TH1D* h = static_cast<TH1D*>(f->Get("h_jer_sigma_rel_all"));
  if (!h) {
    std::cerr << "jersmear: h_jer_sigma_rel_all not found in " << path << std::endl;
    f->Close();
    return nullptr;
  }
  h->SetDirectory(nullptr);
  f->Close();
  return h;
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
  // Additive Gaussian smear: pt_reco + N(0, kAdditionalJERSmear * pt_truth).
  static TRandom3 rng(123);
  const double sigma = kAdditionalJERSmear * static_cast<double>(pt_truth);
  if (sigma <= 0.0) return pt_reco;
  const double shift  = rng.Gaus(0.0, sigma);
  const double pt_new = static_cast<double>(pt_reco) + shift;
  return pt_new > 0.0 ? static_cast<float>(pt_new) : 0.0f;
}

inline float jer_smear_pt_var(float pt_reco, float pt_truth, double /*sigma_0_unused*/, double additional_smear)
{
  // Systematic variation: same additive Gaussian, sigma = additional_smear * pt_truth.
  static TRandom3 rng(123);
  const double sigma = additional_smear * static_cast<double>(pt_truth);
  if (sigma <= 0.0) return pt_reco;
  const double shift  = rng.Gaus(0.0, sigma);
  const double pt_new = static_cast<double>(pt_reco) + shift;
  return pt_new > 0.0 ? static_cast<float>(pt_new) : 0.0f;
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

#endif // jersmear_h
