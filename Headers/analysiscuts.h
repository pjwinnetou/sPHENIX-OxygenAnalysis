#ifndef analysiscuts_h
#define analysiscuts_h

#include <cmath>
#include <string>

#include "basicplotutils.h"

constexpr double kJetEmcalMinFractionCut = 0.15;
constexpr double kJetEmcalMaxFractionCut = 0.90;
constexpr double kAnalysisMbdChargeSumMax = 200.0;

inline bool PassJetEmcalMinFractionCut(double emcal_fraction)
{
  return emcal_fraction > kJetEmcalMinFractionCut
      && emcal_fraction < kJetEmcalMaxFractionCut;
}

inline bool PassJetEmcalMinOnlyCut(double emcal_fraction)
{
  return emcal_fraction > kJetEmcalMinFractionCut;
}

inline bool PassAnalysisMbdNhitCut(short mbd_nhits_south, short mbd_nhits_north)
{
  return mbd_nhits_south >= 1 && mbd_nhits_north >= 1;
}

inline bool PassAnalysisVzCut(double vz)
{
  return std::abs(vz) <= vzcut;
}

inline bool PassAnalysisMbdChargeSumCut(double mbd_charge_sum)
{
  return mbd_charge_sum <= kAnalysisMbdChargeSumMax;
}

inline double ScaledMbdChargeSumMC(double mbd_charge_sum)
{
  return mbd_charge_sum * GetMbdChargeSumScaleMC();
}

inline bool PassAnalysisMbdChargeSumCutMC(double mbd_charge_sum)
{
  return PassAnalysisMbdChargeSumCut(ScaledMbdChargeSumMC(mbd_charge_sum));
}

inline bool PassAnalysisEventCut(double vz, short mbd_nhits_south, short mbd_nhits_north, double mbd_charge_sum)
{
  return PassAnalysisVzCut(vz)
      && PassAnalysisMbdNhitCut(mbd_nhits_south, mbd_nhits_north)
      && PassAnalysisMbdChargeSumCut(mbd_charge_sum);
}

inline bool PassAnalysisEventCutMC(double vz, short mbd_nhits_south, short mbd_nhits_north, double mbd_charge_sum)
{
  return PassAnalysisVzCut(vz)
      && PassAnalysisMbdNhitCut(mbd_nhits_south, mbd_nhits_north)
      && PassAnalysisMbdChargeSumCutMC(mbd_charge_sum);
}

inline bool PassJetMbdTimingCut(double jet_mbd_dt)
{
  return jet_mbd_dt > jet_time_cut_low && jet_mbd_dt < jet_time_cut_high;
}

inline bool FailJetMbdTimingCut(double jet_mbd_dt)
{
  return !PassJetMbdTimingCut(jet_mbd_dt);
}

inline std::string JetMbdTimingCutLabel()
{
  return Form("%.0f < #Deltat < %.0f ns", jet_time_cut_low, jet_time_cut_high);
}

inline std::string JetMbdTimingCutLabelPlainT()
{
  return Form("%.0f < t < %.0f ns", jet_time_cut_low, jet_time_cut_high);
}

inline std::string JetMbdTimingOutsideCutLabel()
{
  return Form("#Deltat < %.0f || > %.0f ns", jet_time_cut_low, jet_time_cut_high);
}

inline std::string CorrTimingCutLabel()
{
  return Form("|t^{corr}_{subjet}| < %.0f ns", kSubJetMbdTimeCut);
}

inline std::string CorrTimingOutsideCutLabel()
{
  return Form("|t^{corr}_{subjet}| #geq %.0f ns", kSubJetMbdTimeCut);
}

inline bool passes_dijet_selection(const int nJets,
                                   const float* jet_e,
                                   const float* jet_phi)
{
  float maxe_lead = -1, maxe_sub = -1;
  int leadidx = -1, subidx = -1;
  for (int j = 0; j < nJets; ++j) {
    float e = jet_e[j];
    if (e > maxe_lead) {
      maxe_sub = maxe_lead; subidx = leadidx;
      maxe_lead = e;        leadidx = j;
    } else if (e > maxe_sub) {
      maxe_sub = e; subidx = j;
    }
  }
  if (leadidx < 0 || subidx < 0 || leadidx == subidx) return false;
  float dphi = std::abs(jet_phi[leadidx] - jet_phi[subidx]);
  if (dphi > M_PI) dphi = 2*M_PI - dphi;
  return (maxe_sub / maxe_lead > kXjCut) && (dphi > kDPhiCut);
}

#endif
