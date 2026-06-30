#ifndef PPANALYSIS_BASICPLOTUTILS_H
#define PPANALYSIS_BASICPLOTUTILS_H

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>

#include "TF1.h"
#include "TFile.h"

float vzcut = 60;
float jet_eta_cut = 0.7;
float jet_pt_cut_jettrig = 8;
float jet_pt_cut_MBtrig = 5;
constexpr double kJetEtaAcceptance = 1.4;

// Keep ppAnalysis binning aligned with the main O+O analysis.
double ptbinjet_jettrig[] = {16, 19, 24, 27, 30, 37, 44, 51, 62, 75};
double ptbinjet_calib_jettrig[] = {16, 19, 24, 30, 36, 43, 51, 60, 70};
int n_ptbinjet_jettrig = sizeof(ptbinjet_jettrig) / sizeof(double) - 1;
int n_ptbinjet_jettrig_calib = sizeof(ptbinjet_calib_jettrig) / sizeof(double) - 1;

double ptbinjet_calib_fine[] = {
    16, 19, 21, 24, 27, 30, 33, 36, 39, 43, 47, 51, 55, 60, 65, 70};
int n_ptbinjet_calib_fine = sizeof(ptbinjet_calib_fine) / sizeof(double) - 1;

double ptbinjet_truth[] = {11, 15, 19, 24, 30, 36, 43, 51, 60, 70, 81};
int n_ptbinjet_truth = sizeof(ptbinjet_truth) / sizeof(double) - 1;
static constexpr double kAdditionalJERSmear = 0.104;

// pp final-spectra normalization. L_int from Lumi/60cmlumi_15mrad_ge51093.list,
// Bit22Corr total (already corrected for livetime, prescale, etc.).
constexpr double kPpTotalLumiPbInv = 21.27728;

inline const char* OOInSituJESFile()
{
   return "/sphenix/user/samfred/projects/gammajet/funcs/funcs_insitu.root";
}

inline const char* OOInSituJESFunctionName()
{
   return "insitu_R04";
}

inline TF1* GetOOInSituJESFunction()
{
   static TF1* cached_function = nullptr;
   static bool attempted_load = false;
   if (attempted_load) return cached_function;

   attempted_load = true;
   std::unique_ptr<TFile> fin(TFile::Open(OOInSituJESFile(), "READ"));
   if (!fin || fin->IsZombie()) {
      std::cerr << "WARNING: cannot open O+O in-situ JES file " << OOInSituJESFile() << std::endl;
      return nullptr;
   }

   TF1* func = dynamic_cast<TF1*>(fin->Get(OOInSituJESFunctionName()));
   if (!func) {
      std::cerr << "WARNING: missing TF1 " << OOInSituJESFunctionName()
                << " in " << OOInSituJESFile() << std::endl;
      return nullptr;
   }

   cached_function = static_cast<TF1*>(func->Clone("insitu_R04_cached"));
   return cached_function;
}

inline double ApplyOOInSituJESCorrection(const double pt)
{
   if (!(pt > 0.0) || !std::isfinite(pt)) return pt;

   TF1* jes_func = GetOOInSituJESFunction();
   if (!jes_func) return pt;

   const double eval_pt = std::max(jes_func->GetXmin(), std::min(pt, jes_func->GetXmax()));
   const double response = jes_func->Eval(eval_pt);
   if (!(response > 0.0) || !std::isfinite(response)) return pt;

   const double corrected_pt = pt / response;
   return (corrected_pt > 0.0 && std::isfinite(corrected_pt)) ? corrected_pt : pt;
}

#endif
