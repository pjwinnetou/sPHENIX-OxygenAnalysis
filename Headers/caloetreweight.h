#ifndef caloetreweight_h
#define caloetreweight_h

#include <cstdlib>
#include <iostream>

#include <TFile.h>
#include <TF1.h>
#include <TH1D.h>
#include <TParameter.h>
#include <TString.h>

inline const char *DefaultMBCaloScaleFile()
{
  return "/gpfs/mnt/gpfs02/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/mb_calo_scale_fit.root";
}

inline double GetTotalCaloETScaleFactor(const char *scale_file = DefaultMBCaloScaleFile())
{
  static TString cached_scale_file = "";
  static double cached_scale = 1.;

  if (cached_scale_file != scale_file) {
    cached_scale_file = scale_file;
    cached_scale = 1.;

    TFile *fscale = TFile::Open(scale_file, "READ");
    if (!fscale || fscale->IsZombie()) {
      std::cerr << "ERROR: cannot open calo scale file " << scale_file << std::endl;
      if (fscale) fscale->Close();
      std::exit(1);
    }

    TParameter<double> *best_scale =
        dynamic_cast<TParameter<double> *>(fscale->Get("best_scale_value"));
    if (!best_scale) {
      std::cerr << "ERROR: missing best_scale_value in " << scale_file << std::endl;
      fscale->Close();
      std::exit(1);
    }

    cached_scale = best_scale->GetVal();
    fscale->Close();
  }

  return cached_scale;
}

inline double gettotalcaloetreweight(double totalcalo_et,
                                     const char *weight_file = DefaultMBCaloScaleFile(),
                                     bool apply_calo_scale = true)
{
  static TString cached_weight_file = "";
  static TH1D *r_best_calo = nullptr;
  static TF1 *f_ratio_best = nullptr;
  static double ratio_fit_switch = 180.;
  static bool load_failed = false;

  const double totalcalo_et_for_weight = apply_calo_scale
      ? totalcalo_et * GetTotalCaloETScaleFactor(weight_file)
      : totalcalo_et;

  if (!r_best_calo || !f_ratio_best || cached_weight_file != weight_file) {
    if (r_best_calo) {
      delete r_best_calo;
      r_best_calo = nullptr;
    }
    if (f_ratio_best) {
      delete f_ratio_best;
      f_ratio_best = nullptr;
    }

    cached_weight_file = weight_file;
    load_failed = false;

    TFile *fscale = TFile::Open(weight_file, "READ");
    if (!fscale || fscale->IsZombie()) {
      std::cerr << "ERROR: cannot open " << weight_file << std::endl;
      if (fscale) fscale->Close();
      load_failed = true;
      return 0.;
    }

    TH1D *r_best_tmp = dynamic_cast<TH1D *>(fscale->Get("r_best_calo"));
    TF1 *f_ratio_tmp = dynamic_cast<TF1 *>(fscale->Get("f_ratio_best"));
    TParameter<double> *ratio_fit_switch_param =
        dynamic_cast<TParameter<double> *>(fscale->Get("ratio_fit_switch"));

    if (!r_best_tmp || !f_ratio_tmp) {
      std::cerr << "ERROR: missing eT reweight objects in " << weight_file << std::endl;
      fscale->Close();
      load_failed = true;
      return 0.;
    }

    r_best_calo = static_cast<TH1D *>(r_best_tmp->Clone("r_best_calo_cached"));
    f_ratio_best = static_cast<TF1 *>(f_ratio_tmp->Clone("f_ratio_best_cached"));
    ratio_fit_switch = ratio_fit_switch_param ? ratio_fit_switch_param->GetVal() : 180.;

    r_best_calo->SetDirectory(nullptr);
    fscale->Close();
  }

  if (load_failed || !r_best_calo || !f_ratio_best) return 0.;

  const double w_calo = (totalcalo_et_for_weight < ratio_fit_switch)
      ? r_best_calo->GetBinContent(r_best_calo->FindBin(totalcalo_et_for_weight))
      : f_ratio_best->Eval(totalcalo_et_for_weight);

  return (w_calo > 0.) ? w_calo : 1.;
}

#endif
