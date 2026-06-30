#ifndef basicplotutils_h
#define basicplotutils_h

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>
#include <TF1.h>
#include <TH1.h>
#include <TParameter.h>
#include <TString.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>

const int nCentBins=4;
double centbins[nCentBins+1]={0,20,40,60,80};
double mbdcharge_boundaries[nCentBins+1]={800, 80.3746, 47.2647, 26.1444, 12.8285};
double mbdcharge_boundaries_mc[nCentBins+1]={800, 80.4934, 47.2058, 25.9975, 12.3982};
std::string cent_str[nCentBins] = {"0-20%","20-40%","40-60%","60-80%"};
int color[nCentBins] = {kRed+2, kBlue-4, kGreen+2, kViolet-6};
int colorsys[nCentBins] = {kRed-10, kAzure-4, kGreen-10, kMagenta-10};


inline const char *DefaultMBMbdScaleFile()
{
   return "/gpfs/mnt/gpfs02/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/mb_mbd_scale_fit.root";
}

inline double GetMbdChargeSumScaleMC(const char *scale_file = DefaultMBMbdScaleFile())
{
   static TString cached_scale_file = "";
   static double cached_scale = 1.;

   if (cached_scale_file != scale_file) {
      cached_scale_file = scale_file;
      cached_scale = 1.;

      TFile *fscale = TFile::Open(scale_file, "READ");
      if (!fscale || fscale->IsZombie()) {
         std::cerr << "ERROR: cannot open MBD scale file " << scale_file << std::endl;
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

double cluster_phi_lowcut = 1.35;
double cluster_phi_highcut = 1.37;

float jet_phi_lowcut1 = -2.7;
float jet_phi_highcut1 = -2.4;
float jet_phi_lowcut2 = -1.85;
float jet_phi_highcut2 = -1.7;
float jet_phi_lowcut3 = 1.3;
float jet_phi_highcut3 = 1.46;

float jet_eta_cut1 = 0.42;
float jet_eta_cut2 = 0.43;
float jet_eta_cut3 = -0.43;

auto InBadJetRegion = [](float phi, float eta) -> bool
{
   if(phi > jet_phi_lowcut3 && phi < jet_phi_highcut3 && eta < jet_eta_cut3) return true;
   return false;
};

float vzcut = 60;
float cluster_eta_cut = 1.1;
float cluster_pt_cut = 10;

double isoemcalcut=5;
double isohcalcut=5;
double bdtcut = 0.05;

float jet_eta_cut = 0.7;
float jet_pt_cut_jettrig = 8;
float jet_pt_cut_MBtrig = 5;
float jet_energy_cut=5;
float jet_lead_pt_cut_jettrig = 8;
float jet_lead_pt_cut_MBtrig = 5;
float jet_time_cut_low = -7;
float jet_time_cut_high = 5;
constexpr float kSubJetMbdTimeCut = 2.0f;
constexpr float kSubJetMbdTimeCutBkgSys = 1.0f;

auto FillDphiXjg = [](TH1* h_dphi_, TH1* h_xjg_, float dphi, float xjg)
{
   h_dphi_->Fill(dphi);
   if(dphi > 7.*M_PI/8.) h_xjg_->Fill(xjg);
};

auto FindCentBin = [](float mbd_charge_sum) -> int
{
   for(int i=0; i<nCentBins; i++){
      if(mbd_charge_sum < mbdcharge_boundaries[i] && mbd_charge_sum >= mbdcharge_boundaries[i+1]) return i;
   }
   return -1;
};

auto FindCentBinMC = [](float mbd_charge_sum) -> int
{
   const double mbd_charge_sum_scaled = mbd_charge_sum * GetMbdChargeSumScaleMC();
   for(int i=0; i<nCentBins; i++){
      if(mbd_charge_sum_scaled < mbdcharge_boundaries_mc[i] && mbd_charge_sum_scaled >= mbdcharge_boundaries_mc[i+1]) return i;
   }
   return -1;
};

double Ncoll[nCentBins] = {22.49 , 12.16, 6.02, 2.92};

constexpr double kOOUncorrectedLumiPbInv = 52.423886e-03;
constexpr double kOOInelasticCrossSectionMb = 1150.0;
constexpr double kOOMbdTriggerEfficiency = 0.914;
constexpr double kOOMbdVzNhitFraction = 0.920359;
constexpr double kPpInelasticCrossSectionMb = 42.0;
constexpr double kPbPerMb = 1.0e9;
constexpr double kOOTotalLumiPbInv = kOOUncorrectedLumiPbInv * kOOMbdVzNhitFraction;
constexpr double kOOMbdVisibleCrossSectionMb = kOOInelasticCrossSectionMb * kOOMbdTriggerEfficiency;
constexpr double kOOVisibleEventsMB = kOOUncorrectedLumiPbInv * kOOMbdVisibleCrossSectionMb * kPbPerMb;
constexpr double kOOEventsMB = kOOVisibleEventsMB / kOOMbdTriggerEfficiency * kOOMbdVzNhitFraction;
constexpr double kOOCentralFraction = 0.2;
constexpr double kJetEtaAcceptance = 1.4;
constexpr double kOOJetTriggerScale = 256.0;
constexpr double kNcollInclusive = 11.017;

inline double OOSampledEventsForSelection(const int isel)
{
   return (isel == 0) ? kOOEventsMB : kOOEventsMB * kOOCentralFraction;
}

inline double OOTaaPbInvForSelection(const int isel)
{
   const double ncoll = (isel == 0) ? kNcollInclusive : Ncoll[isel - 1];
   return ncoll / (kPpInelasticCrossSectionMb * kPbPerMb);
}

inline double OOCrossSectionNormForSelection(const int isel)
{
   return (isel == 0)
       ? kOOTotalLumiPbInv * kOOJetTriggerScale
       : kOOTotalLumiPbInv * kOOJetTriggerScale * kOOCentralFraction;
}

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

double ptbinjet_jettrig[] = {16,19,24,27,30,37,44,51,62,75};
//double ptbinjet_calib_jettrig[] = {19,24,30,37,44,51,62,75};
double ptbinjet_calib_jettrig[] = {16, 19, 24, 30, 36, 43, 51, 60};
int n_ptbinjet_jettrig = sizeof(ptbinjet_jettrig)/sizeof(double) - 1;
int n_ptbinjet_jettrig_calib = sizeof(ptbinjet_calib_jettrig)/sizeof(double) - 1;
double ptbinjet_calib_fine[] = {
  19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30,
  31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42,
  43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54,
  55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66,
  67, 68, 69, 70, 71
};
int n_ptbinjet_calib_fine = sizeof(ptbinjet_calib_fine)/sizeof(double) - 1;

//double ptbinjet_truth[] = {14,19,24,28,33,40,47,54,63,75};
double ptbinjet_truth[] = {11, 15, 19, 24, 30, 36, 43, 51, 60, 70};
int n_ptbinjet_truth = sizeof(ptbinjet_truth)/sizeof(double) - 1;

double ptbinjet_MBtrig[] = {10,13,16,20,25,30,35};
double ptbinjet_calib_MBtrig[] = {13,16,20,25,30,35,40};
int n_ptbinjet_MBtrig = sizeof(ptbinjet_MBtrig)/sizeof(double) - 1;
int n_ptbinjet_MBtrig_calib = sizeof(ptbinjet_calib_MBtrig)/sizeof(double) - 1;

double rcp_ncoll_unc_6080[]= {0.219/7.711, 0.075/4.168, 0.035/2.063};
double rcp_ncoll_unc_4060[]= {0.115/3.738, 0.027/2.020};
double ncoll_unc[] = {0.94/22.49, 0.66/12.16, 0.33/6.02, 0.15/2.92};
double oo_inclusive_cross_section_unc = 0.037;

double pplumiuncdown = 0.0913;
double pplumiuncup = 0.0674;

//=============================================================
//For pp only
//=============================================================
double ptbinjet_calib_jettrig_pp[] = {19, 24, 30, 36, 43, 51, 60, 70, 81, 94};
int n_ptbinjet_calib_jettrig_pp = sizeof(ptbinjet_calib_jettrig_pp)/sizeof(double) - 1;
double ptbinjet_truth_pp[] = {7, 11, 15, 19, 24, 30, 36, 43, 51, 60, 70, 81, 94};
int n_ptbinjet_truth_pp = sizeof(ptbinjet_truth_pp)/sizeof(double) - 1;

float get_emcal_mineta_zcorrected(float zvertex) {
  float minz_EM = -130.23;
  float radius_EM = 93.5;
  float z = minz_EM - zvertex;
  float eta_zcorrected = asinh(z / (float)radius_EM);
  return eta_zcorrected;
};

float get_emcal_maxeta_zcorrected(float zvertex) {
  float maxz_EM = 130.23;
  float radius_EM = 93.5;
  float z = maxz_EM - zvertex;
  float eta_zcorrected = asinh(z / (float)radius_EM);
  return eta_zcorrected;
};

float get_ihcal_mineta_zcorrected(float zvertex) {
  float minz_IH = -170.299;
  float radius_IH = 127.503;
  float z = minz_IH - zvertex;
  float eta_zcorrected = asinh(z / (float)radius_IH);
  return eta_zcorrected;
};

float get_ihcal_maxeta_zcorrected(float zvertex) {
  float maxz_IH = 170.299;
  float radius_IH = 127.503;
  float z = maxz_IH - zvertex;
  float eta_zcorrected = asinh(z / (float)radius_IH);
  return eta_zcorrected;
};

float get_ohcal_mineta_zcorrected(float zvertex) {
  float minz_OH = -301.683;
  float radius_OH = 225.87;
  float z = minz_OH - zvertex;
  float eta_zcorrected = asinh(z / (float)radius_OH);
  return eta_zcorrected;
};

float get_ohcal_maxeta_zcorrected(float zvertex) {
  float maxz_OH = 301.683;
  float radius_OH = 225.87;
  float z = maxz_OH - zvertex;
  float eta_zcorrected = asinh(z / (float)radius_OH);
  return eta_zcorrected;
};

bool check_bad_jet_eta(float jet_eta, float zvertex, float jet_radius) {
  float emcal_mineta = get_emcal_mineta_zcorrected(zvertex);
  float emcal_maxeta = get_emcal_maxeta_zcorrected(zvertex);
  float ihcal_mineta = get_ihcal_mineta_zcorrected(zvertex);
  float ihcal_maxeta = get_ihcal_maxeta_zcorrected(zvertex);
  float ohcal_mineta = get_ohcal_mineta_zcorrected(zvertex);
  float ohcal_maxeta = get_ohcal_maxeta_zcorrected(zvertex);
  float minlimit = emcal_mineta;
  if (ihcal_mineta > minlimit) minlimit = ihcal_mineta;
  if (ohcal_mineta > minlimit) minlimit = ohcal_mineta;
  float maxlimit = emcal_maxeta;
  if (ihcal_maxeta < maxlimit) maxlimit = ihcal_maxeta;
  if (ohcal_maxeta < maxlimit) maxlimit = ohcal_maxeta;
  minlimit += jet_radius;
  maxlimit -= jet_radius;
  return jet_eta < minlimit || jet_eta > maxlimit;
};

static constexpr double kAdditionalJERSmear = 0.104;

static const int   kJetTrigBit  = 22;
static const float kEtaCut      = 0.7;
static const float kEnergyCut   = 5;
static const int   kMaxNJets    = 9;
static const float kTimeCut     = 6;
static const float kDTimeCut    = 3;
static const float kXjCut       = 0.2;
static const float kDPhiCut     = 3.*M_PI/4;

#endif 
