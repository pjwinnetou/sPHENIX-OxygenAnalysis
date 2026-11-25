#include <iostream>
#include <vector>
#include <cmath>
#include <map>
#include <memory>
#include <sys/wait.h>
#include <unistd.h>
#include "TSystem.h"
#include "TEfficiency.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"

using namespace std;

namespace {
struct RunMeanStats {
    double time_sum = 0.0;
    double time_sq_sum = 0.0;
    int count = 0;
};

struct RunFractionStats {
    int total = 0;
    int selected = 0;
};

std::unique_ptr<TF1> load_timing_shift_fit(const bool isMB, const char* rSuffix)
{
    const char* trigger_str = isMB ? "MB" : "jet12";
    std::unique_ptr<TFile> fin(TFile::Open(Form("../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_%s.root", trigger_str), "READ"));
    if (!fin || fin->IsZombie()) return nullptr;

    TF1* fit = static_cast<TF1*>(fin->Get(Form("f_timing_shift_dijet1_%s", rSuffix)));
    if (!fit) return nullptr;

    return std::unique_ptr<TF1>(static_cast<TF1*>(fit->Clone(Form("f_timing_shift_dijet1_%s_basic_hists", rSuffix))));
}
}

static std::string MakeBasicHistsJets_output_name(bool isMC, bool isMB, bool applyDijetCut,
                                                  bool applyEmcalFracCut, bool applyEmcalFracCutNoUpper,
                                                  bool applyTimeShiftCorrection)
{
    const char* emfrac_suffix = applyEmcalFracCutNoUpper ? "_emfracgt015"
                                                         : (applyEmcalFracCut ? "_emfraccut" : "");
    const std::string output_suffix = std::string(emfrac_suffix) + (applyTimeShiftCorrection ? "" : "_notimeshift");
    return Form("histjet_isMC%d_isMB%d_dijet%d%s.root", isMC, isMB, applyDijetCut, output_suffix.c_str());
}

static void MakeBasicHistsJets_thread(bool isMC, bool isMB, bool applyDijetCut,
                                      bool applyEmcalFracCut, bool applyEmcalFracCutNoUpper,
                                      bool applyTimeShiftCorrection,
                                      Long64_t start, Long64_t end, int thread)
{
    gStyle->SetOptStat(0);
    const double compare_pt_min = 18.0;
    const double timing_frac_pt_bins[] = {19, 25, 30, 40, 50, 60, 70};
    const int n_timing_frac_pt_bins = sizeof(timing_frac_pt_bins)/sizeof(double) - 1;
    std::string trigger_str = (isMB) ? "MB" : "jet12";
    const float jet_lead_pt_cut = (isMB) ? jet_lead_pt_cut_MBtrig : jet_lead_pt_cut_jettrig;

    TFile *f = TFile::Open(Form("../Skimmer/outree_skimjet_data_trigger_%s_merged.root", trigger_str.c_str()));
    if(!f || f->IsZombie()){
        std::cerr << "Error: failed to open input skim for trigger " << trigger_str << std::endl;
        return;
    }

    // Per-R timing-shift fits (data only)
    std::unique_ptr<TF1> f_timing_shift[kNR];
    if(!isMC && applyTimeShiftCorrection){
        for(int r=0; r<kNR; ++r){
            f_timing_shift[r] = load_timing_shift_fit(isMB, kJetRSuffix[r]);
            if(!f_timing_shift[r]){
                std::cerr << "Error: failed to load timing-shift fit for trigger "
                          << trigger_str << " " << kJetRSuffix[r] << std::endl;
                f->Close();
                return;
            }
        }
    }

    std::string output_name = MakeBasicHistsJets_output_name(isMC, isMB, applyDijetCut, applyEmcalFracCut,
                                                             applyEmcalFracCutNoUpper, applyTimeShiftCorrection);
    output_name.insert(output_name.find(".root"), Form("_thread%d", thread));
    TFile *wf = new TFile(output_name.c_str(), "recreate");
    TTree *t = (TTree*)f->Get("tree");
    if(!t){
        std::cerr << "Error: tree not found in input skim for trigger " << trigger_str << std::endl;
        f->Close();
        wf->Close();
        return;
    }
    jettreesetup(t, isMC);

    TH1D* h_vz = new TH1D("h_vz","",76,-152,152);
    TH1D* h_centbin = new TH1D("h_centbin","",101,-0.5,100.5);
    TH1D* h_mbd_charge_sum = new TH1D("h_mbd_charge_sum","",100,0,500);
    TH1D* h_mbd_charge_sum_cent[nCentBins];
    TH2D* h_mbd_charge_sum_vs_centbin = new TH2D("h_mbd_charge_sum_vs_centbin","",101,-0.5,100.5,100,0,500);
    TH1D* h_mbd_mean_time = new TH1D("h_mbd_mean_time","",100,-25,25);
    TH1D* h_totalcalo_et = new TH1D("h_totalcalo_et","",120,0,600);
    TH1D* h_totalcalo_et_cent[nCentBins];
    TH2D* h_mbd_mean_time_vs_run = new TH2D("h_mbd_mean_time_vs_run","",401,82349.5,82750.5,100,-25,25);
    TH1D* h_run_events_total   = new TH1D("h_run_events_total","",401,82349.5,82750.5);
    TH1D* h_run_events_central = new TH1D("h_run_events_central","",401,82349.5,82750.5);

    double *ptbinjet = (isMB) ? ptbinjet_MBtrig : ptbinjet_jettrig;
    double *ptbinjet_calib = (isMB) ? ptbinjet_calib_MBtrig : ptbinjet_calib_jettrig;
    int n_ptbinjet = (isMB) ? n_ptbinjet_MBtrig : n_ptbinjet_jettrig;
    int n_ptbinjet_calib = (isMB) ? n_ptbinjet_MBtrig_calib : n_ptbinjet_jettrig_calib;

    TH1D *h_sub_jet_time[kNR];
    TH1D *h_sub_jet_time_cent[kNR][nCentBins];
    TH1D *h_sub_jet_pt[kNR];
    TH1D *h_sub_jet_eta[kNR];
    TH1D *h_sub_jet_phi[kNR];
    TH2D *h_sub_jet_eta_phi[kNR];
    TH2D *h_sub_jet_mbd_time_vs_leading_jet_time[kNR];
    TH2D *h_sub_jet_mbd_time_vs_leading_jet_mbd_time[kNR];
    TH1D *h_sub_jet_mbd_time[kNR];
    TH1D *h_sub_jet_mbd_time_cent[kNR][nCentBins];
    const bool do_corrected_mbd_time_hists = (!isMC && applyTimeShiftCorrection);
    TH1D *h_sub_jet_mbd_time_corrected[kNR] = {nullptr};
    TH1D *h_sub_jet_mbd_time_corrected_cent[kNR][nCentBins] = {{nullptr}};
    TH1D *h_sub_jet_mbd_time_corrected_nodijet_ptbin[kNR][8] = {{nullptr}};
    TH1D *h_sub_jet_mbd_time_corrected_nodijet_ptbin_cent[kNR][8][nCentBins] = {{{nullptr}}};
    TH1D *h_sub_jet_mbd_time_emcalfracgt015[kNR];
    TH1D *h_sub_jet_mbd_time_emcalfracgt015_cent[kNR][nCentBins];
    TH1D *h_sub_jet_mbd_time_pt40_nodijet[kNR];
    TH1D *h_sub_jet_mbd_time_pt40_nodijet_cent[kNR][nCentBins];
    TH1D *h_sub_jet_mbd_time_nodijet_ptbin[kNR][8];
    TH1D *h_sub_jet_mbd_time_nodijet_ptbin_cent[kNR][8][nCentBins];
    TH1D *h_sub_jet_mbd_time_lowemfraconly_ptbin[kNR][8];
    TH1D *h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[kNR][8][nCentBins];
    TH1D *h_sub_jet_emcalfrac_ptbin[kNR][8];
    TH1D *h_sub_jet_emcalfrac_ptbin_cent[kNR][8][nCentBins];
    TH1D *h_sub_jet_emcalfrac_timecut_ptbin[kNR][8];
    TH1D *h_sub_jet_emcalfrac_timecut_ptbin_cent[kNR][8][nCentBins];
    TH1D *h_sub_jet_timing_frac_pt_denom[kNR];
    TH1D *h_sub_jet_timing_frac_pt_num[kNR];
    TH1D *h_sub_jet_timing_frac_pt_denom_emcalfracgt015[kNR];
    TH1D *h_sub_jet_timing_frac_pt_num_emcalfracgt015[kNR];
    TH1D *h_sub_jet_timing_frac_pt_denom_cent[kNR][nCentBins];
    TH1D *h_sub_jet_timing_frac_pt_num_cent[kNR][nCentBins];
    TH1D *h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[kNR][nCentBins];
    TH1D *h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[kNR][nCentBins];
    TH2D *h_sub_jet_time_vs_mbd_time[kNR];
    TH2D *h_sub_jet_time_vs_mbd_time_bkgrm[kNR];
    TH1D *h_sub_jet_time_leading_all[kNR];
    TH1D *h_sub_jet_time_leading_dijetcut[kNR];

    TH1D *h_sub_jet_pt_bkgrm[kNR];
    TH1D *h_sub_jet_time_bkgrm[kNR];
    TH1D *h_sub_jet_time_bkgrm_mbdtimecut[kNR];
    TH1D *h_sub_jet_time_bkgrm_mbdtimeout[kNR];
    TH1D *h_sub_jet_mbd_time_bkgrm_mbdtimecut[kNR];
    TH1D *h_sub_jet_mbd_time_bkgrm_mbdtimeout[kNR];
    TH2D *h_sub_jet_time_vs_run[kNR];
    TH2D *h_sub_jet_time_dijet_vs_run[kNR];
    TH2D *h_sub_jet_time_sideband_vs_run[kNR];
    TH2D *h_sub_jet_time_sideband_low_vs_run[kNR];
    TH2D *h_sub_jet_time_sideband_high_vs_run[kNR];
    TH2D *h_sub_jet_eta_phi_bkgrm[kNR];
    TH1D *h_sub_jet_pt_bkgrm_timecut[kNR];
    TH1D *h_sub_jet_pt_calib_bkgrm_timecut[kNR];
    TH2D *h_sub_jet_eta_pt_bkgrm_timecut[kNR];
    TH1D *h_sub_jet_eta_bkgrm_timecut[kNR];
    TH1D *h_compare_all_sub_jet_pt_calib[kNR];
    TH1D *h_compare_all_sub_jet_eta[kNR];

    TH1D *h_xj_sub[kNR];
    TH1D *h_dphi_sub[kNR];

    TH1D *h_sub_jet_pt_cent[kNR][nCentBins];
    TH1D *h_sub_jet_pt_calib_cent[kNR][nCentBins];
    TH1D *h_sub_jet_pt_calib_fine_cent[kNR][nCentBins];
    TH1D *h_sub_jet_pt_calib_cent_all[kNR];
    TH1D *h_sub_jet_pt_calib_fine_cent_all[kNR];
    TH1D *h_leading_sub_jet_eta_bkgrm_timecut[kNR];
    TH1D *h_leading_sub_jet_pt_calib_bkgrm_timecut[kNR];
    TH1D *h_leading_sub_jet_eta_bkgrm_timecut_cent[kNR][nCentBins];
    TH1D *h_leading_sub_jet_pt_calib_bkgrm_timecut_cent[kNR][nCentBins];
    TH1D *h_compare_all_sub_jet_pt_calib_cent[kNR][nCentBins];
    TH1D *h_compare_all_sub_jet_eta_cent[kNR][nCentBins];

    for(int ic=0; ic<nCentBins; ic++){
        h_mbd_charge_sum_cent[ic] = new TH1D(Form("h_mbd_charge_sum_cent_%d",ic),"",100,0,500);
        h_totalcalo_et_cent[ic]   = new TH1D(Form("h_totalcalo_et_cent_%d",ic),"",120,0,600);
    }

    for(int r=0; r<kNR; ++r){
        const char* rs = kJetRSuffix[r];
        h_sub_jet_time[r] = new TH1D(Form("h_sub_jet_time_%s", rs),"",400,-90,115);
        h_sub_jet_pt[r]   = new TH1D(Form("h_sub_jet_pt_%s", rs),"",100,0,100);
        h_sub_jet_eta[r]  = new TH1D(Form("h_sub_jet_eta_%s", rs),"",100,-1.1,1.1);
        h_sub_jet_phi[r]  = new TH1D(Form("h_sub_jet_phi_%s", rs),"",100,-TMath::Pi(),TMath::Pi());
        h_sub_jet_eta_phi[r] = new TH2D(Form("h_sub_jet_eta_phi_%s", rs),"",100,-1.1,1.1,100,-TMath::Pi(),TMath::Pi());
        h_sub_jet_mbd_time_vs_leading_jet_time[r]     = new TH2D(Form("h_sub_jet_mbd_time_vs_leading_jet_time_%s", rs),"",400,-90,115,400,-90,115);
        h_sub_jet_mbd_time_vs_leading_jet_mbd_time[r] = new TH2D(Form("h_sub_jet_mbd_time_vs_leading_jet_mbd_time_%s", rs),"",400,-90,115,400,-90,115);
        h_sub_jet_mbd_time[r] = new TH1D(Form("h_sub_jet_mbd_time_%s", rs),"",400,-90,115);
        if(do_corrected_mbd_time_hists){
            h_sub_jet_mbd_time_corrected[r] = new TH1D(Form("h_sub_jet_mbd_time_corrected_%s", rs),"",400,-90,115);
        }
        h_sub_jet_mbd_time_emcalfracgt015[r]  = new TH1D(Form("h_sub_jet_mbd_time_emcalfracgt015_%s", rs),"",400,-90,115);
        h_sub_jet_mbd_time_pt40_nodijet[r]    = new TH1D(Form("h_sub_jet_mbd_time_pt40_nodijet_%s", rs),"",400,-90,115);
        h_sub_jet_timing_frac_pt_denom[r]     = new TH1D(Form("h_sub_jet_timing_frac_pt_denom_%s", rs),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
        h_sub_jet_timing_frac_pt_num[r]       = new TH1D(Form("h_sub_jet_timing_frac_pt_num_%s", rs),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
        h_sub_jet_timing_frac_pt_denom_emcalfracgt015[r] = new TH1D(Form("h_sub_jet_timing_frac_pt_denom_emcalfracgt015_%s", rs),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
        h_sub_jet_timing_frac_pt_num_emcalfracgt015[r]   = new TH1D(Form("h_sub_jet_timing_frac_pt_num_emcalfracgt015_%s", rs),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
        h_sub_jet_time_vs_mbd_time[r]       = new TH2D(Form("h_sub_jet_time_vs_mbd_time_%s", rs),"",100,-20,20,100,-90,115);
        h_sub_jet_time_vs_mbd_time_bkgrm[r]   = new TH2D(Form("h_sub_jet_time_vs_mbd_time_bkgrm_%s", rs),"",100,-20,20,100,-90,115);
        h_sub_jet_time_leading_all[r]     = new TH1D(Form("h_sub_jet_time_leading_all_%s", rs),"",400,-90,115);
        h_sub_jet_time_leading_dijetcut[r]    = new TH1D(Form("h_sub_jet_time_leading_dijetcut_%s", rs),"",400,-90,115);
        h_sub_jet_pt_bkgrm[r]                 = new TH1D(Form("h_sub_jet_pt_bkgrm_%s", rs),"",100,0,100);
        h_sub_jet_time_bkgrm[r]         = new TH1D(Form("h_sub_jet_time_bkgrm_%s", rs),"",400,-90,115);
        h_sub_jet_time_bkgrm_mbdtimecut[r]    = new TH1D(Form("h_sub_jet_time_bkgrm_mbdtimecut_%s", rs),"",400,-90,115);
        h_sub_jet_time_bkgrm_mbdtimeout[r]    = new TH1D(Form("h_sub_jet_time_bkgrm_mbdtimeout_%s", rs),"",400,-90,115);
        h_sub_jet_mbd_time_bkgrm_mbdtimecut[r]= new TH1D(Form("h_sub_jet_mbd_time_bkgrm_mbdtimecut_%s", rs),"",400,-90,115);
        h_sub_jet_mbd_time_bkgrm_mbdtimeout[r]= new TH1D(Form("h_sub_jet_mbd_time_bkgrm_mbdtimeout_%s", rs),"",400,-90,115);
        h_sub_jet_time_vs_run[r]              = new TH2D(Form("h_sub_jet_time_vs_run_%s", rs),"",401,82349.5,82750.5,100,-90,115);
        h_sub_jet_time_dijet_vs_run[r]        = new TH2D(Form("h_sub_jet_time_dijet_vs_run_%s", rs),"",401,82349.5,82750.5,100,-90,115);
        h_sub_jet_time_sideband_vs_run[r]     = new TH2D(Form("h_sub_jet_time_sideband_vs_run_%s", rs),"",401,82349.5,82750.5,120,-90,150);
        h_sub_jet_time_sideband_low_vs_run[r] = new TH2D(Form("h_sub_jet_time_sideband_low_vs_run_%s", rs),"",401,82349.5,82750.5,120,-90,150);
        h_sub_jet_time_sideband_high_vs_run[r]= new TH2D(Form("h_sub_jet_time_sideband_high_vs_run_%s", rs),"",401,82349.5,82750.5,120,-90,150);
        h_sub_jet_eta_phi_bkgrm[r]            = new TH2D(Form("h_sub_jet_eta_phi_bkgrm_%s", rs),"",100,-1.1,1.1,100,-TMath::Pi(),TMath::Pi());
        h_sub_jet_pt_bkgrm_timecut[r]         = new TH1D(Form("h_sub_jet_pt_bkgrm_timecut_%s", rs),"",100,0,100);
        h_sub_jet_pt_calib_bkgrm_timecut[r]   = new TH1D(Form("h_sub_jet_pt_calib_bkgrm_timecut_%s", rs),"",100,0,100);
        h_sub_jet_eta_pt_bkgrm_timecut[r]     = new TH2D(Form("h_sub_jet_eta_pt_bkgrm_timecut_%s", rs),"",7,-0.7,0.7,n_ptbinjet_jettrig_calib,ptbinjet_calib_jettrig);
        h_sub_jet_eta_bkgrm_timecut[r]        = new TH1D(Form("h_sub_jet_eta_bkgrm_timecut_%s", rs),"",22,-1.1,1.1);
        h_compare_all_sub_jet_pt_calib[r]     = new TH1D(Form("h_compare_all_sub_jet_pt_calib_%s", rs),"",100,0,100);
        h_compare_all_sub_jet_eta[r]          = new TH1D(Form("h_compare_all_sub_jet_eta_%s", rs),"",22,-1.1,1.1);
        h_xj_sub[r]             = new TH1D(Form("h_xj_sub_%s", rs),"",100,0,4);
        h_dphi_sub[r]          = new TH1D(Form("h_dphi_sub_%s", rs),"",50,0,TMath::Pi());

        h_sub_jet_pt_calib_cent_all[r]        = new TH1D(Form("h_sub_jet_pt_calib_cent_all_%s", rs),"",n_ptbinjet_calib,ptbinjet_calib);
        h_sub_jet_pt_calib_fine_cent_all[r]   = new TH1D(Form("h_sub_jet_pt_calib_fine_cent_all_%s", rs),"",n_ptbinjet_calib_fine,ptbinjet_calib_fine);
        h_leading_sub_jet_eta_bkgrm_timecut[r]    = new TH1D(Form("h_leading_sub_jet_eta_bkgrm_timecut_%s", rs),"",22,-1.1,1.1);
        h_leading_sub_jet_pt_calib_bkgrm_timecut[r] = new TH1D(Form("h_leading_sub_jet_pt_calib_bkgrm_timecut_%s", rs),"",100,0,100);

        for(int ic=0; ic<nCentBins; ic++){
            h_sub_jet_time_cent[r][ic]     = new TH1D(Form("h_sub_jet_time_cent_%d_%s",ic,rs),"",400,-90,115);
            h_sub_jet_mbd_time_cent[r][ic] = new TH1D(Form("h_sub_jet_mbd_time_cent_%d_%s",ic,rs),"",400,-90,115);
            if(do_corrected_mbd_time_hists){
                h_sub_jet_mbd_time_corrected_cent[r][ic] = new TH1D(Form("h_sub_jet_mbd_time_corrected_cent_%d_%s",ic,rs),"",400,-90,115);
            }
            h_sub_jet_mbd_time_emcalfracgt015_cent[r][ic] = new TH1D(Form("h_sub_jet_mbd_time_emcalfracgt015_cent_%d_%s",ic,rs),"",400,-90,115);
            h_sub_jet_mbd_time_pt40_nodijet_cent[r][ic]   = new TH1D(Form("h_sub_jet_mbd_time_pt40_nodijet_cent_%d_%s",ic,rs),"",400,-90,115);
            h_sub_jet_timing_frac_pt_denom_cent[r][ic]    = new TH1D(Form("h_sub_jet_timing_frac_pt_denom_cent_%d_%s",ic,rs),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
            h_sub_jet_timing_frac_pt_num_cent[r][ic]      = new TH1D(Form("h_sub_jet_timing_frac_pt_num_cent_%d_%s",ic,rs),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
            h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[r][ic] = new TH1D(Form("h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent_%d_%s",ic,rs),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
            h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[r][ic]   = new TH1D(Form("h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent_%d_%s",ic,rs),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
            h_sub_jet_pt_cent[r][ic]              = new TH1D(Form("h_sub_jet_pt_cent_%d_%s",ic,rs),"",n_ptbinjet,ptbinjet);
            h_sub_jet_pt_calib_cent[r][ic]        = new TH1D(Form("h_sub_jet_pt_calib_cent_%d_%s",ic,rs),"",n_ptbinjet_calib,ptbinjet_calib);
            h_sub_jet_pt_calib_fine_cent[r][ic]   = new TH1D(Form("h_sub_jet_pt_calib_fine_cent_%d_%s",ic,rs),"",n_ptbinjet_calib_fine,ptbinjet_calib_fine);
            h_leading_sub_jet_eta_bkgrm_timecut_cent[r][ic]    = new TH1D(Form("h_leading_sub_jet_eta_bkgrm_timecut_cent%d_%s",ic,rs),"",22,-1.1,1.1);
            h_leading_sub_jet_pt_calib_bkgrm_timecut_cent[r][ic] = new TH1D(Form("h_leading_sub_jet_pt_calib_bkgrm_timecut_cent%d_%s",ic,rs),"",100,0,100);
            h_compare_all_sub_jet_pt_calib_cent[r][ic] = new TH1D(Form("h_compare_all_sub_jet_pt_calib_cent_%d_%s",ic,rs),"",100,0,100);
            h_compare_all_sub_jet_eta_cent[r][ic]      = new TH1D(Form("h_compare_all_sub_jet_eta_cent_%d_%s",ic,rs),"",22,-1.1,1.1);
        }
        for(int ipt=0; ipt<n_timing_frac_pt_bins; ++ipt){
            h_sub_jet_mbd_time_nodijet_ptbin[r][ipt] = new TH1D(Form("h_sub_jet_mbd_time_nodijet_ptbin_%d_%s", ipt, rs), "", 400, -90, 115);
            if(do_corrected_mbd_time_hists){
                h_sub_jet_mbd_time_corrected_nodijet_ptbin[r][ipt] = new TH1D(Form("h_sub_jet_mbd_time_corrected_nodijet_ptbin_%d_%s", ipt, rs), "", 400, -40, 40);
            }
            h_sub_jet_mbd_time_lowemfraconly_ptbin[r][ipt] = new TH1D(Form("h_sub_jet_mbd_time_lowemfraconly_ptbin_%d_%s", ipt, rs), "", 400, -90, 115);
            h_sub_jet_emcalfrac_ptbin[r][ipt] = new TH1D(Form("h_sub_jet_emcalfrac_ptbin_%d_%s", ipt, rs), "", 100, 0, 1);
            h_sub_jet_emcalfrac_timecut_ptbin[r][ipt] = new TH1D(Form("h_sub_jet_emcalfrac_timecut_ptbin_%d_%s", ipt, rs), "", 100, 0, 1);
            for(int ic=0; ic<nCentBins; ++ic){
                h_sub_jet_mbd_time_nodijet_ptbin_cent[r][ipt][ic] = new TH1D(Form("h_sub_jet_mbd_time_nodijet_ptbin_%d_cent_%d_%s", ipt, ic, rs), "", 400, -90, 115);
                if(do_corrected_mbd_time_hists){
                    h_sub_jet_mbd_time_corrected_nodijet_ptbin_cent[r][ipt][ic] = new TH1D(Form("h_sub_jet_mbd_time_corrected_nodijet_ptbin_%d_cent_%d_%s", ipt, ic, rs), "", 400, -40, 40);
                }
                h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[r][ipt][ic] = new TH1D(Form("h_sub_jet_mbd_time_lowemfraconly_ptbin_%d_cent_%d_%s", ipt, ic, rs), "", 400, -90, 115);
                h_sub_jet_emcalfrac_ptbin_cent[r][ipt][ic] = new TH1D(Form("h_sub_jet_emcalfrac_ptbin_%d_cent_%d_%s", ipt, ic, rs), "", 100, 0, 1);
                h_sub_jet_emcalfrac_timecut_ptbin_cent[r][ipt][ic] = new TH1D(Form("h_sub_jet_emcalfrac_timecut_ptbin_%d_cent_%d_%s", ipt, ic, rs), "", 100, 0, 1);
            }
        }
    }

    auto find_ptbinjet = [&](double pt) -> int {
        for(int ipt = 0; ipt < n_ptbinjet; ++ipt){
            if(pt >= ptbinjet[ipt] && pt < ptbinjet[ipt + 1]) return ipt;
        }
        return -1;
    };

    // Per-R run-based tracking
    std::map<int, RunMeanStats>     run_subjet_stats[kNR];
    std::map<int, RunMeanStats>     run_subjet_dijet_stats[kNR];
    std::map<int, RunFractionStats> run_subjet_fraction_stats[kNR];

    const Long64_t nentries = t->GetEntries();
    if(end < 0 || end > nentries) end = nentries;
    if(start < 0) start = 0;
    const Long64_t nlocal = end - start;
    for(Long64_t i=start; i<end; i++){
        t->GetEntry(i);
        if((i-start)%100000==0) cout << "Thread " << thread << " processing entry: " << (i-start) << " out of " << nlocal << " (" << Form("%.3f",(double)(i-start)/nlocal*100) << "%)" << endl;

        if(!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
        h_vz->Fill(vz);
        if(centbin>-999){
            h_centbin->Fill(centbin);
            h_mbd_charge_sum_vs_centbin->Fill(centbin,mbd_charge_sum);
        }
        h_mbd_charge_sum->Fill(mbd_charge_sum);
        h_mbd_mean_time->Fill(mbd_mean_time);
        h_totalcalo_et->Fill(totalcalo_et);
        if(!isMC){
            h_mbd_mean_time_vs_run->Fill(runnumber, mbd_mean_time);
        }

        int thiscentbin = FindCentBin(centbin);
        if(thiscentbin != -1){
            h_mbd_charge_sum_cent[thiscentbin]->Fill(mbd_charge_sum);
            h_totalcalo_et_cent[thiscentbin]->Fill(totalcalo_et);
        }

        if(!isMC){
            h_run_events_total->Fill(runnumber);
            if(thiscentbin==0) h_run_events_central->Fill(runnumber);
        }

        if(isMC) continue;

        for(int r=0; r<kNR; ++r){
            const bool IsDijet = isdijet[r];
            int leadingsubjetidx=-1;
            float leadingsubjet_maxpt=0;
            int qa_leadingsubjetidx=-1;
            float qa_leadingsubjet_maxpt=0;
            int nsubjets_thisevent = 0;
            double sub_jet_time_sum_thisevent = 0.0;
            double sub_jet_time_sq_sum_thisevent = 0.0;

            for(int j = 0; j < nJetsSub[r]; ++j){
                const double jet_sub_calib_pt_for_qa =
                    isMC ? jet_sub_calib_pt[r][j] : ApplyOOInSituJESCorrection(jet_sub_calib_pt[r][j], r);
                auto& subjet_run_stats = run_subjet_stats[r][runnumber];
                subjet_run_stats.time_sum += jet_sub_time[r][j];
                subjet_run_stats.time_sq_sum += jet_sub_time[r][j] * jet_sub_time[r][j];
                subjet_run_stats.count++;
                sub_jet_time_sum_thisevent += jet_sub_time[r][j];
                sub_jet_time_sq_sum_thisevent += jet_sub_time[r][j] * jet_sub_time[r][j];
                nsubjets_thisevent++;
                auto& subjet_fraction_stats = run_subjet_fraction_stats[r][runnumber];
                subjet_fraction_stats.total++;
                const bool is_subjet_sideband = (jet_sub_time[r][j] > 20 || jet_sub_time[r][j] < -30);
                if(jet_sub_time[r][j] < -30){
                    h_sub_jet_time_sideband_low_vs_run[r]->Fill(runnumber, jet_sub_time[r][j]);
                }
                if(jet_sub_time[r][j] > 20){
                    h_sub_jet_time_sideband_high_vs_run[r]->Fill(runnumber, jet_sub_time[r][j]);
                }
                if(is_subjet_sideband) subjet_fraction_stats.selected++;
                if(applyDijetCut && !IsDijet) continue;
                const bool pass_emcal_low_only = PassJetEmcalMinOnlyCut(jet_sub_emcalfrac[r][j]);
                const bool pass_emcal_min_fraction = PassJetEmcalMinFractionCut(jet_sub_emcalfrac[r][j]);
                const double corrected_subjet_mbd_time =
                    (f_timing_shift[r] ? (jet_sub_mbd_time[r][j] - f_timing_shift[r]->Eval(jet_sub_emcalfrac[r][j]))
                                        : jet_sub_mbd_time[r][j]);
                if(applyEmcalFracCut && !pass_emcal_min_fraction) continue;
                if(applyEmcalFracCutNoUpper && !pass_emcal_low_only) continue;

                if(std::abs(jet_sub_eta[r][j]) < jet_eta_cut_r[r]){
                    h_sub_jet_timing_frac_pt_denom[r]->Fill(jet_sub_calib_pt_for_qa);
                    if(thiscentbin != -1) h_sub_jet_timing_frac_pt_denom_cent[r][thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
                    if(pass_emcal_min_fraction){
                        h_sub_jet_timing_frac_pt_denom_emcalfracgt015[r]->Fill(jet_sub_calib_pt_for_qa);
                        if(thiscentbin != -1) h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[r][thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
                    }
                    if(applyTimeShiftCorrection ? (std::abs(corrected_subjet_mbd_time) >= kSubJetMbdTimeCut)
                                                : FailJetMbdTimingCut(corrected_subjet_mbd_time)){
                        h_sub_jet_timing_frac_pt_num[r]->Fill(jet_sub_calib_pt_for_qa);
                        if(thiscentbin != -1) h_sub_jet_timing_frac_pt_num_cent[r][thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
                        if(pass_emcal_min_fraction){
                            h_sub_jet_timing_frac_pt_num_emcalfracgt015[r]->Fill(jet_sub_calib_pt_for_qa);
                            if(thiscentbin != -1) h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[r][thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
                        }
                    }
                    for(int ipt = 0; ipt < n_timing_frac_pt_bins; ++ipt){
                        if(jet_sub_calib_pt_for_qa >= timing_frac_pt_bins[ipt] && jet_sub_calib_pt_for_qa < timing_frac_pt_bins[ipt + 1]){
                            h_sub_jet_mbd_time_nodijet_ptbin[r][ipt]->Fill(jet_sub_mbd_time[r][j]);
                            if(do_corrected_mbd_time_hists){
                                h_sub_jet_mbd_time_corrected_nodijet_ptbin[r][ipt]->Fill(corrected_subjet_mbd_time);
                                if(thiscentbin != -1) h_sub_jet_mbd_time_corrected_nodijet_ptbin_cent[r][ipt][thiscentbin]->Fill(corrected_subjet_mbd_time);
                            }
                            if(pass_emcal_low_only){
                                h_sub_jet_mbd_time_lowemfraconly_ptbin[r][ipt]->Fill(jet_sub_mbd_time[r][j]);
                                if(thiscentbin != -1) h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[r][ipt][thiscentbin]->Fill(jet_sub_mbd_time[r][j]);
                            }
                            h_sub_jet_emcalfrac_ptbin[r][ipt]->Fill(jet_sub_emcalfrac[r][j]);
                            if(thiscentbin != -1) h_sub_jet_mbd_time_nodijet_ptbin_cent[r][ipt][thiscentbin]->Fill(jet_sub_mbd_time[r][j]);
                            if(thiscentbin != -1) h_sub_jet_emcalfrac_ptbin_cent[r][ipt][thiscentbin]->Fill(jet_sub_emcalfrac[r][j]);
                            if(applyTimeShiftCorrection ? (std::abs(corrected_subjet_mbd_time) < kSubJetMbdTimeCut)
                                                        : PassJetMbdTimingCut(corrected_subjet_mbd_time)){
                                h_sub_jet_emcalfrac_timecut_ptbin[r][ipt]->Fill(jet_sub_emcalfrac[r][j]);
                                if(thiscentbin != -1) h_sub_jet_emcalfrac_timecut_ptbin_cent[r][ipt][thiscentbin]->Fill(jet_sub_emcalfrac[r][j]);
                            }
                            break;
                        }
                    }
                }
                if(jet_sub_pt[r][j] > 40.0){
                    h_sub_jet_mbd_time_pt40_nodijet[r]->Fill(jet_sub_mbd_time[r][j]);
                    if(thiscentbin != -1) h_sub_jet_mbd_time_pt40_nodijet_cent[r][thiscentbin]->Fill(jet_sub_mbd_time[r][j]);
                }
                h_sub_jet_time[r]->Fill(jet_sub_time[r][j]);
                if(thiscentbin != -1) h_sub_jet_time_cent[r][thiscentbin]->Fill(jet_sub_time[r][j]);
                h_sub_jet_eta[r]->Fill(jet_sub_eta[r][j]);
                h_sub_jet_phi[r]->Fill(jet_sub_phi[r][j]);
                h_sub_jet_mbd_time[r]->Fill(jet_sub_mbd_time[r][j]);
                if(do_corrected_mbd_time_hists){
                    h_sub_jet_mbd_time_corrected[r]->Fill(corrected_subjet_mbd_time);
                    if(thiscentbin != -1) h_sub_jet_mbd_time_corrected_cent[r][thiscentbin]->Fill(corrected_subjet_mbd_time);
                }
                if(pass_emcal_min_fraction){
                    h_sub_jet_mbd_time_emcalfracgt015[r]->Fill(jet_sub_mbd_time[r][j]);
                    if(thiscentbin != -1) h_sub_jet_mbd_time_emcalfracgt015_cent[r][thiscentbin]->Fill(jet_sub_mbd_time[r][j]);
                }
                h_sub_jet_mbd_time_vs_leading_jet_time[r]->Fill(leading_subjet_time[r], jet_sub_mbd_time[r][j]);
                h_sub_jet_mbd_time_vs_leading_jet_mbd_time[r]->Fill(leading_subjet_mbd_time[r], jet_sub_mbd_time[r][j]);
                if(thiscentbin != -1) h_sub_jet_mbd_time_cent[r][thiscentbin]->Fill(jet_sub_mbd_time[r][j]);
                h_sub_jet_eta_phi[r]->Fill(jet_sub_eta[r][j], jet_sub_phi[r][j]);
                h_sub_jet_time_vs_mbd_time[r]->Fill(mbd_mean_time, jet_sub_time[r][j]);
                if(jet_sub_pt[r][j] >= jet_lead_pt_cut){
                    h_sub_jet_pt[r]->Fill(jet_sub_pt[r][j]);
                }

                h_sub_jet_time_bkgrm[r]->Fill(jet_sub_time[r][j]);
                if(std::abs(mbd_mean_time) < 3.0){
                    h_sub_jet_time_bkgrm_mbdtimecut[r]->Fill(jet_sub_time[r][j]);
                    h_sub_jet_mbd_time_bkgrm_mbdtimecut[r]->Fill(jet_sub_mbd_time[r][j]);
                }
                if(std::abs(mbd_mean_time) > 5.0){
                    h_sub_jet_time_bkgrm_mbdtimeout[r]->Fill(jet_sub_time[r][j]);
                    h_sub_jet_mbd_time_bkgrm_mbdtimeout[r]->Fill(jet_sub_mbd_time[r][j]);
                }
                h_sub_jet_time_vs_run[r]->Fill(runnumber, jet_sub_time[r][j]);
                if(is_subjet_sideband) h_sub_jet_time_sideband_vs_run[r]->Fill(runnumber, jet_sub_time[r][j]);
                h_sub_jet_eta_phi_bkgrm[r]->Fill(jet_sub_eta[r][j], jet_sub_phi[r][j]);
                h_sub_jet_time_vs_mbd_time_bkgrm[r]->Fill(mbd_mean_time, jet_sub_time[r][j]);
                if(jet_sub_pt[r][j] >= jet_lead_pt_cut){
                    h_sub_jet_pt_bkgrm[r]->Fill(jet_sub_pt[r][j]);
                    if(qa_leadingsubjet_maxpt < jet_sub_calib_pt_for_qa){
                        qa_leadingsubjetidx = j;
                        qa_leadingsubjet_maxpt = jet_sub_calib_pt_for_qa;
                    }
                }
                if(jet_sub_pt[r][j] >= jet_lead_pt_cut &&
                   (applyTimeShiftCorrection ? (std::abs(corrected_subjet_mbd_time) < kSubJetMbdTimeCut)
                                             : PassJetMbdTimingCut(corrected_subjet_mbd_time))){
                    h_sub_jet_pt_bkgrm_timecut[r]->Fill(jet_sub_pt[r][j]);
                    h_sub_jet_pt_calib_bkgrm_timecut[r]->Fill(jet_sub_calib_pt_for_qa);
                    h_sub_jet_eta_pt_bkgrm_timecut[r]->Fill(jet_sub_eta[r][j], jet_sub_calib_pt_for_qa);
                    h_sub_jet_eta_bkgrm_timecut[r]->Fill(jet_sub_eta[r][j]);
                    if(std::abs(jet_sub_eta[r][j]) >= jet_eta_cut_r[r]) continue;
                    if(applyEmcalFracCut && !pass_emcal_min_fraction) continue;
                    if(jet_sub_calib_pt_for_qa > compare_pt_min){
                        h_compare_all_sub_jet_pt_calib[r]->Fill(jet_sub_calib_pt_for_qa);
                        h_compare_all_sub_jet_eta[r]->Fill(jet_sub_eta[r][j]);
                        if(thiscentbin!=-1){
                            h_compare_all_sub_jet_pt_calib_cent[r][thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
                            h_compare_all_sub_jet_eta_cent[r][thiscentbin]->Fill(jet_sub_eta[r][j]);
                        }
                    }
                    if(leadingsubjet_maxpt < jet_sub_calib_pt_for_qa){
                        leadingsubjetidx = j;
                        leadingsubjet_maxpt = jet_sub_calib_pt_for_qa;
                    }
                    h_sub_jet_pt_calib_cent_all[r]->Fill(jet_sub_calib_pt_for_qa);
                    h_sub_jet_pt_calib_fine_cent_all[r]->Fill(jet_sub_calib_pt_for_qa);
                    if(thiscentbin!=-1){
                        h_sub_jet_pt_cent[r][thiscentbin]->Fill(jet_sub_pt[r][j]);
                        h_sub_jet_pt_calib_cent[r][thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
                        h_sub_jet_pt_calib_fine_cent[r][thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
                    }
                }
            }

            if(leadingsubjetidx>=0){
                const double leading_subjet_calib_pt_for_qa =
                    isMC ? jet_sub_calib_pt[r][leadingsubjetidx] : ApplyOOInSituJESCorrection(jet_sub_calib_pt[r][leadingsubjetidx], r);
                h_leading_sub_jet_pt_calib_bkgrm_timecut[r]->Fill(leading_subjet_calib_pt_for_qa);
                h_leading_sub_jet_eta_bkgrm_timecut[r]->Fill(jet_sub_eta[r][leadingsubjetidx]);
                h_sub_jet_time_leading_all[r]->Fill(jet_sub_time[r][leadingsubjetidx]);
                if(thiscentbin!=-1){
                    h_leading_sub_jet_pt_calib_bkgrm_timecut_cent[r][thiscentbin]->Fill(leading_subjet_calib_pt_for_qa);
                    h_leading_sub_jet_eta_bkgrm_timecut_cent[r][thiscentbin]->Fill(jet_sub_eta[r][leadingsubjetidx]);
                }
            }

            if(applyDijetCut && IsDijet && qa_leadingsubjetidx>=0) h_sub_jet_time_leading_dijetcut[r]->Fill(jet_sub_time[r][qa_leadingsubjetidx]);
            if(applyDijetCut && IsDijet){
                auto& subjet_dijet_run_stats = run_subjet_dijet_stats[r][runnumber];
                subjet_dijet_run_stats.time_sum += sub_jet_time_sum_thisevent;
                subjet_dijet_run_stats.time_sq_sum += sub_jet_time_sq_sum_thisevent;
                subjet_dijet_run_stats.count += nsubjets_thisevent;
                for(int j = 0; j < nJetsSub[r]; ++j){
                    h_sub_jet_time_dijet_vs_run[r]->Fill(runnumber, jet_sub_time[r][j]);
                }
            }
            if(dijet_dphi_sub[r] > -900) h_dphi_sub[r]->Fill(fabs(dijet_dphi_sub[r]));
            if(dijet_xj_sub[r] > -900) h_xj_sub[r]->Fill(dijet_xj_sub[r]);
        }
    }

    wf->cd();
    h_vz->Write();
    h_centbin->Write();
    h_mbd_charge_sum->Write();
    h_totalcalo_et->Write();
    h_mbd_charge_sum_vs_centbin->Write();
    h_mbd_mean_time->Write();
    h_mbd_mean_time_vs_run->Write();
    h_run_events_total->Write();
    h_run_events_central->Write();
    for(int ic=0; ic<nCentBins; ic++){
        h_mbd_charge_sum_cent[ic]->Write();
        h_totalcalo_et_cent[ic]->Write();
    }
    for(int r=0; r<kNR; ++r){
        h_sub_jet_time[r]->Write();
        h_sub_jet_pt[r]->Write();
        h_sub_jet_eta[r]->Write();
        h_sub_jet_phi[r]->Write();
        h_sub_jet_mbd_time[r]->Write();
        if(do_corrected_mbd_time_hists) h_sub_jet_mbd_time_corrected[r]->Write();
        h_sub_jet_mbd_time_emcalfracgt015[r]->Write();
        h_sub_jet_mbd_time_vs_leading_jet_time[r]->Write();
        h_sub_jet_mbd_time_vs_leading_jet_mbd_time[r]->Write();
        h_sub_jet_mbd_time_pt40_nodijet[r]->Write();
        for(int ipt=0; ipt<n_timing_frac_pt_bins; ++ipt){
            h_sub_jet_mbd_time_nodijet_ptbin[r][ipt]->Write();
            if(do_corrected_mbd_time_hists) h_sub_jet_mbd_time_corrected_nodijet_ptbin[r][ipt]->Write();
            h_sub_jet_mbd_time_lowemfraconly_ptbin[r][ipt]->Write();
            h_sub_jet_emcalfrac_ptbin[r][ipt]->Write();
            h_sub_jet_emcalfrac_timecut_ptbin[r][ipt]->Write();
        }
        h_sub_jet_timing_frac_pt_denom[r]->Write();
        h_sub_jet_timing_frac_pt_num[r]->Write();
        h_sub_jet_timing_frac_pt_denom_emcalfracgt015[r]->Write();
        h_sub_jet_timing_frac_pt_num_emcalfracgt015[r]->Write();
        h_sub_jet_eta_phi[r]->Write();
        h_sub_jet_time_vs_mbd_time[r]->Write();
        h_sub_jet_time_vs_mbd_time_bkgrm[r]->Write();
        h_sub_jet_eta_pt_bkgrm_timecut[r]->Write();
        h_sub_jet_eta_bkgrm_timecut[r]->Write();
        h_xj_sub[r]->Write();
        h_dphi_sub[r]->Write();

        h_sub_jet_pt_bkgrm[r]->Write();
        h_sub_jet_time_bkgrm[r]->Write();
        h_sub_jet_time_bkgrm_mbdtimecut[r]->Write();
        h_sub_jet_time_bkgrm_mbdtimeout[r]->Write();
        h_sub_jet_mbd_time_bkgrm_mbdtimecut[r]->Write();
        h_sub_jet_mbd_time_bkgrm_mbdtimeout[r]->Write();
        h_sub_jet_time_vs_run[r]->Write();
        h_sub_jet_time_dijet_vs_run[r]->Write();
        h_sub_jet_time_sideband_vs_run[r]->Write();
        h_sub_jet_time_sideband_low_vs_run[r]->Write();
        h_sub_jet_time_sideband_high_vs_run[r]->Write();
        h_sub_jet_eta_phi_bkgrm[r]->Write();
        h_sub_jet_pt_bkgrm_timecut[r]->Write();
        h_sub_jet_pt_calib_bkgrm_timecut[r]->Write();
        h_compare_all_sub_jet_pt_calib[r]->Write();
        h_compare_all_sub_jet_eta[r]->Write();

        for(int ic=0; ic<nCentBins; ++ic){
            h_sub_jet_time_cent[r][ic]->Write();
            h_sub_jet_mbd_time_cent[r][ic]->Write();
            if(do_corrected_mbd_time_hists) h_sub_jet_mbd_time_corrected_cent[r][ic]->Write();
            h_sub_jet_mbd_time_emcalfracgt015_cent[r][ic]->Write();
            h_sub_jet_mbd_time_pt40_nodijet_cent[r][ic]->Write();
            h_sub_jet_timing_frac_pt_denom_cent[r][ic]->Write();
            h_sub_jet_timing_frac_pt_num_cent[r][ic]->Write();
            h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[r][ic]->Write();
            h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[r][ic]->Write();
            for(int ipt=0; ipt<n_timing_frac_pt_bins; ++ipt){
                h_sub_jet_mbd_time_nodijet_ptbin_cent[r][ipt][ic]->Write();
                if(do_corrected_mbd_time_hists) h_sub_jet_mbd_time_corrected_nodijet_ptbin_cent[r][ipt][ic]->Write();
                h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[r][ipt][ic]->Write();
                h_sub_jet_emcalfrac_ptbin_cent[r][ipt][ic]->Write();
                h_sub_jet_emcalfrac_timecut_ptbin_cent[r][ipt][ic]->Write();
            }
            h_sub_jet_pt_cent[r][ic]->Write();
            h_sub_jet_pt_calib_cent[r][ic]->Write();
            h_sub_jet_pt_calib_fine_cent[r][ic]->Write();
            h_leading_sub_jet_pt_calib_bkgrm_timecut_cent[r][ic]->Write();
            h_leading_sub_jet_eta_bkgrm_timecut_cent[r][ic]->Write();
            h_compare_all_sub_jet_pt_calib_cent[r][ic]->Write();
            h_compare_all_sub_jet_eta_cent[r][ic]->Write();
        }
        h_sub_jet_pt_calib_cent_all[r]->Write();
        h_sub_jet_pt_calib_fine_cent_all[r]->Write();
        h_leading_sub_jet_pt_calib_bkgrm_timecut[r]->Write();
        h_leading_sub_jet_eta_bkgrm_timecut[r]->Write();
        h_sub_jet_time_leading_all[r]->Write();
        h_sub_jet_time_leading_dijetcut[r]->Write();
    }

    wf->Close();
    f->Close();
}

void MakeBasicHistsJets(bool isMC=false, bool isMB=false, bool applyDijetCut=true,
                        bool applyEmcalFracCut=false, bool applyEmcalFracCutNoUpper=false,
                        bool applyTimeShiftCorrection=true, int nthreads=1)
{
    if(nthreads < 1) nthreads = 1;
    const std::string trigger_str = (isMB) ? "MB" : "jet12";
    TFile *f = TFile::Open(Form("../Skimmer/outree_skimjet_data_trigger_%s_merged.root", trigger_str.c_str()));
    if(!f || f->IsZombie()){
        std::cerr << "Error: failed to open input skim for trigger " << trigger_str << std::endl;
        return;
    }
    TTree *t = (TTree*)f->Get("tree");
    if(!t){
        std::cerr << "Error: tree not found in input skim for trigger " << trigger_str << std::endl;
        f->Close();
        return;
    }
    const Long64_t nentries = t->GetEntries();
    f->Close();
    if(nthreads > nentries && nentries > 0) nthreads = (int)nentries;
    const Long64_t entries_per_thread = nentries / nthreads;

    const std::string outname = MakeBasicHistsJets_output_name(isMC, isMB, applyDijetCut, applyEmcalFracCut,
                                                               applyEmcalFracCutNoUpper, applyTimeShiftCorrection);
    std::string prefix = outname;
    prefix.erase(prefix.find(".root"));

    bool all_success = true;
    std::vector<pid_t> pids;
    for(int i = 0; i < nthreads; i++){
        const Long64_t startEv = i * entries_per_thread;
        const Long64_t endEv = (i == nthreads - 1) ? nentries : (i + 1) * entries_per_thread;
        const pid_t pid = fork();
        if(pid == 0){
            MakeBasicHistsJets_thread(isMC, isMB, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                      applyTimeShiftCorrection, startEv, endEv, i);
            _exit(0);
        } else if(pid < 0){
            std::cerr << "Fork failed!" << std::endl;
            all_success = false;
            break;
        }
        pids.push_back(pid);
    }
    int status = 0;
    for(pid_t pid : pids){
        if(waitpid(pid, &status, 0) == -1){
            std::cerr << "Error waiting for process " << pid << std::endl;
            all_success = false;
        } else if(!WIFEXITED(status) || WEXITSTATUS(status) != 0){
            std::cerr << "Process " << pid << " exited with error!" << std::endl;
            all_success = false;
        }
    }
    if(!all_success){
        std::cerr << "One or more threads failed..." << std::endl;
        return;
    }

    const std::string merge_cmd = Form("hadd -d $TMPDIR -f %s %s_thread*.root", outname.c_str(), prefix.c_str());
    std::cout << "Merging output files with command: " << merge_cmd << std::endl;
    if(system(merge_cmd.c_str()) != 0){
        std::cerr << "Error merging files!" << std::endl;
        return;
    }
    const std::string cleanup_cmd = Form("rm %s_thread*.root", prefix.c_str());
    if(system(cleanup_cmd.c_str()) != 0){
        std::cerr << "Error cleaning up temporary files!" << std::endl;
        return;
    }

    TFile *wf = TFile::Open(outname.c_str(), "UPDATE");
    TH1D *h_tot = (TH1D*)wf->Get("h_run_events_total");
    TH1D *h_cen = (TH1D*)wf->Get("h_run_events_central");
    if(h_tot && h_cen){
        TGraph* g_mbd_charge_sum_bkgrm_fraction_central_vs_run = new TGraph();
        g_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetName("g_mbd_charge_sum_bkgrm_fraction_central_vs_run");
        for(int ib = 1; ib <= h_tot->GetNbinsX(); ++ib){
            const double total = h_tot->GetBinContent(ib);
            if(total <= 0) continue;
            const double frac_central = h_cen->GetBinContent(ib) / total;
            g_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetPoint(
                g_mbd_charge_sum_bkgrm_fraction_central_vs_run->GetN(), h_tot->GetBinCenter(ib), frac_central);
        }
        wf->cd();
        g_mbd_charge_sum_bkgrm_fraction_central_vs_run->Write();
    }
    wf->Close();
    std::cout << "All threads done. Output merged into " << outname << std::endl;
}
