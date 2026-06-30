#include <iostream>
#include <vector>
#include <cmath>
#include <map>
#include <memory>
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

struct RunJetFractionStats {
    double time_sum = 0.0;
    double time_sq_sum = 0.0;
    int total = 0;
    int selected = 0;
};

std::unique_ptr<TF1> load_timing_shift_fit(const bool isMB)
{
    const char* trigger_str = isMB ? "MB" : "jet12";
    std::unique_ptr<TFile> fin(TFile::Open(Form("../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_%s.root", trigger_str), "READ"));
    if (!fin || fin->IsZombie()) return nullptr;

    TF1* fit = static_cast<TF1*>(fin->Get("f_timing_shift_dijet1"));
    if (!fit) return nullptr;

    return std::unique_ptr<TF1>(static_cast<TF1*>(fit->Clone("f_timing_shift_dijet1_basic_hists")));
}
}

void MakeBasicHistsJets(bool isMC=false, bool isMB=false, bool applyDijetCut=true,
                        bool applyEmcalFracCut=false, bool applyEmcalFracCutNoUpper=false,
                        bool applyTimeShiftCorrection=true)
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
    std::unique_ptr<TF1> f_timing_shift;
    if(!isMC && applyTimeShiftCorrection){
        f_timing_shift = load_timing_shift_fit(isMB);
        if(!f_timing_shift){
            std::cerr << "Error: failed to load timing-shift fit for trigger " << trigger_str << std::endl;
            f->Close();
            return;
        }
    }
    const char* emfrac_suffix = applyEmcalFracCutNoUpper ? "_emfracgt015"
                                                         : (applyEmcalFracCut ? "_emfraccut" : "");
    const std::string output_suffix = std::string(emfrac_suffix) + (applyTimeShiftCorrection ? "" : "_notimeshift");
    TFile *wf = new TFile(Form("histjet_isMC%d_isMB%d_dijet%d%s.root", isMC, isMB, applyDijetCut,
                               output_suffix.c_str()),"recreate");
    TTree *t = (TTree*)f->Get("tree");
    if(!t){
        std::cerr << "Error: tree not found in input skim for trigger " << trigger_str << std::endl;
        f->Close();
        wf->Close();
        return;
    }
    jettreesetup(t, isMC);
    if(!isMC){
        // Restrict I/O to the branches this macro actually reads.
        t->SetBranchStatus("*", 0);
        const std::vector<const char*> needed_branches = {
            "vz",
            "centbin",
            "mbd_charge_sum",
            "mbd_mean_time",
            "mbd_nhits_south",
            "mbd_nhits_north",
            "totalcalo_et",
            "runnumber",
            "nJets",
            "jet_e",
            "jet_pt",
            "jet_eta",
            "jet_phi",
            "jet_time",
            "jet_mbd_time",
            "jet_calib_pt",
            "nJetsSub",
            "jet_sub_e",
            "jet_sub_pt",
            "jet_sub_eta",
            "jet_sub_phi",
            "jet_sub_time",
            "jet_sub_mbd_time",
            "jet_sub_calib_pt",
            "jet_sub_emcalfrac",
            "jet_sub_ihcalfrac",
            "jet_sub_ohcalfrac",
            "leading_subjet_time",
            "leading_subjet_mbd_time",
            "dijet_dphi",
            "dijet_xj",
            "dijet_dphi_sub",
            "dijet_xj_sub",
            "isdijet"
        };
        for(const char* branch_name : needed_branches){
            if(t->GetBranch(branch_name)) t->SetBranchStatus(branch_name, 1);
        }
    }
    
    TH1D* h_vz = new TH1D("h_vz","",76,-152,152);

    TH1D* h_centbin = new TH1D("h_centbin","",101,-0.5,100.5);
    TH1D* h_mbd_charge_sum = new TH1D("h_mbd_charge_sum","",100,0,500);
    TH1D* h_mbd_charge_sum_cent[nCentBins];
    TH2D* h_mbd_charge_sum_vs_centbin = new TH2D("h_mbd_charge_sum_vs_centbin","",101,-0.5,100.5,100,0,500);
    TH1D* h_mbd_mean_time = new TH1D("h_mbd_mean_time","",100,-25,25);
    TH1D* h_totalcalo_et = new TH1D("h_totalcalo_et","",120,0,600);
    TH1D* h_totalcalo_et_cent[nCentBins];
    TH2D* h_mbd_mean_time_vs_run = new TH2D("h_mbd_mean_time_vs_run","",401,82349.5,82750.5,100,-25,25);
    TGraph* g_mbd_charge_sum_bkgrm_fraction_central_vs_run = new TGraph();
    g_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetName("g_mbd_charge_sum_bkgrm_fraction_central_vs_run");
    TGraphErrors* g_jet_time_mean_vs_run = new TGraphErrors();
    g_jet_time_mean_vs_run->SetName("g_jet_time_mean_vs_run");
    TGraphErrors* g_jet_time_fraction_gt10_vs_run = new TGraphErrors();
    g_jet_time_fraction_gt10_vs_run->SetName("g_jet_time_fraction_gt10_vs_run");
    TGraphErrors* g_jet_time_bkgrm_mean_vs_run = new TGraphErrors();
    g_jet_time_bkgrm_mean_vs_run->SetName("g_jet_time_bkgrm_mean_vs_run");
    TGraphErrors* g_jet_time_bkgrm_fraction_gt10_vs_run = new TGraphErrors();
    g_jet_time_bkgrm_fraction_gt10_vs_run->SetName("g_jet_time_bkgrm_fraction_gt10_vs_run");
    TGraphErrors* g_sub_jet_time_mean_vs_run = new TGraphErrors();
    g_sub_jet_time_mean_vs_run->SetName("g_sub_jet_time_mean_vs_run");
    TGraphErrors* g_sub_jet_time_mean_dijet_vs_run = new TGraphErrors();
    g_sub_jet_time_mean_dijet_vs_run->SetName("g_sub_jet_time_mean_dijet_vs_run");
    TGraphErrors* g_sub_jet_time_fraction_sideband_vs_run = new TGraphErrors();
    g_sub_jet_time_fraction_sideband_vs_run->SetName("g_sub_jet_time_fraction_sideband_vs_run");

    //Jet kinematics //unsubtracted leading jet 
    TH1D* h_jet_time = new TH1D("h_jet_time","",400,-90,115); 
    TH1D* h_jet_time_run_lt82566 = new TH1D("h_jet_time_run_lt82566","",400,-90,115); 
    TH1D* h_jet_time_run_ge82566 = new TH1D("h_jet_time_run_ge82566","",400,-90,115);
    TH1D* h_jet_time_central = new TH1D("h_jet_time_central","",400,-90,115);
    TH1D* h_jet_time_peripheral = new TH1D("h_jet_time_peripheral","",400,-90,115);
    std::vector<TH1D*> h_jet_time_ptbin;
    TH1D* h_jet_pt = new TH1D("h_jet_pt","",100,0,100);
    TH2D* h_jet_pt_vs_e = new TH2D("h_jet_pt_vs_e","",100,0,100,200,-100,100);
    TH1D* h_jet_eta = new TH1D("h_jet_eta","",100,-1.1,1.1);
    TH1D* h_jet_phi = new TH1D("h_jet_phi","",100,-TMath::Pi(),TMath::Pi());
    TH2D* h_jet_eta_phi = new TH2D("h_jet_eta_phi","",100,-1.1,1.1,100,-TMath::Pi(),TMath::Pi());
    TH1D* h_jet_mbd_time = new TH1D("h_jet_mbd_time","",400,-90,115);
    TH1D* h_jet_mbd_time_central = new TH1D("h_jet_mbd_time_central","",400,-90,115);
    TH1D* h_jet_mbd_time_peripheral = new TH1D("h_jet_mbd_time_peripheral","",400,-90,115);
    std::vector<TH1D*> h_jet_mbd_time_ptbin;
    TH2D* h_jet_time_vs_mbd_time = new TH2D("h_jet_time_vs_mbd_time","",100,-20,20,100,-90,115);
    TH2D* h_jet_time_vs_mbd_time_bkgrm = new TH2D("h_jet_time_vs_mbd_time_bkgrm","",100,-20,20,100,-90,115);

    //subtracted leading jet
    TH1D* h_sub_jet_time = new TH1D("h_sub_jet_time","",400,-90,115);
    TH1D* h_sub_jet_time_cent[nCentBins];
    TH1D* h_sub_jet_pt = new TH1D("h_sub_jet_pt","",100,0,100);
    TH1D* h_sub_jet_eta = new TH1D("h_sub_jet_eta","",100,-1.1,1.1);
    TH1D* h_sub_jet_phi = new TH1D("h_sub_jet_phi","",100,-TMath::Pi(),TMath::Pi());
    TH2D* h_sub_jet_eta_phi = new TH2D("h_sub_jet_eta_phi","",100,-1.1,1.1,100,-TMath::Pi(),TMath::Pi());
    TH2D* h_sub_jet_mbd_time_vs_leading_jet_time = new TH2D("h_sub_jet_mbd_time_vs_leading_jet_time","",400,-90,115,400,-90,115);
    TH2D* h_sub_jet_mbd_time_vs_leading_jet_mbd_time = new TH2D("h_sub_jet_mbd_time_vs_leading_jet_mbd_time","",400,-90,115,400,-90,115);
    TH1D* h_sub_jet_mbd_time = new TH1D("h_sub_jet_mbd_time","",400,-90,115);
    TH1D* h_sub_jet_mbd_time_cent[nCentBins];
    const bool do_corrected_mbd_time_hists = (!isMC && applyTimeShiftCorrection);
    TH1D* h_sub_jet_mbd_time_corrected = nullptr;
    TH1D* h_sub_jet_mbd_time_corrected_cent[nCentBins] = {};
    TH1D* h_sub_jet_mbd_time_corrected_nodijet_ptbin[n_timing_frac_pt_bins] = {};
    TH1D* h_sub_jet_mbd_time_corrected_nodijet_ptbin_cent[n_timing_frac_pt_bins][nCentBins] = {};
    if(do_corrected_mbd_time_hists){
        h_sub_jet_mbd_time_corrected = new TH1D("h_sub_jet_mbd_time_corrected","",400,-90,115);
    }
    TH1D* h_sub_jet_mbd_time_emcalfracgt015 = new TH1D("h_sub_jet_mbd_time_emcalfracgt015","",400,-90,115);
    TH1D* h_sub_jet_mbd_time_emcalfracgt015_cent[nCentBins];
    TH1D* h_sub_jet_mbd_time_pt40_nodijet = new TH1D("h_sub_jet_mbd_time_pt40_nodijet","",400,-90,115);
    TH1D* h_sub_jet_mbd_time_pt40_nodijet_cent[nCentBins];
    TH1D* h_sub_jet_mbd_time_nodijet_ptbin[n_timing_frac_pt_bins];
    TH1D* h_sub_jet_mbd_time_nodijet_ptbin_cent[n_timing_frac_pt_bins][nCentBins];
    TH1D* h_sub_jet_mbd_time_lowemfraconly_ptbin[n_timing_frac_pt_bins];
    TH1D* h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[n_timing_frac_pt_bins][nCentBins];
    TH1D* h_sub_jet_emcalfrac_ptbin[n_timing_frac_pt_bins];
    TH1D* h_sub_jet_emcalfrac_ptbin_cent[n_timing_frac_pt_bins][nCentBins];
    TH1D* h_sub_jet_emcalfrac_timecut_ptbin[n_timing_frac_pt_bins];
    TH1D* h_sub_jet_emcalfrac_timecut_ptbin_cent[n_timing_frac_pt_bins][nCentBins];
    TH1D* h_sub_jet_timing_frac_pt_denom = new TH1D("h_sub_jet_timing_frac_pt_denom","",n_timing_frac_pt_bins,timing_frac_pt_bins);
    TH1D* h_sub_jet_timing_frac_pt_num = new TH1D("h_sub_jet_timing_frac_pt_num","",n_timing_frac_pt_bins,timing_frac_pt_bins);
    TH1D* h_sub_jet_timing_frac_pt_denom_emcalfracgt015 = new TH1D("h_sub_jet_timing_frac_pt_denom_emcalfracgt015","",n_timing_frac_pt_bins,timing_frac_pt_bins);
    TH1D* h_sub_jet_timing_frac_pt_num_emcalfracgt015 = new TH1D("h_sub_jet_timing_frac_pt_num_emcalfracgt015","",n_timing_frac_pt_bins,timing_frac_pt_bins);
    TH1D* h_sub_jet_timing_frac_pt_denom_cent[nCentBins];
    TH1D* h_sub_jet_timing_frac_pt_num_cent[nCentBins];
    TH1D* h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[nCentBins];
    TH1D* h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[nCentBins];
    TH2D* h_sub_jet_time_vs_mbd_time = new TH2D("h_sub_jet_time_vs_mbd_time","",100,-20,20,100,-90,115);
    TH2D* h_sub_jet_time_vs_mbd_time_bkgrm = new TH2D("h_sub_jet_time_vs_mbd_time_bkgrm","",100,-20,20,100,-90,115);
    TH1D* h_sub_jet_time_leading_all= new TH1D("h_sub_jet_time_leading_all","",400,-90,115);
    TH1D* h_sub_jet_time_leading_dijetcut = new TH1D("h_sub_jet_time_leading_dijetcut","",400,-90,115);

    //bkg removed unsubtracted leading jet
    TH1D* h_jet_pt_bkgrm = new TH1D("h_jet_pt_bkgrm","",100,0,100);
    TH1D* h_jet_time_bkgrm = new TH1D("h_jet_time_bkgrm","",400,-90,115);
    std::vector<TH1D*> h_jet_time_bkgrm_ptbin;
    TH1D* h_jet_mbd_time_bkgrm = new TH1D("h_jet_mbd_time_bkgrm","",400,-90,115);
    std::vector<TH1D*> h_jet_mbd_time_bkgrm_ptbin;
    TH2D* h_jet_time_bkgrm_vs_run = new TH2D("h_jet_time_bkgrm_vs_run","",401,82349.5,82750.5,100,-90,115);
    TH2D* h_jet_eta_phi_bkgrm = new TH2D("h_jet_eta_phi_bkgrm","",100,-1.1,1.1,100,-TMath::Pi(),TMath::Pi());
    TH2D* h_jet_eta_phi_bkgrm_highpt = new TH2D("h_jet_eta_phi_bkgrm_highpt","",100,-1.1,1.1,100,-TMath::Pi(),TMath::Pi());
    TH1D* h_jet_pt_bkgrm_timecut = new TH1D("h_jet_pt_bkgrm_timecut","",100,0,100);
    TH1D* h_jet_eta_bkgrm_timecut = new TH1D("h_jet_eta_bkgrm_timecut","",22,-1.1,1.1);

    //bkg removed subtracted leading jet
    TH1D* h_sub_jet_pt_bkgrm = new TH1D("h_sub_jet_pt_bkgrm","",100,0,100);
    TH1D* h_sub_jet_time_bkgrm = new TH1D("h_sub_jet_time_bkgrm","",400,-90,115);
    TH1D* h_sub_jet_time_bkgrm_mbdtimecut = new TH1D("h_sub_jet_time_bkgrm_mbdtimecut","",400,-90,115);
    TH1D* h_sub_jet_time_bkgrm_mbdtimeout = new TH1D("h_sub_jet_time_bkgrm_mbdtimeout","",400,-90,115);
    TH1D* h_sub_jet_mbd_time_bkgrm_mbdtimecut = new TH1D("h_sub_jet_mbd_time_bkgrm_mbdtimecut","",400,-90,115);
    TH1D* h_sub_jet_mbd_time_bkgrm_mbdtimeout = new TH1D("h_sub_jet_mbd_time_bkgrm_mbdtimeout","",400,-90,115);
    TH2D* h_sub_jet_time_vs_run = new TH2D("h_sub_jet_time_vs_run","",401,82349.5,82750.5,100,-90,115);
    TH2D* h_sub_jet_time_dijet_vs_run = new TH2D("h_sub_jet_time_dijet_vs_run","",401,82349.5,82750.5,100,-90,115);
    TH2D* h_sub_jet_time_sideband_vs_run = new TH2D("h_sub_jet_time_sideband_vs_run","",401,82349.5,82750.5,120,-90,150);
    TH2D* h_sub_jet_time_sideband_low_vs_run = new TH2D("h_sub_jet_time_sideband_low_vs_run","",401,82349.5,82750.5,120,-90,150);
    TH2D* h_sub_jet_time_sideband_high_vs_run = new TH2D("h_sub_jet_time_sideband_high_vs_run","",401,82349.5,82750.5,120,-90,150);
    TH2D* h_sub_jet_eta_phi_bkgrm = new TH2D("h_sub_jet_eta_phi_bkgrm","",100,-1.1,1.1,100,-TMath::Pi(),TMath::Pi());
    TH1D* h_sub_jet_pt_bkgrm_timecut = new TH1D("h_sub_jet_pt_bkgrm_timecut","",100,0,100);
    TH1D* h_sub_jet_pt_calib_bkgrm_timecut = new TH1D("h_sub_jet_pt_calib_bkgrm_timecut","",100,0,100);
    TH2D* h_sub_jet_eta_pt_bkgrm_timecut = new TH2D("h_sub_jet_eta_pt_bkgrm_timecut","",7,-0.7,0.7,n_ptbinjet_jettrig_calib,ptbinjet_calib_jettrig);
    TH1D* h_sub_jet_eta_bkgrm_timecut = new TH1D("h_sub_jet_eta_bkgrm_timecut","",22,-1.1,1.1);
    TH1D* h_compare_all_sub_jet_pt_calib = new TH1D("h_compare_all_sub_jet_pt_calib","",100,0,100);
    TH1D* h_compare_all_sub_jet_eta = new TH1D("h_compare_all_sub_jet_eta","",22,-1.1,1.1);

    TH1D* h_jet_pt_bkgrm_lowtime = new TH1D("h_jet_pt_bkgrm_lowtime","",100,0,50);
    TH2D* h_jet_eta_phi_bkgrm_lowtime = new TH2D("h_jet_eta_phi_bkgrm_lowtime","",100,-1.1,1.1,100,-TMath::Pi(),TMath::Pi());

    TH1D* h_xj = new TH1D("h_xj","",100,0,4);
    TH1D* h_dphi = new TH1D("h_dphi","",50,0,TMath::Pi());
    TH1D* h_xj_sub = new TH1D("h_xj_sub","",100,0,4);
    TH1D* h_dphi_sub = new TH1D("h_dphi_sub","",50,0,TMath::Pi());
    
    double *ptbinjet = (isMB) ? ptbinjet_MBtrig : ptbinjet_jettrig;
    double *ptbinjet_calib = (isMB) ? ptbinjet_calib_MBtrig : ptbinjet_calib_jettrig;
    int n_ptbinjet = (isMB) ? n_ptbinjet_MBtrig : n_ptbinjet_jettrig;
    int n_ptbinjet_calib = (isMB) ? n_ptbinjet_MBtrig_calib : n_ptbinjet_jettrig_calib;
    h_jet_time_ptbin.reserve(n_ptbinjet);
    h_jet_time_bkgrm_ptbin.reserve(n_ptbinjet);
    h_jet_mbd_time_ptbin.reserve(n_ptbinjet);
    h_jet_mbd_time_bkgrm_ptbin.reserve(n_ptbinjet);
    for(int ipt = 0; ipt < n_ptbinjet; ++ipt){
        h_jet_time_ptbin.push_back(new TH1D(Form("h_jet_time_ptbin%d",ipt),"",400,-90,115));
        h_jet_time_bkgrm_ptbin.push_back(new TH1D(Form("h_jet_time_bkgrm_ptbin%d",ipt),"",400,-90,115));
        h_jet_mbd_time_ptbin.push_back(new TH1D(Form("h_jet_mbd_time_ptbin%d",ipt),"",400,-90,115));
        h_jet_mbd_time_bkgrm_ptbin.push_back(new TH1D(Form("h_jet_mbd_time_bkgrm_ptbin%d",ipt),"",400,-90,115));
    }
    TH1D* h_jet_pt_cent[nCentBins];
    TH1D* h_jet_pt_calib_cent[nCentBins];
    TH1D* h_sub_jet_pt_cent[nCentBins];
    TH1D* h_sub_jet_pt_calib_cent[nCentBins];
    TH1D* h_sub_jet_pt_calib_fine_cent[nCentBins];
    TH1D* h_sub_jet_pt_calib_cent_all = new TH1D("h_sub_jet_pt_calib_cent_all","",n_ptbinjet_calib,ptbinjet_calib);;
    TH1D* h_sub_jet_pt_calib_fine_cent_all = new TH1D("h_sub_jet_pt_calib_fine_cent_all","",n_ptbinjet_calib_fine,ptbinjet_calib_fine);
    //For weights using leading jet
    TH1D* h_leading_sub_jet_eta_bkgrm_timecut = new TH1D("h_leading_sub_jet_eta_bkgrm_timecut","",22,-1.1,1.1);
    TH1D* h_leading_sub_jet_pt_calib_bkgrm_timecut = new TH1D("h_leading_sub_jet_pt_calib_bkgrm_timecut","",100,0,100);
    TH1D* h_leading_sub_jet_eta_bkgrm_timecut_cent[nCentBins];
    TH1D* h_leading_sub_jet_pt_calib_bkgrm_timecut_cent[nCentBins];
    TH1D* h_compare_all_sub_jet_pt_calib_cent[nCentBins];
    TH1D* h_compare_all_sub_jet_eta_cent[nCentBins];

    for(int ic=0; ic<nCentBins; ic++)    {
        h_mbd_charge_sum_cent[ic] = new TH1D(Form("h_mbd_charge_sum_cent_%d",ic),"",100,0,500);
        h_totalcalo_et_cent[ic] = new TH1D(Form("h_totalcalo_et_cent_%d",ic),"",120,0,600);
        h_sub_jet_time_cent[ic] = new TH1D(Form("h_sub_jet_time_cent_%d",ic),"",400,-90,115);
        h_sub_jet_mbd_time_cent[ic] = new TH1D(Form("h_sub_jet_mbd_time_cent_%d",ic),"",400,-90,115);
        if(do_corrected_mbd_time_hists){
            h_sub_jet_mbd_time_corrected_cent[ic] = new TH1D(Form("h_sub_jet_mbd_time_corrected_cent_%d",ic),"",400,-90,115);
        }
        h_sub_jet_mbd_time_emcalfracgt015_cent[ic] = new TH1D(Form("h_sub_jet_mbd_time_emcalfracgt015_cent_%d",ic),"",400,-90,115);
        h_sub_jet_mbd_time_pt40_nodijet_cent[ic] = new TH1D(Form("h_sub_jet_mbd_time_pt40_nodijet_cent_%d",ic),"",400,-90,115);
        h_sub_jet_timing_frac_pt_denom_cent[ic] = new TH1D(Form("h_sub_jet_timing_frac_pt_denom_cent_%d",ic),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
        h_sub_jet_timing_frac_pt_num_cent[ic] = new TH1D(Form("h_sub_jet_timing_frac_pt_num_cent_%d",ic),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
        h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[ic] = new TH1D(Form("h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent_%d",ic),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
        h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[ic] = new TH1D(Form("h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent_%d",ic),"",n_timing_frac_pt_bins,timing_frac_pt_bins);
        h_jet_pt_cent[ic] = new TH1D(Form("h_jet_pt_cent_%d",ic),"",n_ptbinjet,ptbinjet);
        h_jet_pt_calib_cent[ic] = new TH1D(Form("h_jet_pt_calib_cent_%d",ic),"",n_ptbinjet_calib,ptbinjet_calib);
        h_sub_jet_pt_cent[ic] = new TH1D(Form("h_sub_jet_pt_cent_%d",ic),"",n_ptbinjet,ptbinjet); 
        h_sub_jet_pt_calib_cent[ic] = new TH1D(Form("h_sub_jet_pt_calib_cent_%d",ic),"",n_ptbinjet_calib,ptbinjet_calib);
        h_sub_jet_pt_calib_fine_cent[ic] = new TH1D(Form("h_sub_jet_pt_calib_fine_cent_%d",ic),"",n_ptbinjet_calib_fine,ptbinjet_calib_fine);

        h_leading_sub_jet_eta_bkgrm_timecut_cent[ic] = new TH1D(Form("h_leading_sub_jet_eta_bkgrm_timecut_cent%d",ic),"",22,-1.1,1.1);
        h_leading_sub_jet_pt_calib_bkgrm_timecut_cent[ic] = new TH1D(Form("h_leading_sub_jet_pt_calib_bkgrm_timecut_cent%d",ic),"",100,0,100);
        h_compare_all_sub_jet_pt_calib_cent[ic] = new TH1D(Form("h_compare_all_sub_jet_pt_calib_cent_%d",ic),"",100,0,100);
        h_compare_all_sub_jet_eta_cent[ic] = new TH1D(Form("h_compare_all_sub_jet_eta_cent_%d",ic),"",22,-1.1,1.1);
    }
    for(int ipt = 0; ipt < n_timing_frac_pt_bins; ++ipt){
        h_sub_jet_mbd_time_nodijet_ptbin[ipt] = new TH1D(
            Form("h_sub_jet_mbd_time_nodijet_ptbin_%d", ipt), "", 400, -90, 115);
        if(do_corrected_mbd_time_hists){
            h_sub_jet_mbd_time_corrected_nodijet_ptbin[ipt] = new TH1D(
                Form("h_sub_jet_mbd_time_corrected_nodijet_ptbin_%d", ipt), "", 400, -40, 40);
        }
        h_sub_jet_mbd_time_lowemfraconly_ptbin[ipt] = new TH1D(
            Form("h_sub_jet_mbd_time_lowemfraconly_ptbin_%d", ipt), "", 400, -90, 115);
        h_sub_jet_emcalfrac_ptbin[ipt] = new TH1D(
            Form("h_sub_jet_emcalfrac_ptbin_%d", ipt), "", 100, 0, 1);
        h_sub_jet_emcalfrac_timecut_ptbin[ipt] = new TH1D(
            Form("h_sub_jet_emcalfrac_timecut_ptbin_%d", ipt), "", 100, 0, 1);
        for(int ic = 0; ic < nCentBins; ++ic){
            h_sub_jet_mbd_time_nodijet_ptbin_cent[ipt][ic] = new TH1D(
                Form("h_sub_jet_mbd_time_nodijet_ptbin_%d_cent_%d", ipt, ic), "", 400, -90, 115);
            if(do_corrected_mbd_time_hists){
                h_sub_jet_mbd_time_corrected_nodijet_ptbin_cent[ipt][ic] = new TH1D(
                    Form("h_sub_jet_mbd_time_corrected_nodijet_ptbin_%d_cent_%d", ipt, ic), "", 400, -40, 40);
            }
            h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[ipt][ic] = new TH1D(
                Form("h_sub_jet_mbd_time_lowemfraconly_ptbin_%d_cent_%d", ipt, ic), "", 400, -90, 115);
            h_sub_jet_emcalfrac_ptbin_cent[ipt][ic] = new TH1D(
                Form("h_sub_jet_emcalfrac_ptbin_%d_cent_%d", ipt, ic), "", 100, 0, 1);
            h_sub_jet_emcalfrac_timecut_ptbin_cent[ipt][ic] = new TH1D(
                Form("h_sub_jet_emcalfrac_timecut_ptbin_%d_cent_%d", ipt, ic), "", 100, 0, 1);
        }
    }

    int ncent = 0;
    int nperi=0;
    int ncent_cut = 0;
    int nperi_cut = 0;

    auto fill_run_fraction_point = [&](int run, int events, int central_events) {
        if(run < 0) return;
        const double frac_central = (events > 0) ? static_cast<double>(central_events) / events : 0.0;
        g_mbd_charge_sum_bkgrm_fraction_central_vs_run->SetPoint(
            g_mbd_charge_sum_bkgrm_fraction_central_vs_run->GetN(), run, frac_central);
    };
    auto fill_jet_time_run_point = [&](int run, double time_sum, double time_sq_sum,
                                       int n_jets, int n_jets_gt10,
                                       TGraphErrors* g_mean, TGraphErrors* g_fraction) {
        if(run < 0) return;
        const double mean_time = (n_jets > 0) ? time_sum / n_jets : 0.0;
        double mean_err = 0.0;
        if(n_jets > 1) {
            const double variance = (time_sq_sum / n_jets) - mean_time * mean_time;
            mean_err = std::sqrt(std::max(0.0, variance) / n_jets);
        }
        const double frac_gt10 = (n_jets > 0) ? static_cast<double>(n_jets_gt10) / n_jets : 0.0;
        const double frac_err = (n_jets > 0) ? std::sqrt(frac_gt10 * (1.0 - frac_gt10) / n_jets) : 0.0;
        int ipt = g_mean->GetN();
        g_mean->SetPoint(ipt, run, mean_time);
        g_mean->SetPointError(ipt, 0.0, mean_err);
        ipt = g_fraction->GetN();
        g_fraction->SetPoint(ipt, run, frac_gt10);
        g_fraction->SetPointError(ipt, 0.0, frac_err);
    };
    auto find_ptbinjet = [&](double pt) -> int {
        for(int ipt = 0; ipt < n_ptbinjet; ++ipt){
            if(pt >= ptbinjet[ipt] && pt < ptbinjet[ipt + 1]) return ipt;
        }
        return -1;
    };
    auto fill_mean_run_point = [&](int run, double time_sum, double time_sq_sum,
                                   int n_jets, TGraphErrors* g_mean) {
        if(run < 0) return;
        const double mean_time = (n_jets > 0) ? time_sum / n_jets : 0.0;
        double mean_err = 0.0;
        if(n_jets > 1) {
            const double variance = (time_sq_sum / n_jets) - mean_time * mean_time;
            mean_err = std::sqrt(std::max(0.0, variance) / n_jets);
        }
        const int ipt = g_mean->GetN();
        g_mean->SetPoint(ipt, run, mean_time);
        g_mean->SetPointError(ipt, 0.0, mean_err);
    };
    auto fill_fraction_run_point = [&](int run, int n_total, int n_selected,
                                       TGraphErrors* g_fraction) {
        if(run < 0) return;
        const double frac = (n_total > 0) ? static_cast<double>(n_selected) / n_total : 0.0;
        const double frac_err = (n_total > 0) ? std::sqrt(frac * (1.0 - frac) / n_total) : 0.0;
        const int ipt = g_fraction->GetN();
        g_fraction->SetPoint(ipt, run, frac);
        g_fraction->SetPointError(ipt, 0.0, frac_err);
    };

    Long64_t nentries = t->GetEntries();
    std::map<int, RunFractionStats> run_event_stats;
    std::map<int, RunJetFractionStats> run_jet_stats;
    std::map<int, RunJetFractionStats> run_jet_bkgrm_stats;
    std::map<int, RunMeanStats> run_subjet_stats;
    std::map<int, RunMeanStats> run_subjet_dijet_stats;
    std::map<int, RunFractionStats> run_subjet_fraction_stats;
    for(Long64_t i=0; i<nentries; i++){
        t->GetEntry(i);
        if(i%100000==0) cout << "Processing entry: " << i << " out of " << nentries << " (" << Form("%.3f",(double)i/nentries*100) << "%)" << endl;

        if(!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
        h_vz->Fill(vz);

        if(centbin>-999) {
            h_centbin->Fill(centbin);
            h_mbd_charge_sum_vs_centbin->Fill(centbin,mbd_charge_sum);
        }
        h_mbd_charge_sum->Fill(mbd_charge_sum);
        h_mbd_mean_time->Fill(mbd_mean_time);
        h_totalcalo_et->Fill(totalcalo_et);
        h_mbd_mean_time_vs_run->Fill(runnumber, mbd_mean_time);

        int thiscentbin = FindCentBin(mbd_charge_sum);
        if(thiscentbin != -1){
          h_mbd_charge_sum_cent[thiscentbin]->Fill(mbd_charge_sum);
          h_totalcalo_et_cent[thiscentbin]->Fill(totalcalo_et);
        }

        bool accevent = false;
        for(int j = 0; j < nJets; ++j){
          const double jet_calib_pt_for_qa = isMC ? jet_calib_pt[j] : ApplyOOInSituJESCorrection(jet_calib_pt[j]);
          h_jet_time->Fill(jet_time[j]);
          auto& jet_run_stats = run_jet_stats[runnumber];
          jet_run_stats.time_sum += jet_time[j];
          jet_run_stats.time_sq_sum += jet_time[j] * jet_time[j];
          jet_run_stats.total++;
          if(jet_time[j] > 10) jet_run_stats.selected++;
          if(runnumber < 82566) h_jet_time_run_lt82566->Fill(jet_time[j]);
          if(runnumber >= 82566) h_jet_time_run_ge82566->Fill(jet_time[j]);
          if(thiscentbin == 0) h_jet_time_central->Fill(jet_time[j]);
          if(thiscentbin == 3) h_jet_time_peripheral->Fill(jet_time[j]);
          int jet_ptbin = find_ptbinjet(jet_pt[j]);
          if(jet_ptbin != -1) h_jet_time_ptbin[jet_ptbin]->Fill(jet_time[j]);
          h_jet_eta->Fill(jet_eta[j]);
          h_jet_phi->Fill(jet_phi[j]);
          h_jet_mbd_time->Fill(jet_mbd_time[j]);
          if(thiscentbin == 0) h_jet_mbd_time_central->Fill(jet_mbd_time[j]);
          if(thiscentbin == 3) h_jet_mbd_time_peripheral->Fill(jet_mbd_time[j]);
          if(jet_ptbin != -1) h_jet_mbd_time_ptbin[jet_ptbin]->Fill(jet_mbd_time[j]);
          h_jet_eta_phi->Fill(jet_eta[j], jet_phi[j]);
          h_jet_time_vs_mbd_time->Fill(mbd_mean_time, jet_time[j]);
          if(jet_pt[j] >= jet_lead_pt_cut){
            h_jet_pt->Fill(jet_pt[j]);
            h_jet_pt_vs_e->Fill(jet_pt[j], jet_e[j]);
          }

          //if(InBadJetRegion(jet_phi[j], jet_eta[j])) continue;
          accevent = true;
          h_jet_time_bkgrm->Fill(jet_time[j]);
          auto& jet_bkgrm_run_stats = run_jet_bkgrm_stats[runnumber];
          jet_bkgrm_run_stats.time_sum += jet_time[j];
          jet_bkgrm_run_stats.time_sq_sum += jet_time[j] * jet_time[j];
          jet_bkgrm_run_stats.total++;
          if(jet_time[j] > 10) jet_bkgrm_run_stats.selected++;
          if(jet_ptbin != -1) h_jet_time_bkgrm_ptbin[jet_ptbin]->Fill(jet_time[j]);
          h_jet_mbd_time_bkgrm->Fill(jet_mbd_time[j]);
          if(jet_ptbin != -1) h_jet_mbd_time_bkgrm_ptbin[jet_ptbin]->Fill(jet_mbd_time[j]);
          h_jet_time_bkgrm_vs_run->Fill(runnumber, jet_time[j]);
          h_jet_eta_phi_bkgrm->Fill(jet_eta[j], jet_phi[j]);
          h_jet_time_vs_mbd_time_bkgrm->Fill(mbd_mean_time, jet_time[j]);
          if(jet_pt[j] > 55) h_jet_eta_phi_bkgrm_highpt->Fill(jet_eta[j], jet_phi[j]);
          if(jet_pt[j] >= jet_lead_pt_cut){
            h_jet_pt_bkgrm->Fill(jet_pt[j]);
          }
          if(jet_pt[j] >= jet_lead_pt_cut && PassJetMbdTimingCut(jet_mbd_time[j])){
            h_jet_pt_bkgrm_timecut->Fill(jet_pt[j]);
            h_jet_eta_bkgrm_timecut->Fill(jet_eta[j]);
            if(thiscentbin!=-1 && jet_pt[j] >= jet_lead_pt_cut){
              h_jet_pt_cent[thiscentbin]->Fill(jet_pt[j]);
              h_jet_pt_calib_cent[thiscentbin]->Fill(jet_calib_pt_for_qa);
            }
          } else if(jet_pt[j] >= jet_lead_pt_cut) {
            h_jet_pt_bkgrm_lowtime->Fill(jet_pt[j]);
            h_jet_eta_phi_bkgrm_lowtime->Fill(jet_eta[j], jet_phi[j]);
          }
        }

        if(accevent){
          auto& event_run_stats = run_event_stats[runnumber];
          event_run_stats.total++;
          if(thiscentbin==0) event_run_stats.selected++;
        }
        
        int leadingsubjetidx=-1;
        float leadingsubjet_maxpt=0;
        int qa_leadingsubjetidx=-1;
        float qa_leadingsubjet_maxpt=0;
        int nsubjets_thisevent = 0;
        double sub_jet_time_sum_thisevent = 0.0;
        double sub_jet_time_sq_sum_thisevent = 0.0;

        const bool IsDijet = isdijet;

        for(int j = 0; j < nJetsSub; ++j){
          const double jet_sub_calib_pt_for_qa =
              isMC ? jet_sub_calib_pt[j] : ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]);
          auto& subjet_run_stats = run_subjet_stats[runnumber];
          subjet_run_stats.time_sum += jet_sub_time[j];
          subjet_run_stats.time_sq_sum += jet_sub_time[j] * jet_sub_time[j];
          subjet_run_stats.count++;
          sub_jet_time_sum_thisevent += jet_sub_time[j];
          sub_jet_time_sq_sum_thisevent += jet_sub_time[j] * jet_sub_time[j];
          nsubjets_thisevent++;
          auto& subjet_fraction_stats = run_subjet_fraction_stats[runnumber];
          subjet_fraction_stats.total++;
          const bool is_subjet_sideband = (jet_sub_time[j] > 20 || jet_sub_time[j] < -30);
          if(jet_sub_time[j] < -30){
            h_sub_jet_time_sideband_low_vs_run->Fill(runnumber, jet_sub_time[j]);
          }
          if(jet_sub_time[j] > 20){
            h_sub_jet_time_sideband_high_vs_run->Fill(runnumber, jet_sub_time[j]);
          }
	          if(is_subjet_sideband) subjet_fraction_stats.selected++;
	          if(applyDijetCut && !IsDijet) continue;
	          const bool pass_emcal_low_only = PassJetEmcalMinOnlyCut(jet_sub_emcalfrac[j]);
	          const bool pass_emcal_min_fraction = PassJetEmcalMinFractionCut(jet_sub_emcalfrac[j]);
          const double corrected_subjet_mbd_time =
              (f_timing_shift ? (jet_sub_mbd_time[j] - f_timing_shift->Eval(jet_sub_emcalfrac[j]))
                              : jet_sub_mbd_time[j]);
	          if(applyEmcalFracCut && !pass_emcal_min_fraction) continue;
	          if(applyEmcalFracCutNoUpper && !pass_emcal_low_only) continue;
	          if(std::abs(jet_sub_eta[j]) < jet_eta_cut){
            h_sub_jet_timing_frac_pt_denom->Fill(jet_sub_calib_pt_for_qa);
            if(thiscentbin != -1) h_sub_jet_timing_frac_pt_denom_cent[thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
            if(pass_emcal_min_fraction){
              h_sub_jet_timing_frac_pt_denom_emcalfracgt015->Fill(jet_sub_calib_pt_for_qa);
              if(thiscentbin != -1) h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
            }
            if(applyTimeShiftCorrection ? (std::abs(corrected_subjet_mbd_time) >= kSubJetMbdTimeCut)
                                        : FailJetMbdTimingCut(corrected_subjet_mbd_time)){
              h_sub_jet_timing_frac_pt_num->Fill(jet_sub_calib_pt_for_qa);
              if(thiscentbin != -1) h_sub_jet_timing_frac_pt_num_cent[thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
              if(pass_emcal_min_fraction){
                h_sub_jet_timing_frac_pt_num_emcalfracgt015->Fill(jet_sub_calib_pt_for_qa);
                if(thiscentbin != -1) h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
              }
            }
	            for(int ipt = 0; ipt < n_timing_frac_pt_bins; ++ipt){
	              if(jet_sub_calib_pt_for_qa >= timing_frac_pt_bins[ipt] && jet_sub_calib_pt_for_qa < timing_frac_pt_bins[ipt + 1]){
	                h_sub_jet_mbd_time_nodijet_ptbin[ipt]->Fill(jet_sub_mbd_time[j]);
                if(do_corrected_mbd_time_hists){
                  h_sub_jet_mbd_time_corrected_nodijet_ptbin[ipt]->Fill(corrected_subjet_mbd_time);
                  if(thiscentbin != -1) h_sub_jet_mbd_time_corrected_nodijet_ptbin_cent[ipt][thiscentbin]->Fill(corrected_subjet_mbd_time);
                }
	                if(pass_emcal_low_only){
	                  h_sub_jet_mbd_time_lowemfraconly_ptbin[ipt]->Fill(jet_sub_mbd_time[j]);
	                  if(thiscentbin != -1) h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[ipt][thiscentbin]->Fill(jet_sub_mbd_time[j]);
	                }
	                h_sub_jet_emcalfrac_ptbin[ipt]->Fill(jet_sub_emcalfrac[j]);
	                if(thiscentbin != -1) h_sub_jet_mbd_time_nodijet_ptbin_cent[ipt][thiscentbin]->Fill(jet_sub_mbd_time[j]);
	                if(thiscentbin != -1) h_sub_jet_emcalfrac_ptbin_cent[ipt][thiscentbin]->Fill(jet_sub_emcalfrac[j]);
                if(applyTimeShiftCorrection ? (std::abs(corrected_subjet_mbd_time) < kSubJetMbdTimeCut)
                                            : PassJetMbdTimingCut(corrected_subjet_mbd_time)){
                  h_sub_jet_emcalfrac_timecut_ptbin[ipt]->Fill(jet_sub_emcalfrac[j]);
                  if(thiscentbin != -1) h_sub_jet_emcalfrac_timecut_ptbin_cent[ipt][thiscentbin]->Fill(jet_sub_emcalfrac[j]);
                }
                break;
              }
            }
          }
          if(jet_sub_pt[j] > 40.0){
            h_sub_jet_mbd_time_pt40_nodijet->Fill(jet_sub_mbd_time[j]);
            if(thiscentbin != -1) h_sub_jet_mbd_time_pt40_nodijet_cent[thiscentbin]->Fill(jet_sub_mbd_time[j]);
          }
          h_sub_jet_time->Fill(jet_sub_time[j]);
          if(thiscentbin != -1) h_sub_jet_time_cent[thiscentbin]->Fill(jet_sub_time[j]);
          h_sub_jet_eta->Fill(jet_sub_eta[j]);
          h_sub_jet_phi->Fill(jet_sub_phi[j]);
          h_sub_jet_mbd_time->Fill(jet_sub_mbd_time[j]);
          if(do_corrected_mbd_time_hists){
            h_sub_jet_mbd_time_corrected->Fill(corrected_subjet_mbd_time);
            if(thiscentbin != -1) h_sub_jet_mbd_time_corrected_cent[thiscentbin]->Fill(corrected_subjet_mbd_time);
          }
          if(pass_emcal_min_fraction){
            h_sub_jet_mbd_time_emcalfracgt015->Fill(jet_sub_mbd_time[j]);
            if(thiscentbin != -1) h_sub_jet_mbd_time_emcalfracgt015_cent[thiscentbin]->Fill(jet_sub_mbd_time[j]);
          }
          h_sub_jet_mbd_time_vs_leading_jet_time->Fill(leading_subjet_time,jet_sub_mbd_time[j]);
          h_sub_jet_mbd_time_vs_leading_jet_mbd_time->Fill(leading_subjet_mbd_time,jet_sub_mbd_time[j]);
          if(thiscentbin != -1) h_sub_jet_mbd_time_cent[thiscentbin]->Fill(jet_sub_mbd_time[j]);
          h_sub_jet_eta_phi->Fill(jet_sub_eta[j], jet_sub_phi[j]);
          h_sub_jet_time_vs_mbd_time->Fill(mbd_mean_time, jet_sub_time[j]);
          if(jet_sub_pt[j] >= jet_lead_pt_cut){
            h_sub_jet_pt->Fill(jet_sub_pt[j]);
          }

          //if(InBadJetRegion(jet_sub_phi[j], jet_sub_eta[j])) continue;
          h_sub_jet_time_bkgrm->Fill(jet_sub_time[j]);
          if(std::abs(mbd_mean_time) < 3.0) {
            h_sub_jet_time_bkgrm_mbdtimecut->Fill(jet_sub_time[j]);
            h_sub_jet_mbd_time_bkgrm_mbdtimecut->Fill(jet_sub_mbd_time[j]);
          }
          if(std::abs(mbd_mean_time) > 5.0) {
            h_sub_jet_time_bkgrm_mbdtimeout->Fill(jet_sub_time[j]);
            h_sub_jet_mbd_time_bkgrm_mbdtimeout->Fill(jet_sub_mbd_time[j]);
          }
          h_sub_jet_time_vs_run->Fill(runnumber, jet_sub_time[j]);
          if(is_subjet_sideband) h_sub_jet_time_sideband_vs_run->Fill(runnumber, jet_sub_time[j]);
          h_sub_jet_eta_phi_bkgrm->Fill(jet_sub_eta[j], jet_sub_phi[j]);
          h_sub_jet_time_vs_mbd_time_bkgrm->Fill(mbd_mean_time, jet_sub_time[j]);
          if(jet_sub_pt[j] >= jet_lead_pt_cut){
            h_sub_jet_pt_bkgrm->Fill(jet_sub_pt[j]);
            if(qa_leadingsubjet_maxpt < jet_sub_calib_pt_for_qa){
              qa_leadingsubjetidx = j;
              qa_leadingsubjet_maxpt = jet_sub_calib_pt_for_qa;
            }
          }
          if(jet_sub_pt[j] >= jet_lead_pt_cut &&
             (applyTimeShiftCorrection ? (std::abs(corrected_subjet_mbd_time) < kSubJetMbdTimeCut)
                                       : PassJetMbdTimingCut(corrected_subjet_mbd_time))){
            h_sub_jet_pt_bkgrm_timecut->Fill(jet_sub_pt[j]);
            h_sub_jet_pt_calib_bkgrm_timecut->Fill(jet_sub_calib_pt_for_qa);
            h_sub_jet_eta_pt_bkgrm_timecut->Fill(jet_sub_eta[j],jet_sub_calib_pt_for_qa);
            h_sub_jet_eta_bkgrm_timecut->Fill(jet_sub_eta[j]);
            if(std::abs(jet_sub_eta[j]) >= jet_eta_cut) continue;
            if(applyEmcalFracCut && !pass_emcal_min_fraction) continue;
            if(jet_sub_calib_pt_for_qa > compare_pt_min){
              h_compare_all_sub_jet_pt_calib->Fill(jet_sub_calib_pt_for_qa);
              h_compare_all_sub_jet_eta->Fill(jet_sub_eta[j]);
              if(thiscentbin!=-1){
                h_compare_all_sub_jet_pt_calib_cent[thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
                h_compare_all_sub_jet_eta_cent[thiscentbin]->Fill(jet_sub_eta[j]);
              }
            }
            if(leadingsubjet_maxpt < jet_sub_calib_pt_for_qa){
              leadingsubjetidx = j;
              leadingsubjet_maxpt = jet_sub_calib_pt_for_qa;
            }
            h_sub_jet_pt_calib_cent_all->Fill(jet_sub_calib_pt_for_qa);
            h_sub_jet_pt_calib_fine_cent_all->Fill(jet_sub_calib_pt_for_qa);
            if(thiscentbin!=-1){
              h_sub_jet_pt_cent[thiscentbin]->Fill(jet_sub_pt[j]);
              h_sub_jet_pt_calib_cent[thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
              h_sub_jet_pt_calib_fine_cent[thiscentbin]->Fill(jet_sub_calib_pt_for_qa);
            }
          }
        }
        
        if(leadingsubjetidx>=0){
          const double leading_subjet_calib_pt_for_qa =
              isMC ? jet_sub_calib_pt[leadingsubjetidx] : ApplyOOInSituJESCorrection(jet_sub_calib_pt[leadingsubjetidx]);
          h_leading_sub_jet_pt_calib_bkgrm_timecut->Fill(leading_subjet_calib_pt_for_qa);
          h_leading_sub_jet_eta_bkgrm_timecut->Fill(jet_sub_eta[leadingsubjetidx]);
          h_sub_jet_time_leading_all->Fill(jet_sub_time[leadingsubjetidx]);
          if(thiscentbin!=-1){
            h_leading_sub_jet_pt_calib_bkgrm_timecut_cent[thiscentbin]->Fill(leading_subjet_calib_pt_for_qa);
            h_leading_sub_jet_eta_bkgrm_timecut_cent[thiscentbin]->Fill(jet_sub_eta[leadingsubjetidx]);
          }
        }

        if(applyDijetCut && isdijet && qa_leadingsubjetidx>=0) h_sub_jet_time_leading_dijetcut->Fill(jet_sub_time[qa_leadingsubjetidx]);
        if(applyDijetCut && isdijet){
          auto& subjet_dijet_run_stats = run_subjet_dijet_stats[runnumber];
          subjet_dijet_run_stats.time_sum += sub_jet_time_sum_thisevent;
          subjet_dijet_run_stats.time_sq_sum += sub_jet_time_sq_sum_thisevent;
          subjet_dijet_run_stats.count += nsubjets_thisevent;
          for(int j = 0; j < nJetsSub; ++j){
            h_sub_jet_time_dijet_vs_run->Fill(runnumber, jet_sub_time[j]);
          }
        }

        if(dijet_dphi > -900) h_dphi->Fill(fabs(dijet_dphi));
        if(dijet_xj > -900) h_xj->Fill(dijet_xj);
        if(dijet_dphi_sub > -900) h_dphi_sub->Fill(fabs(dijet_dphi_sub));
        if(dijet_xj_sub > -900) h_xj_sub->Fill(dijet_xj_sub);
    }

    for(const auto& [run, stats] : run_event_stats) {
        fill_run_fraction_point(run, stats.total, stats.selected);
    }
    for(const auto& [run, stats] : run_jet_stats) {
        fill_jet_time_run_point(run, stats.time_sum, stats.time_sq_sum,
                                stats.total, stats.selected,
                                g_jet_time_mean_vs_run, g_jet_time_fraction_gt10_vs_run);
    }
    for(const auto& [run, stats] : run_jet_bkgrm_stats) {
        fill_jet_time_run_point(run, stats.time_sum, stats.time_sq_sum,
                                stats.total, stats.selected,
                                g_jet_time_bkgrm_mean_vs_run, g_jet_time_bkgrm_fraction_gt10_vs_run);
    }
    for(const auto& [run, stats] : run_subjet_stats) {
        fill_mean_run_point(run, stats.time_sum, stats.time_sq_sum,
                            stats.count, g_sub_jet_time_mean_vs_run);
    }
    for(const auto& [run, stats] : run_subjet_dijet_stats) {
        fill_mean_run_point(run, stats.time_sum, stats.time_sq_sum,
                            stats.count, g_sub_jet_time_mean_dijet_vs_run);
    }
    for(const auto& [run, stats] : run_subjet_fraction_stats) {
        fill_fraction_run_point(run, stats.total, stats.selected,
                                g_sub_jet_time_fraction_sideband_vs_run);
    }

    std::cout << "Number of central events: " << ncent << std::endl;
    std::cout << "Number of peripheral events: " << nperi << std::endl;
    std::cout << "Number of central events with cut: " << ncent_cut << std::endl;
    std::cout << "Number of peripheral events with cut: " << nperi_cut << std::endl;

    wf->cd();
    h_vz->Write();
    h_centbin->Write();
    h_mbd_charge_sum->Write();
    h_totalcalo_et->Write();
    h_mbd_charge_sum_vs_centbin->Write();
    h_mbd_mean_time->Write();
    h_mbd_mean_time_vs_run->Write();
    g_mbd_charge_sum_bkgrm_fraction_central_vs_run->Write();
    g_jet_time_mean_vs_run->Write();
    g_jet_time_fraction_gt10_vs_run->Write();
    g_jet_time_bkgrm_mean_vs_run->Write();
    g_jet_time_bkgrm_fraction_gt10_vs_run->Write();
    g_sub_jet_time_mean_vs_run->Write();
    g_sub_jet_time_mean_dijet_vs_run->Write();
    g_sub_jet_time_fraction_sideband_vs_run->Write();

    h_jet_time->Write();
    h_jet_time_run_lt82566->Write();
    h_jet_time_run_ge82566->Write();
    h_jet_time_central->Write();
    h_jet_time_peripheral->Write();
    for(int ipt = 0; ipt < n_ptbinjet; ++ipt){
        h_jet_time_ptbin[ipt]->Write();
    }
    h_jet_pt->Write();
    h_jet_pt_vs_e->Write();
    h_jet_eta->Write();
    h_jet_phi->Write();
    h_jet_mbd_time->Write();
    h_jet_mbd_time_central->Write();
    h_jet_mbd_time_peripheral->Write();
    for(int ipt = 0; ipt < n_ptbinjet; ++ipt){
        h_jet_mbd_time_ptbin[ipt]->Write();
    }
    h_jet_eta_phi->Write();  
    h_jet_time_vs_mbd_time->Write();
    h_jet_time_vs_mbd_time_bkgrm->Write();
    h_xj->Write();
    h_dphi->Write();

    h_sub_jet_time->Write();
    h_sub_jet_pt->Write();
    h_sub_jet_eta->Write();
    h_sub_jet_phi->Write();
    h_sub_jet_mbd_time->Write();
    if(do_corrected_mbd_time_hists) h_sub_jet_mbd_time_corrected->Write();
    h_sub_jet_mbd_time_emcalfracgt015->Write();
    h_sub_jet_mbd_time_vs_leading_jet_time->Write();
    h_sub_jet_mbd_time_vs_leading_jet_mbd_time->Write();
    h_sub_jet_mbd_time_pt40_nodijet->Write();
    for(int ipt = 0; ipt < n_timing_frac_pt_bins; ++ipt){
        h_sub_jet_mbd_time_nodijet_ptbin[ipt]->Write();
        if(do_corrected_mbd_time_hists) h_sub_jet_mbd_time_corrected_nodijet_ptbin[ipt]->Write();
        h_sub_jet_mbd_time_lowemfraconly_ptbin[ipt]->Write();
        h_sub_jet_emcalfrac_ptbin[ipt]->Write();
        h_sub_jet_emcalfrac_timecut_ptbin[ipt]->Write();
    }
    h_sub_jet_timing_frac_pt_denom->Write();
    h_sub_jet_timing_frac_pt_num->Write();
    h_sub_jet_timing_frac_pt_denom_emcalfracgt015->Write();
    h_sub_jet_timing_frac_pt_num_emcalfracgt015->Write();
    h_sub_jet_eta_phi->Write();
    h_sub_jet_time_vs_mbd_time->Write();
    h_sub_jet_time_vs_mbd_time_bkgrm->Write();
    h_sub_jet_eta_pt_bkgrm_timecut->Write();
    h_sub_jet_eta_bkgrm_timecut->Write();
    h_xj_sub->Write();
    h_dphi_sub->Write();

    h_jet_pt_bkgrm->Write();
    h_jet_time_bkgrm->Write();
    for(int ipt = 0; ipt < n_ptbinjet; ++ipt){
        h_jet_time_bkgrm_ptbin[ipt]->Write();
    }
    h_jet_mbd_time_bkgrm->Write();
    for(int ipt = 0; ipt < n_ptbinjet; ++ipt){
        h_jet_mbd_time_bkgrm_ptbin[ipt]->Write();
    }
    h_jet_time_bkgrm_vs_run->Write();
    h_jet_eta_phi_bkgrm->Write();
    h_jet_pt_bkgrm_timecut->Write();
    h_jet_eta_bkgrm_timecut->Write();

    h_sub_jet_pt_bkgrm->Write();
    h_sub_jet_time_bkgrm->Write();
    h_sub_jet_time_bkgrm_mbdtimecut->Write();
    h_sub_jet_time_bkgrm_mbdtimeout->Write();
    h_sub_jet_mbd_time_bkgrm_mbdtimecut->Write();
    h_sub_jet_mbd_time_bkgrm_mbdtimeout->Write();
    h_sub_jet_time_vs_run->Write();
    h_sub_jet_time_dijet_vs_run->Write();
    h_sub_jet_time_sideband_vs_run->Write();
    h_sub_jet_time_sideband_low_vs_run->Write();
    h_sub_jet_time_sideband_high_vs_run->Write();
    h_sub_jet_eta_phi_bkgrm->Write();
    h_sub_jet_pt_bkgrm_timecut->Write();
    h_sub_jet_pt_calib_bkgrm_timecut->Write();
    h_compare_all_sub_jet_pt_calib->Write();
    h_compare_all_sub_jet_eta->Write();

    h_jet_pt_bkgrm_lowtime->Write();
    h_jet_eta_phi_bkgrm_lowtime->Write();
    h_jet_eta_phi_bkgrm_highpt->Write();

    for(int i=0; i<nCentBins; i++){
        h_mbd_charge_sum_cent[i]->Write();
        h_totalcalo_et_cent[i]->Write();
        h_sub_jet_time_cent[i]->Write();
        h_sub_jet_mbd_time_cent[i]->Write();
        if(do_corrected_mbd_time_hists) h_sub_jet_mbd_time_corrected_cent[i]->Write();
        h_sub_jet_mbd_time_emcalfracgt015_cent[i]->Write();
        h_sub_jet_mbd_time_pt40_nodijet_cent[i]->Write();
        h_sub_jet_timing_frac_pt_denom_cent[i]->Write();
        h_sub_jet_timing_frac_pt_num_cent[i]->Write();
        h_sub_jet_timing_frac_pt_denom_emcalfracgt015_cent[i]->Write();
        h_sub_jet_timing_frac_pt_num_emcalfracgt015_cent[i]->Write();
        for(int ipt = 0; ipt < n_timing_frac_pt_bins; ++ipt){
            h_sub_jet_mbd_time_nodijet_ptbin_cent[ipt][i]->Write();
            if(do_corrected_mbd_time_hists) h_sub_jet_mbd_time_corrected_nodijet_ptbin_cent[ipt][i]->Write();
            h_sub_jet_mbd_time_lowemfraconly_ptbin_cent[ipt][i]->Write();
            h_sub_jet_emcalfrac_ptbin_cent[ipt][i]->Write();
            h_sub_jet_emcalfrac_timecut_ptbin_cent[ipt][i]->Write();
        }
        h_jet_pt_cent[i]->Write();
        h_jet_pt_calib_cent[i]->Write();
        h_sub_jet_pt_cent[i]->Write();
        h_sub_jet_pt_calib_cent[i]->Write();
        h_sub_jet_pt_calib_fine_cent[i]->Write();
        h_leading_sub_jet_pt_calib_bkgrm_timecut_cent[i]->Write();
        h_leading_sub_jet_eta_bkgrm_timecut_cent[i]->Write();
        h_compare_all_sub_jet_pt_calib_cent[i]->Write();
        h_compare_all_sub_jet_eta_cent[i]->Write();
    }
    h_sub_jet_pt_calib_cent_all->Write();
    h_sub_jet_pt_calib_fine_cent_all->Write();

    h_leading_sub_jet_pt_calib_bkgrm_timecut->Write();
    h_leading_sub_jet_eta_bkgrm_timecut->Write();
    h_sub_jet_time_leading_all->Write();
    h_sub_jet_time_leading_dijetcut->Write();

    wf->Close();
    f->Close();
}
