#include <iostream>
#include <cmath>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>

#include <TFile.h>
#include <TTree.h>
#include <TF1.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include "TROOT.h"
#include "TSystem.h"

#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"

// Diagnostic histograms to investigate the dip in (Jet12 Live) / MB ratio.
// Same selection as make_trigger_eff_hists.C, but instead of one global pT
// spectrum we slice in pT and fill:
//   - 2D eta-phi maps (one per pT slice, for MB and Live)
//   - 1D eta projections per pT slice
//   - 1D phi projections per pT slice
//   - emfrac distributions per pT slice
//   - t_corr distributions per pT slice
//   - global p_{T}^{raw} vs in-situ corrected p_{T}^{calib.} scatter
// Plus a Jet-energy 16-19 GeV focal window with 1D eta, phi, and RunNumber
// histograms (MB and Live) used for miss-counts / Live-MB ratio diagnostics.
// All histograms use the LEADING subjet of each event (max jet_sub_e among
// subjets passing |eta|<0.7 and the emfrac-corrected timing cut), same
// convention as Corrections/dombdeff.cc and make_trigger_eff_hists.C's _lead
// variant. dijet0 (inclusive event selection) only.

using namespace std;

namespace {

constexpr int kScaledBitMB = 14;
constexpr int kLiveBitJet  = 18;

constexpr const char* kDefaultInput =
    "../TTrees/Out_Pro001_pcdb001_MBonly_VtxCut150_merged_part1.root";
constexpr const char* kTreeName = "towerntup";
constexpr const char* kTimingShiftFile =
    "../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_MB.root";
constexpr const char* kTimingShiftFitName = "f_timing_shift_dijet1";

constexpr int kMaxJetBranch = 10000;

// pT slices around the dip (calibrated subtracted p_{T}^{calib.}).
constexpr int kNSlice = 5;
const double kSliceEdges[kNSlice + 1] = {10, 15, 18, 22, 26, 32};
const char* const kSliceTag[kNSlice]  = {"pt10_15", "pt15_18", "pt18_22", "pt22_26", "pt26_32"};

// Focal Jet-energy window: 16 <= E < 19 GeV.
constexpr double kEnergyLo = 16.0;
constexpr double kEnergyHi = 19.0;

int find_slice(double pt)
{
    for (int s = 0; s < kNSlice; ++s) {
        if (pt >= kSliceEdges[s] && pt < kSliceEdges[s + 1]) return s;
    }
    return -1;
}

// Run-number axis (matches the nominal MakeBasicHistsJets binning).
constexpr int    kRunNBins = 401;
constexpr double kRunLow   = 82349.5;
constexpr double kRunHigh  = 82750.5;

struct HistSet {
    // Per-slice 2D and 1D, separately for MB (denom) and Live (numer).
    TH2D* h2_etaphi_mb[kNSlice]    = {nullptr};
    TH2D* h2_etaphi_live[kNSlice]  = {nullptr};
    TH1D* h_eta_mb[kNSlice]        = {nullptr};
    TH1D* h_eta_live[kNSlice]      = {nullptr};
    TH1D* h_phi_mb[kNSlice]        = {nullptr};
    TH1D* h_phi_live[kNSlice]      = {nullptr};
    TH1D* h_emfrac_mb[kNSlice]     = {nullptr};
    TH1D* h_emfrac_live[kNSlice]   = {nullptr};
    TH1D* h_tcorr_mb[kNSlice]      = {nullptr};
    TH1D* h_tcorr_live[kNSlice]    = {nullptr};
    // Per-slice run-number dependence (1D vs RunNumber).
    TH1D* h_run_mb[kNSlice]        = {nullptr};
    TH1D* h_run_live[kNSlice]      = {nullptr};

    // Global (all pT) scatter / 1D distributions.
    TH2D* h2_ptraw_vs_ptjes_mb   = nullptr;
    TH2D* h2_ptraw_vs_ptjes_live = nullptr;
    TH1D* h_pt_calib_uncorrected_mb   = nullptr;
    TH1D* h_pt_calib_uncorrected_live = nullptr;
    TH1D* h_pt_raw_mb   = nullptr;
    TH1D* h_pt_raw_live = nullptr;
    // Global (run, pT) 2D, fine pT axis (all selected jets).
    TH2D* h2_run_vs_ptjes_mb   = nullptr;
    TH2D* h2_run_vs_ptjes_live = nullptr;

    // Focal-window (16 <= Jet energy < 19 GeV) 1D distributions of the leading
    // subjet, MB and Live, vs eta / phi / RunNumber.
    TH1D* h_eta_mb_e16_19   = nullptr;
    TH1D* h_eta_live_e16_19 = nullptr;
    TH1D* h_phi_mb_e16_19   = nullptr;
    TH1D* h_phi_live_e16_19 = nullptr;
    TH1D* h_run_mb_e16_19   = nullptr;
    TH1D* h_run_live_e16_19 = nullptr;
    // Focal-window 2D eta-phi maps (for missing / ratio dropout pattern).
    TH2D* h2_etaphi_mb_e16_19   = nullptr;
    TH2D* h2_etaphi_live_e16_19 = nullptr;
};

void make_hist_set(HistSet& hs)
{
    for (int s = 0; s < kNSlice; ++s) {
        const std::string st = kSliceTag[s];
        hs.h2_etaphi_mb[s]   = new TH2D(Form("h2_etaphi_mb_%s",   st.c_str()), ";#eta;#phi", 28, -0.7, 0.7, 32, -TMath::Pi(), TMath::Pi());
        hs.h2_etaphi_live[s] = new TH2D(Form("h2_etaphi_live_%s", st.c_str()), ";#eta;#phi", 28, -0.7, 0.7, 32, -TMath::Pi(), TMath::Pi());
        hs.h_eta_mb[s]       = new TH1D(Form("h_eta_mb_%s",       st.c_str()), ";#eta;Counts", 28, -0.7, 0.7);
        hs.h_eta_live[s]     = new TH1D(Form("h_eta_live_%s",     st.c_str()), ";#eta;Counts", 28, -0.7, 0.7);
        hs.h_phi_mb[s]       = new TH1D(Form("h_phi_mb_%s",       st.c_str()), ";#phi;Counts", 32, -TMath::Pi(), TMath::Pi());
        hs.h_phi_live[s]     = new TH1D(Form("h_phi_live_%s",     st.c_str()), ";#phi;Counts", 32, -TMath::Pi(), TMath::Pi());
        hs.h_emfrac_mb[s]    = new TH1D(Form("h_emfrac_mb_%s",    st.c_str()), ";f_{EM};Counts", 50, 0, 1);
        hs.h_emfrac_live[s]  = new TH1D(Form("h_emfrac_live_%s",  st.c_str()), ";f_{EM};Counts", 50, 0, 1);
        hs.h_tcorr_mb[s]     = new TH1D(Form("h_tcorr_mb_%s",     st.c_str()), ";t_{corr} [ns];Counts", 80, -8, 8);
        hs.h_tcorr_live[s]   = new TH1D(Form("h_tcorr_live_%s",   st.c_str()), ";t_{corr} [ns];Counts", 80, -8, 8);
        hs.h_run_mb[s]       = new TH1D(Form("h_run_mb_%s",       st.c_str()), ";RunNumber;Counts", kRunNBins, kRunLow, kRunHigh);
        hs.h_run_live[s]     = new TH1D(Form("h_run_live_%s",     st.c_str()), ";RunNumber;Counts", kRunNBins, kRunLow, kRunHigh);
    }

    hs.h2_ptraw_vs_ptjes_mb   = new TH2D("h2_ptraw_vs_ptjes_mb",   ";p_{T}^{calib.} (no in-situ) [GeV];p_{T}^{calib.} [GeV]", 60, 0, 60, 60, 0, 60);
    hs.h2_ptraw_vs_ptjes_live = new TH2D("h2_ptraw_vs_ptjes_live", ";p_{T}^{calib.} (no in-situ) [GeV];p_{T}^{calib.} [GeV]", 60, 0, 60, 60, 0, 60);
    hs.h_pt_calib_uncorrected_mb   = new TH1D("h_pt_calib_uncorrected_mb",   ";p_{T}^{calib.} (no in-situ) [GeV];Counts",  100, 0, 100);
    hs.h_pt_calib_uncorrected_live = new TH1D("h_pt_calib_uncorrected_live", ";p_{T}^{calib.} (no in-situ) [GeV];Counts",  100, 0, 100);
    hs.h_pt_raw_mb   = new TH1D("h_pt_raw_mb",   ";p_{T}^{raw} [GeV];Counts", 100, 0, 100);
    hs.h_pt_raw_live = new TH1D("h_pt_raw_live", ";p_{T}^{raw} [GeV];Counts", 100, 0, 100);

    hs.h2_run_vs_ptjes_mb   = new TH2D("h2_run_vs_ptjes_mb",   ";RunNumber;p_{T}^{calib.} [GeV]",
                                       kRunNBins, kRunLow, kRunHigh, 60, 0, 60);
    hs.h2_run_vs_ptjes_live = new TH2D("h2_run_vs_ptjes_live", ";RunNumber;p_{T}^{calib.} [GeV]",
                                       kRunNBins, kRunLow, kRunHigh, 60, 0, 60);

    hs.h_eta_mb_e16_19   = new TH1D("h_eta_mb_e16_19",   ";#eta;Counts", 28, -0.7, 0.7);
    hs.h_eta_live_e16_19 = new TH1D("h_eta_live_e16_19", ";#eta;Counts", 28, -0.7, 0.7);
    hs.h_phi_mb_e16_19   = new TH1D("h_phi_mb_e16_19",   ";#phi;Counts", 32, -TMath::Pi(), TMath::Pi());
    hs.h_phi_live_e16_19 = new TH1D("h_phi_live_e16_19", ";#phi;Counts", 32, -TMath::Pi(), TMath::Pi());
    hs.h_run_mb_e16_19   = new TH1D("h_run_mb_e16_19",   ";RunNumber;Counts", kRunNBins, kRunLow, kRunHigh);
    hs.h_run_live_e16_19 = new TH1D("h_run_live_e16_19", ";RunNumber;Counts", kRunNBins, kRunLow, kRunHigh);
    hs.h2_etaphi_mb_e16_19   = new TH2D("h2_etaphi_mb_e16_19",   ";#eta;#phi", 28, -0.7, 0.7, 32, -TMath::Pi(), TMath::Pi());
    hs.h2_etaphi_live_e16_19 = new TH2D("h2_etaphi_live_e16_19", ";#eta;#phi", 28, -0.7, 0.7, 32, -TMath::Pi(), TMath::Pi());

    for (int s = 0; s < kNSlice; ++s) {
        for (TH1* h : {(TH1*)hs.h2_etaphi_mb[s], (TH1*)hs.h2_etaphi_live[s],
                       (TH1*)hs.h_eta_mb[s],    (TH1*)hs.h_eta_live[s],
                       (TH1*)hs.h_phi_mb[s],    (TH1*)hs.h_phi_live[s],
                       (TH1*)hs.h_emfrac_mb[s], (TH1*)hs.h_emfrac_live[s],
                       (TH1*)hs.h_tcorr_mb[s],  (TH1*)hs.h_tcorr_live[s],
                       (TH1*)hs.h_run_mb[s],    (TH1*)hs.h_run_live[s]}) {
            h->Sumw2();
        }
    }
    for (TH1* h : {(TH1*)hs.h2_ptraw_vs_ptjes_mb,        (TH1*)hs.h2_ptraw_vs_ptjes_live,
                   (TH1*)hs.h_pt_calib_uncorrected_mb,   (TH1*)hs.h_pt_calib_uncorrected_live,
                   (TH1*)hs.h_pt_raw_mb,                 (TH1*)hs.h_pt_raw_live,
                   (TH1*)hs.h2_run_vs_ptjes_mb,          (TH1*)hs.h2_run_vs_ptjes_live,
                   (TH1*)hs.h_eta_mb_e16_19,             (TH1*)hs.h_eta_live_e16_19,
                   (TH1*)hs.h_phi_mb_e16_19,             (TH1*)hs.h_phi_live_e16_19,
                   (TH1*)hs.h_run_mb_e16_19,             (TH1*)hs.h_run_live_e16_19,
                   (TH1*)hs.h2_etaphi_mb_e16_19,         (TH1*)hs.h2_etaphi_live_e16_19}) {
        h->Sumw2();
    }
}

bool run_thread(const std::string& infile, const std::string& thread_outfile,
                Long64_t start, Long64_t end, int thread_id)
{
    TFile* f = TFile::Open(infile.c_str(), "READ");
    if (!f || f->IsZombie()) { std::cerr << "[thr " << thread_id << "] open fail\n"; return false; }
    TTree* t = static_cast<TTree*>(f->Get(kTreeName));
    if (!t) { std::cerr << "[thr " << thread_id << "] tree missing\n"; f->Close(); return false; }

    TFile* ftiming = TFile::Open(kTimingShiftFile, "READ");
    if (!ftiming || ftiming->IsZombie()) { std::cerr << "[thr " << thread_id << "] timing file fail\n"; f->Close(); return false; }
    TF1* f_timing_shift = static_cast<TF1*>(ftiming->Get(kTimingShiftFitName));
    if (!f_timing_shift) { std::cerr << "[thr " << thread_id << "] timing fit fail\n"; ftiming->Close(); f->Close(); return false; }
    TF1* f_timing_shift_local = static_cast<TF1*>(f_timing_shift->Clone());

    t->SetBranchStatus("*", 0);
    for (const char* b : {"RunNumber", "vz", "mbd_nhits_south", "mbd_nhits_north",
                          "mbd_charge_south", "mbd_charge_north", "mbd_mean_time",
                          "ScaledTriggerBit", "LiveTriggerBit",
                          "nJetsSub", "jet_sub_e", "jet_sub_eta", "jet_sub_phi",
                          "jet_sub_pt", "jet_sub_meantime",
                          "jet_sub_calib_pt", "jetfrac_sub_emcal"}) {
        t->SetBranchStatus(b, 1);
    }

    // Prefetch baskets of the active branches — eliminates the random-seek
    // pattern that otherwise dominates wall time when many fork threads read
    // the same TTree from GPFS.
    t->SetCacheSize(100 * 1024 * 1024);  // 100 MB per thread
    t->AddBranchToCache("*", true);
    t->StopCacheLearningPhase();

    Int_t     RunNumber;
    Float_t   vz, mbd_charge_south, mbd_charge_north, mbd_mean_time;
    Short_t   mbd_nhits_south, mbd_nhits_north, nJetsSub;
    Bool_t    ScaledTriggerBit[64], LiveTriggerBit[64];
    Float_t   jet_sub_e[kMaxJetBranch], jet_sub_eta[kMaxJetBranch], jet_sub_phi[kMaxJetBranch],
              jet_sub_pt[kMaxJetBranch], jet_sub_meantime[kMaxJetBranch],
              jet_sub_calib_pt[kMaxJetBranch], jetfrac_sub_emcal[kMaxJetBranch];

    t->SetBranchAddress("RunNumber",         &RunNumber);
    t->SetBranchAddress("vz",                &vz);
    t->SetBranchAddress("mbd_nhits_south",   &mbd_nhits_south);
    t->SetBranchAddress("mbd_nhits_north",   &mbd_nhits_north);
    t->SetBranchAddress("mbd_charge_south",  &mbd_charge_south);
    t->SetBranchAddress("mbd_charge_north",  &mbd_charge_north);
    t->SetBranchAddress("mbd_mean_time",     &mbd_mean_time);
    t->SetBranchAddress("ScaledTriggerBit",  ScaledTriggerBit);
    t->SetBranchAddress("LiveTriggerBit",    LiveTriggerBit);
    t->SetBranchAddress("nJetsSub",          &nJetsSub);
    t->SetBranchAddress("jet_sub_e",         jet_sub_e);
    t->SetBranchAddress("jet_sub_eta",       jet_sub_eta);
    t->SetBranchAddress("jet_sub_phi",       jet_sub_phi);
    t->SetBranchAddress("jet_sub_pt",        jet_sub_pt);
    t->SetBranchAddress("jet_sub_meantime",  jet_sub_meantime);
    t->SetBranchAddress("jet_sub_calib_pt",  jet_sub_calib_pt);
    t->SetBranchAddress("jetfrac_sub_emcal", jetfrac_sub_emcal);

    TFile* wf = new TFile(thread_outfile.c_str(), "recreate");
    HistSet hs;
    make_hist_set(hs);

    const Long64_t total = end - start;
    Long64_t processed = 0;
    for (Long64_t i = start; i < end; ++i, ++processed) {
        t->GetEntry(i);
        if (processed % 500000 == 0) {
            std::cout << "[thr " << thread_id << "] " << processed << " / " << total
                      << " (" << Form("%.2f", 100.0 * processed / std::max<Long64_t>(total, 1)) << "%)" << std::endl;
        }

        if (!ScaledTriggerBit[kScaledBitMB]) continue;
        const double mbd_charge_sum = mbd_charge_south + mbd_charge_north;
        if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

        const bool live18 = LiveTriggerBit[kLiveBitJet];
        const float mbd_mean_time_safe = std::isfinite(mbd_mean_time) ? mbd_mean_time : -999.f;

        // Identify the ABSOLUTE leading (max jet_sub_e over all subjets with
        // valid energy, no eta/timing pre-filter), then check eta + timing on
        // that single candidate. Events whose absolute leading fails are
        // dropped from this diagnostic.
        int   lead_idx_abs  = -1;
        float lead_maxe_abs = -1.0f;
        for (int j = 0; j < nJetsSub; ++j) {
            if (jet_sub_e[j] < 0) continue;
            if (jet_sub_e[j] > lead_maxe_abs) {
                lead_maxe_abs = jet_sub_e[j];
                lead_idx_abs  = j;
            }
        }
        if (lead_idx_abs < 0) continue;
        if (std::abs(jet_sub_eta[lead_idx_abs]) >= jet_eta_cut) continue;
        const double jet_sub_mbd_time = jet_sub_meantime[lead_idx_abs] - mbd_mean_time_safe;
        const double lead_tcorr       = jet_sub_mbd_time
                                        - f_timing_shift_local->Eval(jetfrac_sub_emcal[lead_idx_abs]);
        if (TMath::IsNaN(lead_tcorr)) continue;
        if (std::abs(lead_tcorr) >= kSubJetMbdTimeCut) continue;
        const int lead_idx = lead_idx_abs;

        const int    j           = lead_idx;
        const double pt_calib_raw = jet_sub_calib_pt[j];
        const double pt_jes       = ApplyOOInSituJESCorrection(pt_calib_raw);
        const double e_sub        = jet_sub_e[j];
        const double eta_j        = jet_sub_eta[j];
        const double phi_j        = jet_sub_phi[j];
        const double emfrac       = jetfrac_sub_emcal[j];
        const double t_corr       = lead_tcorr;

        hs.h_pt_raw_mb              ->Fill(jet_sub_pt[j]);
        hs.h_pt_calib_uncorrected_mb->Fill(pt_calib_raw);
        hs.h2_ptraw_vs_ptjes_mb     ->Fill(pt_calib_raw, pt_jes);
        hs.h2_run_vs_ptjes_mb       ->Fill(RunNumber, pt_jes);
        if (live18) {
            hs.h_pt_raw_live              ->Fill(jet_sub_pt[j]);
            hs.h_pt_calib_uncorrected_live->Fill(pt_calib_raw);
            hs.h2_ptraw_vs_ptjes_live     ->Fill(pt_calib_raw, pt_jes);
            hs.h2_run_vs_ptjes_live       ->Fill(RunNumber, pt_jes);
        }

        // Focal Jet-energy window: 16 <= E < 19 GeV (leading subjet only).
        if (e_sub >= kEnergyLo && e_sub < kEnergyHi) {
            hs.h_eta_mb_e16_19      ->Fill(eta_j);
            hs.h_phi_mb_e16_19      ->Fill(phi_j);
            hs.h_run_mb_e16_19      ->Fill(RunNumber);
            hs.h2_etaphi_mb_e16_19  ->Fill(eta_j, phi_j);
            if (live18) {
                hs.h_eta_live_e16_19    ->Fill(eta_j);
                hs.h_phi_live_e16_19    ->Fill(phi_j);
                hs.h_run_live_e16_19    ->Fill(RunNumber);
                hs.h2_etaphi_live_e16_19->Fill(eta_j, phi_j);
            }
        }

        const int s = find_slice(pt_jes);
        if (s < 0) continue;
        hs.h2_etaphi_mb[s]->Fill(eta_j, phi_j);
        hs.h_eta_mb[s]   ->Fill(eta_j);
        hs.h_phi_mb[s]   ->Fill(phi_j);
        hs.h_emfrac_mb[s]->Fill(emfrac);
        hs.h_tcorr_mb[s] ->Fill(t_corr);
        hs.h_run_mb[s]   ->Fill(RunNumber);
        if (live18) {
            hs.h2_etaphi_live[s]->Fill(eta_j, phi_j);
            hs.h_eta_live[s]   ->Fill(eta_j);
            hs.h_phi_live[s]   ->Fill(phi_j);
            hs.h_emfrac_live[s]->Fill(emfrac);
            hs.h_tcorr_live[s] ->Fill(t_corr);
            hs.h_run_live[s]   ->Fill(RunNumber);
        }
    }

    wf->cd();
    for (int s = 0; s < kNSlice; ++s) {
        hs.h2_etaphi_mb[s]  ->Write();
        hs.h2_etaphi_live[s]->Write();
        hs.h_eta_mb[s]      ->Write();
        hs.h_eta_live[s]    ->Write();
        hs.h_phi_mb[s]      ->Write();
        hs.h_phi_live[s]    ->Write();
        hs.h_emfrac_mb[s]   ->Write();
        hs.h_emfrac_live[s] ->Write();
        hs.h_tcorr_mb[s]    ->Write();
        hs.h_tcorr_live[s]  ->Write();
        hs.h_run_mb[s]      ->Write();
        hs.h_run_live[s]    ->Write();
    }
    hs.h2_ptraw_vs_ptjes_mb        ->Write();
    hs.h2_ptraw_vs_ptjes_live      ->Write();
    hs.h_pt_calib_uncorrected_mb   ->Write();
    hs.h_pt_calib_uncorrected_live ->Write();
    hs.h_pt_raw_mb                 ->Write();
    hs.h_pt_raw_live               ->Write();
    hs.h2_run_vs_ptjes_mb          ->Write();
    hs.h2_run_vs_ptjes_live        ->Write();
    hs.h_eta_mb_e16_19             ->Write();
    hs.h_eta_live_e16_19           ->Write();
    hs.h_phi_mb_e16_19             ->Write();
    hs.h_phi_live_e16_19           ->Write();
    hs.h_run_mb_e16_19             ->Write();
    hs.h_run_live_e16_19           ->Write();
    hs.h2_etaphi_mb_e16_19         ->Write();
    hs.h2_etaphi_live_e16_19       ->Write();
    wf->Close();

    delete f_timing_shift_local;
    ftiming->Close();
    f->Close();
    std::cout << "[thr " << thread_id << "] done -> " << thread_outfile << std::endl;
    return true;
}

}  // namespace

void investigate_dip(const char* infile = kDefaultInput,
                     const char* outfile = "investigate_dip_part1.root",
                     int nthreads = 20,
                     Long64_t max_entries = -1)
{
    if (nthreads < 1) nthreads = 1;

    Long64_t nentries = 0;
    {
        TFile* fprobe = TFile::Open(infile, "READ");
        if (!fprobe || fprobe->IsZombie()) {
            std::cerr << "investigate_dip: cannot open " << infile << std::endl;
            return;
        }
        TTree* tprobe = static_cast<TTree*>(fprobe->Get(kTreeName));
        nentries = tprobe ? tprobe->GetEntries() : 0;
        fprobe->Close();
    }
    if (max_entries > 0 && max_entries < nentries) nentries = max_entries;

    std::cout << "investigate_dip: " << nentries << " entries with " << nthreads << " thread(s)" << std::endl;
    const Long64_t per_thread = nentries / nthreads;

    const std::string out_base = outfile;
    const auto dot = out_base.find_last_of('.');
    const std::string stem = (dot == std::string::npos) ? out_base : out_base.substr(0, dot);
    const std::string ext  = (dot == std::string::npos) ? std::string(".root") : out_base.substr(dot);

    std::vector<pid_t> pids;
    for (int i = 0; i < nthreads; ++i) {
        const Long64_t s = i * per_thread;
        const Long64_t e = (i == nthreads - 1) ? nentries : (i + 1) * per_thread;
        const std::string tout = Form("%s_thread%d%s", stem.c_str(), i, ext.c_str());
        pid_t pid = fork();
        if (pid == 0) {
            _exit(run_thread(infile, tout, s, e, i) ? 0 : 1);
        } else if (pid < 0) {
            std::cerr << "fork failed" << std::endl;
            break;
        }
        pids.push_back(pid);
    }

    bool all_ok = true;
    int status = 0;
    for (pid_t pid : pids) {
        if (waitpid(pid, &status, 0) == -1) { std::cerr << "waitpid err " << pid << "\n"; all_ok = false; }
        else if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) { std::cerr << "child " << pid << " failed\n"; all_ok = false; }
    }
    if (!all_ok) { std::cerr << "thread failure; not merging\n"; return; }

    const std::string thread_glob = stem + "_thread*" + ext;
    const std::string merge_cmd   = Form("hadd -f %s %s", out_base.c_str(), thread_glob.c_str());
    std::cout << "Merging: " << merge_cmd << std::endl;
    if (system(merge_cmd.c_str()) != 0) { std::cerr << "hadd failed\n"; return; }
    system(Form("rm -f %s", thread_glob.c_str()));
    std::cout << "investigate_dip: wrote " << out_base << std::endl;
}
