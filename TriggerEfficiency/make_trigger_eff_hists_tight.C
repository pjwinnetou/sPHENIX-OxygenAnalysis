#include <iostream>
#include <fstream>
#include <cmath>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>

#include <TFile.h>
#include <TTree.h>
#include <TF1.h>
#include <TH1D.h>
#include <TMath.h>
#include "TROOT.h"
#include "TSystem.h"

#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"

// Tight-selection example of the trigger-efficiency histograms.
//
// Three knobs are tightened simultaneously relative to make_trigger_eff_hists.C
// / make_trigger_eff_hists_xj03.C:
//
//   * xJ uses calibrated, JES-corrected pT (NOT energy):
//         lead & sublead are the two highest-pT subjets after the JES
//         correction, and xJ = pT_sub / pT_lead > 0.3.
//   * Δφ > 7π/8 (i.e. nearly back-to-back).
//   * |t_corr| < 1 ns on BOTH the leading and subleading jets (vs ±2 ns and
//     leading-only in the standard scripts). The tight 1-ns cut is also used
//     on the leading jet for the dijet0 (inclusive) fill, so the two rows of
//     plots share the same timing window.
//
// Same three live-bit numerators as the xj03 variant: 16, 17, 18.

using namespace std;

namespace {

constexpr int kScaledBitMB = 14;

constexpr const char* kDefaultInput =
    "../TTrees/Out_Pro001_pcdb001_MBonly_VtxCut150_merged_part1.root";
constexpr const char* kTreeName = "towerntup";
constexpr const char* kTimingShiftFile =
    "../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_MB.root";
constexpr const char* kTimingShiftFitName = "f_timing_shift_dijet1";

constexpr int kMaxJetBranch = 10000;

// Tight values.
constexpr float kXjCutTight        = 0.3f;
constexpr float kDPhiCutTight      = 7.0f * static_cast<float>(M_PI) / 8.0f;
constexpr float kTimingCutTightNs  = 1.0f;
constexpr float kJetEtaCutLead     = 0.7f;
constexpr float kJetEtaCutLead06   = 0.6f;

constexpr int kNDijet = 2;
const char* const kDijetTag[kNDijet] = {"dijet0", "dijet1"};

constexpr int kNExcl = 2;
const char* const kExclTag[kNExcl] = {"", "_excldip"};

constexpr int kNBit = 3;
constexpr int kLiveBits[kNBit]       = {16, 17, 18};
const char* const kLiveBitTag[kNBit] = {"livebit16", "livebit17", "livebit18"};

inline bool is_bad_run(int r)
{
    return r == 82522 || r == 82523 || r == 82524 || r == 82525 || r == 82526;
}
inline bool is_dip_run(int r)
{
    return r == 82700 || r == 82702;
}


struct HistSet {
    TH1D* h_pt_mb_lead[kNExcl][kNDijet]            = {};
    TH1D* h_e_mb_lead[kNExcl][kNDijet]             = {};
    TH1D* h_pt_mb_lead06[kNExcl][kNDijet]          = {};
    TH1D* h_e_mb_lead06[kNExcl][kNDijet]           = {};
    TH1D* h_pt_live_lead[kNBit][kNExcl][kNDijet]   = {};
    TH1D* h_e_live_lead[kNBit][kNExcl][kNDijet]    = {};
    TH1D* h_pt_live_lead06[kNBit][kNExcl][kNDijet] = {};
    TH1D* h_e_live_lead06[kNBit][kNExcl][kNDijet]  = {};
};

void make_hist_set(HistSet& hs)
{
    for (int e = 0; e < kNExcl; ++e) {
        const std::string et = kExclTag[e];
        for (int d = 0; d < kNDijet; ++d) {
            const std::string dt = kDijetTag[d];

            hs.h_pt_mb_lead[e][d] = new TH1D(Form("h_sub_jet_pt_calib_mb_lead_%s%s", dt.c_str(), et.c_str()),
                                             ";leading p_{T}^{calib.} [GeV];Counts", 100, 0, 100);
            hs.h_e_mb_lead[e][d] = new TH1D(Form("h_sub_jet_e_mb_lead_%s%s", dt.c_str(), et.c_str()),
                                            ";leading Jet energy [GeV];Counts", 100, 0, 100);

            hs.h_pt_mb_lead06[e][d] = new TH1D(Form("h_sub_jet_pt_calib_mb_lead06_%s%s", dt.c_str(), et.c_str()),
                                               ";leading p_{T}^{calib.} [GeV] (|#eta|<0.6);Counts", 100, 0, 100);
            hs.h_e_mb_lead06[e][d] = new TH1D(Form("h_sub_jet_e_mb_lead06_%s%s", dt.c_str(), et.c_str()),
                                              ";leading Jet energy [GeV] (|#eta|<0.6);Counts", 100, 0, 100);

            for (int b = 0; b < kNBit; ++b) {
                const std::string bt = kLiveBitTag[b];
                hs.h_pt_live_lead[b][e][d] = new TH1D(Form("h_sub_jet_pt_calib_%s_lead_%s%s", bt.c_str(), dt.c_str(), et.c_str()),
                                                     ";leading p_{T}^{calib.} [GeV];Counts", 100, 0, 100);
                hs.h_e_live_lead[b][e][d] = new TH1D(Form("h_sub_jet_e_%s_lead_%s%s", bt.c_str(), dt.c_str(), et.c_str()),
                                                    ";leading Jet energy [GeV];Counts", 100, 0, 100);
                hs.h_pt_live_lead06[b][e][d] = new TH1D(Form("h_sub_jet_pt_calib_%s_lead06_%s%s", bt.c_str(), dt.c_str(), et.c_str()),
                                                       ";leading p_{T}^{calib.} [GeV] (|#eta|<0.6);Counts", 100, 0, 100);
                hs.h_e_live_lead06[b][e][d] = new TH1D(Form("h_sub_jet_e_%s_lead06_%s%s", bt.c_str(), dt.c_str(), et.c_str()),
                                                      ";leading Jet energy [GeV] (|#eta|<0.6);Counts", 100, 0, 100);
            }

            for (TH1D* h : {hs.h_pt_mb_lead[e][d], hs.h_e_mb_lead[e][d],
                            hs.h_pt_mb_lead06[e][d], hs.h_e_mb_lead06[e][d]}) {
                h->Sumw2();
            }
            for (int b = 0; b < kNBit; ++b) {
                for (TH1D* h : {hs.h_pt_live_lead[b][e][d], hs.h_e_live_lead[b][e][d],
                                hs.h_pt_live_lead06[b][e][d], hs.h_e_live_lead06[b][e][d]}) {
                    h->Sumw2();
                }
            }
        }
    }
}

bool run_thread(const std::string& infile, const std::string& thread_outfile,
                Long64_t start, Long64_t end, int thread_id)
{
    TFile* f = TFile::Open(infile.c_str(), "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "[thr " << thread_id << "] cannot open " << infile << std::endl;
        return false;
    }
    TTree* t = static_cast<TTree*>(f->Get(kTreeName));
    if (!t) {
        std::cerr << "[thr " << thread_id << "] missing tree '" << kTreeName << "'" << std::endl;
        f->Close();
        return false;
    }

    TFile* ftiming = TFile::Open(kTimingShiftFile, "READ");
    if (!ftiming || ftiming->IsZombie()) {
        std::cerr << "[thr " << thread_id << "] cannot open " << kTimingShiftFile << std::endl;
        f->Close();
        return false;
    }
    TF1* f_timing_shift = static_cast<TF1*>(ftiming->Get(kTimingShiftFitName));
    if (!f_timing_shift) {
        std::cerr << "[thr " << thread_id << "] missing " << kTimingShiftFitName << std::endl;
        ftiming->Close();
        f->Close();
        return false;
    }
    TF1* f_timing_shift_local = static_cast<TF1*>(f_timing_shift->Clone());

    t->SetBranchStatus("*", 0);
    for (const char* b : {"RunNumber", "vz", "mbd_nhits_south", "mbd_nhits_north",
                          "mbd_charge_south", "mbd_charge_north", "mbd_mean_time",
                          "ScaledTriggerBit", "LiveTriggerBit",
                          "nJetsSub", "jet_sub_e", "jet_sub_eta", "jet_sub_phi",
                          "jet_sub_meantime", "jet_sub_calib_pt", "jetfrac_sub_emcal"}) {
        t->SetBranchStatus(b, 1);
    }

    t->SetCacheSize(100 * 1024 * 1024);
    t->AddBranchToCache("*", true);
    t->StopCacheLearningPhase();

    Int_t     RunNumber;
    Float_t   vz, mbd_charge_south, mbd_charge_north, mbd_mean_time;
    Short_t   mbd_nhits_south, mbd_nhits_north, nJetsSub;
    Bool_t    ScaledTriggerBit[64];
    Bool_t    LiveTriggerBit[64];
    Float_t   jet_sub_e[kMaxJetBranch], jet_sub_eta[kMaxJetBranch], jet_sub_phi[kMaxJetBranch],
              jet_sub_meantime[kMaxJetBranch],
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
                      << " (" << Form("%.2f", 100.0 * processed / std::max<Long64_t>(total, 1)) << "%)"
                      << std::endl;
        }

        if (!ScaledTriggerBit[kScaledBitMB]) continue;
        const double mbd_charge_sum = mbd_charge_south + mbd_charge_north;
        if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
        if (is_bad_run(RunNumber)) continue;

        bool live_pass[kNBit];
        for (int b = 0; b < kNBit; ++b) live_pass[b] = LiveTriggerBit[kLiveBits[b]];
        const bool dip_event = is_dip_run(RunNumber);
        const int  max_excl  = dip_event ? 1 : kNExcl;
        const float mbd_mean_time_safe = std::isfinite(mbd_mean_time) ? mbd_mean_time : -999.f;

        // Per-jet tight timing flag (corrected timing within ±1 ns).
        auto tcorr_ok_tight = [&](int j) -> bool {
            if (j < 0) return false;
            const double tabs  = jet_sub_meantime[j] - mbd_mean_time_safe;
            const double tcorr = tabs - f_timing_shift_local->Eval(jetfrac_sub_emcal[j]);
            return !TMath::IsNaN(tcorr) && std::abs(tcorr) < kTimingCutTightNs;
        };

        // Find the two highest-pT (JES-corrected) subjets — these are used
        // both for the tight dijet event filter and for the leading-jet fill.
        int   lead_idx_pt  = -1, sub_idx_pt = -1;
        double lead_pt_max = -1.0, sub_pt_max = -1.0;
        for (int j = 0; j < nJetsSub; ++j) {
            if (jet_sub_e[j] < 0) continue;
            const double pt_j = ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]);
            if (pt_j > lead_pt_max) {
                sub_pt_max  = lead_pt_max; sub_idx_pt  = lead_idx_pt;
                lead_pt_max = pt_j;        lead_idx_pt = j;
            } else if (pt_j > sub_pt_max) {
                sub_pt_max = pt_j; sub_idx_pt = j;
            }
        }

        // Leading-jet pre-filter: |eta|<0.7 (or 0.6) AND tight timing.
        int lead_idx   = -1;
        int lead_idx06 = -1;
        if (lead_idx_pt >= 0) {
            const int    ja        = lead_idx_pt;
            const bool   timing_ok = tcorr_ok_tight(ja);
            if (timing_ok && std::abs(jet_sub_eta[ja]) < kJetEtaCutLead)   lead_idx   = ja;
            if (timing_ok && std::abs(jet_sub_eta[ja]) < kJetEtaCutLead06) lead_idx06 = ja;
        }

        // Tight dijet event filter:
        //   * lead & sublead by pT exist
        //   * both have |eta|<0.7
        //   * both pass |t_corr|<1 ns
        //   * Δφ > 7π/8
        //   * pT_sub / pT_lead > 0.3
        bool is_dijet_tight = false;
        if (lead_idx_pt >= 0 && sub_idx_pt >= 0 && lead_pt_max > 0) {
            if (std::abs(jet_sub_eta[lead_idx_pt]) < kJetEtaCutLead &&
                std::abs(jet_sub_eta[sub_idx_pt])  < kJetEtaCutLead &&
                tcorr_ok_tight(lead_idx_pt) &&
                tcorr_ok_tight(sub_idx_pt))
            {
                float dphi = std::abs(jet_sub_phi[lead_idx_pt] - jet_sub_phi[sub_idx_pt]);
                if (dphi > M_PI) dphi = 2*M_PI - dphi;
                const double xj_pt = sub_pt_max / lead_pt_max;
                if (dphi > kDPhiCutTight && xj_pt > kXjCutTight) is_dijet_tight = true;
            }
        }

        if (lead_idx >= 0) {
            const double pt_lead = lead_pt_max;  // already JES-corrected
            const double e_lead  = jet_sub_e[lead_idx];
            for (int ex = 0; ex < max_excl; ++ex) {
                hs.h_pt_mb_lead[ex][0]->Fill(pt_lead);
                hs.h_e_mb_lead[ex][0] ->Fill(e_lead);
                for (int b = 0; b < kNBit; ++b) {
                    if (live_pass[b]) {
                        hs.h_pt_live_lead[b][ex][0]->Fill(pt_lead);
                        hs.h_e_live_lead[b][ex][0] ->Fill(e_lead);
                    }
                }
                if (is_dijet_tight) {
                    hs.h_pt_mb_lead[ex][1]->Fill(pt_lead);
                    hs.h_e_mb_lead[ex][1] ->Fill(e_lead);
                    for (int b = 0; b < kNBit; ++b) {
                        if (live_pass[b]) {
                            hs.h_pt_live_lead[b][ex][1]->Fill(pt_lead);
                            hs.h_e_live_lead[b][ex][1] ->Fill(e_lead);
                        }
                    }
                }
            }
        }

        if (lead_idx06 >= 0) {
            const double pt_lead06 = lead_pt_max;
            const double e_lead06  = jet_sub_e[lead_idx06];
            for (int ex = 0; ex < max_excl; ++ex) {
                hs.h_pt_mb_lead06[ex][0]->Fill(pt_lead06);
                hs.h_e_mb_lead06[ex][0] ->Fill(e_lead06);
                for (int b = 0; b < kNBit; ++b) {
                    if (live_pass[b]) {
                        hs.h_pt_live_lead06[b][ex][0]->Fill(pt_lead06);
                        hs.h_e_live_lead06[b][ex][0] ->Fill(e_lead06);
                    }
                }
                if (is_dijet_tight) {
                    hs.h_pt_mb_lead06[ex][1]->Fill(pt_lead06);
                    hs.h_e_mb_lead06[ex][1] ->Fill(e_lead06);
                    for (int b = 0; b < kNBit; ++b) {
                        if (live_pass[b]) {
                            hs.h_pt_live_lead06[b][ex][1]->Fill(pt_lead06);
                            hs.h_e_live_lead06[b][ex][1] ->Fill(e_lead06);
                        }
                    }
                }
            }
        }
    }

    wf->cd();
    for (int ex = 0; ex < kNExcl; ++ex) {
        for (int d = 0; d < kNDijet; ++d) {
            hs.h_pt_mb_lead[ex][d]    ->Write();
            hs.h_e_mb_lead[ex][d]     ->Write();
            hs.h_pt_mb_lead06[ex][d]  ->Write();
            hs.h_e_mb_lead06[ex][d]   ->Write();
            for (int b = 0; b < kNBit; ++b) {
                hs.h_pt_live_lead[b][ex][d]   ->Write();
                hs.h_e_live_lead[b][ex][d]    ->Write();
                hs.h_pt_live_lead06[b][ex][d] ->Write();
                hs.h_e_live_lead06[b][ex][d]  ->Write();
            }
        }
    }
    wf->Close();

    delete f_timing_shift_local;
    ftiming->Close();
    f->Close();
    std::cout << "[thr " << thread_id << "] done -> " << thread_outfile << std::endl;
    return true;
}

}  // namespace

void make_trigger_eff_hists_tight(const char* infile = kDefaultInput,
                                  const char* outfile = "trigger_eff_hists_tight_part1.root",
                                  int nthreads = 20,
                                  Long64_t max_entries = -1)
{
    if (nthreads < 1) nthreads = 1;

    Long64_t nentries = 0;
    {
        TFile* fprobe = TFile::Open(infile, "READ");
        if (!fprobe || fprobe->IsZombie()) {
            std::cerr << "make_trigger_eff_hists_tight: cannot open " << infile << std::endl;
            return;
        }
        TTree* tprobe = static_cast<TTree*>(fprobe->Get(kTreeName));
        nentries = tprobe ? tprobe->GetEntries() : 0;
        fprobe->Close();
    }
    if (max_entries > 0 && max_entries < nentries) nentries = max_entries;

    std::cout << "make_trigger_eff_hists_tight: " << nentries << " entries with "
              << nthreads << " thread(s), "
              << "xJ(pT) > " << kXjCutTight
              << ", #Delta#phi > 7#pi/8"
              << ", |t_corr| < " << kTimingCutTightNs << " ns"
              << ", bits {16,17,18}" << std::endl;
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
        if (waitpid(pid, &status, 0) == -1) {
            std::cerr << "waitpid error for pid " << pid << std::endl;
            all_ok = false;
        } else if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
            std::cerr << "child " << pid << " failed" << std::endl;
            all_ok = false;
        }
    }
    if (!all_ok) {
        std::cerr << "One or more threads failed; not merging" << std::endl;
        return;
    }

    const std::string thread_glob = stem + "_thread*" + ext;
    const std::string merge_cmd   = Form("hadd -f %s %s", out_base.c_str(), thread_glob.c_str());
    std::cout << "Merging: " << merge_cmd << std::endl;
    if (system(merge_cmd.c_str()) != 0) {
        std::cerr << "hadd failed" << std::endl;
        return;
    }

    const std::string cleanup_cmd = Form("rm -f %s", thread_glob.c_str());
    std::cout << "Cleanup: " << cleanup_cmd << std::endl;
    system(cleanup_cmd.c_str());

    std::cout << "make_trigger_eff_hists_tight: wrote " << out_base << std::endl;
}
