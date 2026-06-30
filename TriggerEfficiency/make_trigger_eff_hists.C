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

// Trigger-efficiency-style spectra from the raw MBOnly TTree.
//
// Selection (matches the nominal data analysis):
//   - ScaledTriggerBit[14] == 1                       (event-level trigger filter)
//   - PassAnalysisEventCut(vz, mbd_nhits_*, mbd_qsum)
//   - per subjet: |eta| < 0.7
//   - per subjet: |t_corr| < kSubJetMbdTimeCut
//       t_corr = (jet_sub_meantime - mbd_mean_time) - f_timing_shift_dijet1->Eval(jetfrac_sub_emcal)
//
// One pass over the input fills both selection variants:
//   *_dijet0  — no dijet event filter (all events that pass event/jet selection)
//   *_dijet1  — additionally require passes_dijet_selection(nJetsSub, jet_sub_e, jet_sub_phi)
// For each variant, four histograms are filled:
//   h_sub_jet_pt_calib_mb_<tag>        / h_sub_jet_pt_calib_livebit18_<tag>
//   h_sub_jet_e_mb_<tag>               / h_sub_jet_e_livebit18_<tag>
//
// Multi-threaded via fork(); each thread writes its own ROOT file and the
// parent merges them with hadd. Pattern mirrors Skimmer/skimjet_parallel_trigger.cc.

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

// Two dijet variants filled in the same pass.
//   dijet0 — no dijet event filter (inclusive)
//   dijet1 — passes_dijet_selection (lead/sublead found globally by energy
//            across all subjets, no eta filter on the dijet test itself)
constexpr int kNDijet = 2;
const char* const kDijetTag[kNDijet] = {"dijet0", "dijet1"};

// Run-number filtering:
//   - kBadRuns are dropped event-wide (never fill any histogram).
//   - kDipRuns are additionally dropped only in the "_excldip" variant.
// The "_excldip" set lets us see what the trigger-efficiency shape looks like
// when the two anomalous late-run spikes seen in c_miss_vs_run_e16_19 are
// removed; the nominal set still excludes the always-bad runs.
constexpr int kNExcl = 2;
const char* const kExclTag[kNExcl] = {"", "_excldip"};

inline bool is_bad_run(int r)
{
    return r == 82522 || r == 82523 || r == 82524 || r == 82525 || r == 82526;
}
inline bool is_dip_run(int r)
{
    return r == 82700 || r == 82702;
}


struct HistSet {
    // [excl][dijet]: excl=0 nominal (excludes only kBadRuns), excl=1 _excldip
    // (also excludes kDipRuns). dijet=0 inclusive, dijet=1 passes_dijet_selection.
    // Leading subjet = max jet_sub_e across all subjets with valid energy
    // (no eta/timing pre-filter); the picked leading must then pass eta+timing.
    TH1D* h_pt_mb_lead[kNExcl][kNDijet]        = {};
    TH1D* h_pt_livebit18_lead[kNExcl][kNDijet] = {};
    TH1D* h_e_mb_lead[kNExcl][kNDijet]         = {};
    TH1D* h_e_livebit18_lead[kNExcl][kNDijet]  = {};
    // Leading subjet, additionally required to satisfy |eta|<0.6.
    TH1D* h_pt_mb_lead06[kNExcl][kNDijet]        = {};
    TH1D* h_pt_livebit18_lead06[kNExcl][kNDijet] = {};
    TH1D* h_e_mb_lead06[kNExcl][kNDijet]         = {};
    TH1D* h_e_livebit18_lead06[kNExcl][kNDijet]  = {};
};

constexpr float kJetEtaCutLead06 = 0.6f;

void make_hist_set(HistSet& hs)
{
    for (int e = 0; e < kNExcl; ++e) {
        const std::string et = kExclTag[e];
        for (int d = 0; d < kNDijet; ++d) {
            const std::string dt = kDijetTag[d];

            hs.h_pt_mb_lead[e][d] = new TH1D(Form("h_sub_jet_pt_calib_mb_lead_%s%s", dt.c_str(), et.c_str()),
                                             ";leading p_{T}^{calib.} [GeV];Counts", 100, 0, 100);
            hs.h_pt_livebit18_lead[e][d] = new TH1D(Form("h_sub_jet_pt_calib_livebit18_lead_%s%s", dt.c_str(), et.c_str()),
                                                    ";leading p_{T}^{calib.} [GeV];Counts", 100, 0, 100);
            hs.h_e_mb_lead[e][d] = new TH1D(Form("h_sub_jet_e_mb_lead_%s%s", dt.c_str(), et.c_str()),
                                            ";leading Jet energy [GeV];Counts", 100, 0, 100);
            hs.h_e_livebit18_lead[e][d] = new TH1D(Form("h_sub_jet_e_livebit18_lead_%s%s", dt.c_str(), et.c_str()),
                                                   ";leading Jet energy [GeV];Counts", 100, 0, 100);

            hs.h_pt_mb_lead06[e][d] = new TH1D(Form("h_sub_jet_pt_calib_mb_lead06_%s%s", dt.c_str(), et.c_str()),
                                               ";leading p_{T}^{calib.} [GeV] (|#eta|<0.6);Counts", 100, 0, 100);
            hs.h_pt_livebit18_lead06[e][d] = new TH1D(Form("h_sub_jet_pt_calib_livebit18_lead06_%s%s", dt.c_str(), et.c_str()),
                                                      ";leading p_{T}^{calib.} [GeV] (|#eta|<0.6);Counts", 100, 0, 100);
            hs.h_e_mb_lead06[e][d] = new TH1D(Form("h_sub_jet_e_mb_lead06_%s%s", dt.c_str(), et.c_str()),
                                              ";leading Jet energy [GeV] (|#eta|<0.6);Counts", 100, 0, 100);
            hs.h_e_livebit18_lead06[e][d] = new TH1D(Form("h_sub_jet_e_livebit18_lead06_%s%s", dt.c_str(), et.c_str()),
                                                     ";leading Jet energy [GeV] (|#eta|<0.6);Counts", 100, 0, 100);

            for (TH1D* h : {hs.h_pt_mb_lead[e][d], hs.h_pt_livebit18_lead[e][d],
                            hs.h_e_mb_lead[e][d], hs.h_e_livebit18_lead[e][d],
                            hs.h_pt_mb_lead06[e][d], hs.h_pt_livebit18_lead06[e][d],
                            hs.h_e_mb_lead06[e][d], hs.h_e_livebit18_lead06[e][d]}) {
                h->Sumw2();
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

    // Prefetch baskets of the active branches — eliminates the random-seek
    // pattern that otherwise dominates wall time when many fork threads read
    // the same TTree from GPFS.
    t->SetCacheSize(100 * 1024 * 1024);  // 100 MB per thread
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

    // Output file + histograms owned by this thread's TFile so hadd sees them.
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
        if (is_bad_run(RunNumber)) continue;  // always-bad runs, dropped event-wide

        const bool live18    = LiveTriggerBit[kLiveBitJet];
        const bool is_dijet  = passes_dijet_selection(nJetsSub, jet_sub_e, jet_sub_phi);
        const bool dip_event = is_dip_run(RunNumber);
        const int  max_excl  = dip_event ? 1 : kNExcl;  // skip _excldip fills for dip runs
        const float mbd_mean_time_safe = std::isfinite(mbd_mean_time) ? mbd_mean_time : -999.f;

        // Find the ABSOLUTE leading subjet (max jet_sub_e over all subjets
        // with valid energy, no eta/timing pre-filter), then apply eta+timing
        // to that single candidate. Events whose absolute leading fails the
        // eta cut (|eta|<0.7 for _lead, |eta|<0.6 for _lead06) or the timing
        // cut are dropped from the corresponding fills.
        int   lead_idx_abs  = -1;
        float lead_maxe_abs = -1.0f;
        for (int j = 0; j < nJetsSub; ++j) {
            if (jet_sub_e[j] < 0) continue;
            if (jet_sub_e[j] > lead_maxe_abs) {
                lead_maxe_abs = jet_sub_e[j];
                lead_idx_abs  = j;
            }
        }
        int lead_idx   = -1;
        int lead_idx06 = -1;
        if (lead_idx_abs >= 0) {
            const int    ja        = lead_idx_abs;
            const double tabs      = jet_sub_meantime[ja] - mbd_mean_time_safe;
            const double tcorr_abs = tabs - f_timing_shift_local->Eval(jetfrac_sub_emcal[ja]);
            const bool timing_ok   = !TMath::IsNaN(tcorr_abs) &&
                                     std::abs(tcorr_abs) < kSubJetMbdTimeCut;
            if (timing_ok && std::abs(jet_sub_eta[ja]) < jet_eta_cut)        lead_idx   = ja;
            if (timing_ok && std::abs(jet_sub_eta[ja]) < kJetEtaCutLead06)   lead_idx06 = ja;
        }

        // Leading-jet fill (once per event, if any subjet passed selection).
        if (lead_idx >= 0) {
            const double pt_lead = ApplyOOInSituJESCorrection(jet_sub_calib_pt[lead_idx]);
            const double e_lead  = jet_sub_e[lead_idx];
            for (int ex = 0; ex < max_excl; ++ex) {
                hs.h_pt_mb_lead[ex][0]->Fill(pt_lead);
                hs.h_e_mb_lead[ex][0] ->Fill(e_lead);
                if (live18) {
                    hs.h_pt_livebit18_lead[ex][0]->Fill(pt_lead);
                    hs.h_e_livebit18_lead[ex][0] ->Fill(e_lead);
                }
                if (is_dijet) {
                    hs.h_pt_mb_lead[ex][1]->Fill(pt_lead);
                    hs.h_e_mb_lead[ex][1] ->Fill(e_lead);
                    if (live18) {
                        hs.h_pt_livebit18_lead[ex][1]->Fill(pt_lead);
                        hs.h_e_livebit18_lead[ex][1] ->Fill(e_lead);
                    }
                }
            }
        }

        // Leading-jet fill restricted to |eta|<0.6 (re-selected within the
        // tighter window, independent of lead_idx).
        if (lead_idx06 >= 0) {
            const double pt_lead06 = ApplyOOInSituJESCorrection(jet_sub_calib_pt[lead_idx06]);
            const double e_lead06  = jet_sub_e[lead_idx06];
            for (int ex = 0; ex < max_excl; ++ex) {
                hs.h_pt_mb_lead06[ex][0]->Fill(pt_lead06);
                hs.h_e_mb_lead06[ex][0] ->Fill(e_lead06);
                if (live18) {
                    hs.h_pt_livebit18_lead06[ex][0]->Fill(pt_lead06);
                    hs.h_e_livebit18_lead06[ex][0] ->Fill(e_lead06);
                }
                if (is_dijet) {
                    hs.h_pt_mb_lead06[ex][1]->Fill(pt_lead06);
                    hs.h_e_mb_lead06[ex][1] ->Fill(e_lead06);
                    if (live18) {
                        hs.h_pt_livebit18_lead06[ex][1]->Fill(pt_lead06);
                        hs.h_e_livebit18_lead06[ex][1] ->Fill(e_lead06);
                    }
                }
            }
        }
    }

    wf->cd();
    for (int ex = 0; ex < kNExcl; ++ex) {
        for (int d = 0; d < kNDijet; ++d) {
            hs.h_pt_mb_lead[ex][d]         ->Write();
            hs.h_pt_livebit18_lead[ex][d]  ->Write();
            hs.h_e_mb_lead[ex][d]          ->Write();
            hs.h_e_livebit18_lead[ex][d]   ->Write();
            hs.h_pt_mb_lead06[ex][d]       ->Write();
            hs.h_pt_livebit18_lead06[ex][d]->Write();
            hs.h_e_mb_lead06[ex][d]        ->Write();
            hs.h_e_livebit18_lead06[ex][d] ->Write();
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

void make_trigger_eff_hists(const char* infile = kDefaultInput,
                            const char* outfile = "trigger_eff_hists_part1.root",
                            int nthreads = 20,
                            Long64_t max_entries = -1)
{
    if (nthreads < 1) nthreads = 1;

    Long64_t nentries = 0;
    {
        TFile* fprobe = TFile::Open(infile, "READ");
        if (!fprobe || fprobe->IsZombie()) {
            std::cerr << "make_trigger_eff_hists: cannot open " << infile << std::endl;
            return;
        }
        TTree* tprobe = static_cast<TTree*>(fprobe->Get(kTreeName));
        nentries = tprobe ? tprobe->GetEntries() : 0;
        fprobe->Close();
    }
    if (max_entries > 0 && max_entries < nentries) nentries = max_entries;

    std::cout << "make_trigger_eff_hists: " << nentries << " entries with "
              << nthreads << " thread(s)" << std::endl;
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

    std::cout << "make_trigger_eff_hists: wrote " << out_base << std::endl;
}
