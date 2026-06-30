#include <iostream>
#include <fstream>
#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>

#include <TFile.h>
#include <TTree.h>
#include <TF1.h>
#include <TGraphAsymmErrors.h>
#include "TROOT.h"
#include "TSystem.h"
#include <TEfficiency.h>
#include <TMath.h>

#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
#include "eff_kbjeffrey_helper.h"

using namespace std;

// MBD trigger-efficiency, event-level (one entry per event).
//
// Per event:
//   1. Pick leading subjet by energy with |eta|<0.7 and -5 ns < jet_sub_time < 0 ns
//      (raw jet_sub_time, no MBD-t0 subtraction).
//   2. Fill hdenall_* with the leading subjet E (and pT) always; fill hnumall_*
//      only if the event has MBD coincidence (vz>-990 && north>0 && south>0).
//
// Histogram names hnumall_* / hdenall_* / heffall_* are preserved so that
// fit_mbdeff_effall.C and the HistMaker consumers do not need any change.
// Semantic shift: they now count events keyed on the leading-jet quantities,
// no longer per-jet.
//
// applyDijetCut=false  → no dijet filter (inclusive, "dijet0").
// applyDijetCut=true   → keep only events passing passes_dijet_selection().

namespace {

constexpr const char* kInputFile =
    "../Skimmer/outree_skimjet_data_for_trigger_jet12_merged.root";
constexpr const char* kTimingShiftFile =
    "../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_jet12.root";
constexpr const char* kTimingShiftFitName = "f_timing_shift_dijet1";

constexpr int kCentBins = nCentBins + 1;  // 4 cent + 1 inclusive

struct HistSet {
    TH1D* hnumall[kCentBins]    = {nullptr};
    TH1D* hdenall[kCentBins]    = {nullptr};
    TH1D* hnumall_pt[kCentBins] = {nullptr};
    TH1D* hdenall_pt[kCentBins] = {nullptr};
};

void make_hist_set(HistSet& hs, const std::string& suffix = "")
{
    for (int i = 0; i < kCentBins; ++i) {
        const std::string cent_tag = (i == nCentBins) ? "all" : Form("cent%d", i);
        hs.hnumall[i]    = new TH1D(Form("hnumall_%s%s", cent_tag.c_str(), suffix.c_str()),
                                    ";leading jet energy [GeV];Counts", 100, 0, 100);
        hs.hdenall[i]    = new TH1D(Form("hdenall_%s%s", cent_tag.c_str(), suffix.c_str()),
                                    ";leading jet energy [GeV];Counts", 100, 0, 100);
        hs.hnumall_pt[i] = new TH1D(Form("hnumall_pt_%s%s", cent_tag.c_str(), suffix.c_str()),
                                    ";leading jet p_{T}^{calib} [GeV];Counts", 100, 0, 100);
        hs.hdenall_pt[i] = new TH1D(Form("hdenall_pt_%s%s", cent_tag.c_str(), suffix.c_str()),
                                    ";leading jet p_{T}^{calib} [GeV];Counts", 100, 0, 100);
        for (TH1D* h : {hs.hnumall[i], hs.hdenall[i], hs.hnumall_pt[i], hs.hdenall_pt[i]}) {
            h->Sumw2();
            h->SetDirectory(nullptr);
        }
    }
}

void delete_hist_set(HistSet& hs)
{
    for (int i = 0; i < kCentBins; ++i) {
        delete hs.hnumall[i];    hs.hnumall[i]    = nullptr;
        delete hs.hdenall[i];    hs.hdenall[i]    = nullptr;
        delete hs.hnumall_pt[i]; hs.hnumall_pt[i] = nullptr;
        delete hs.hdenall_pt[i]; hs.hdenall_pt[i] = nullptr;
    }
}

void write_hist_set(TFile* fdest, const HistSet& hs)
{
    fdest->cd();
    for (int i = 0; i < kCentBins; ++i) {
        for (TH1D* h : {hs.hnumall[i], hs.hdenall[i], hs.hnumall_pt[i], hs.hdenall_pt[i]}) {
            h->Write(h->GetName(), TObject::kOverwrite);
        }
    }
}

bool read_hist_set_into(TFile* fsrc, HistSet& hs, const std::string& suffix)
{
    if (!fsrc || fsrc->IsZombie()) return false;
    for (int i = 0; i < kCentBins; ++i) {
        const std::string cent_tag = (i == nCentBins) ? "all" : Form("cent%d", i);
        hs.hnumall[i]    = static_cast<TH1D*>(fsrc->Get(Form("hnumall_%s%s",    cent_tag.c_str(), suffix.c_str())));
        hs.hdenall[i]    = static_cast<TH1D*>(fsrc->Get(Form("hdenall_%s%s",    cent_tag.c_str(), suffix.c_str())));
        hs.hnumall_pt[i] = static_cast<TH1D*>(fsrc->Get(Form("hnumall_pt_%s%s", cent_tag.c_str(), suffix.c_str())));
        hs.hdenall_pt[i] = static_cast<TH1D*>(fsrc->Get(Form("hdenall_pt_%s%s", cent_tag.c_str(), suffix.c_str())));
        if (!hs.hnumall[i] || !hs.hdenall[i] || !hs.hnumall_pt[i] || !hs.hdenall_pt[i]) return false;
        for (TH1D* h : {hs.hnumall[i], hs.hdenall[i], hs.hnumall_pt[i], hs.hdenall_pt[i]}) {
            h->SetDirectory(nullptr);
        }
    }
    return true;
}

void add_hist_set(HistSet& dst, const HistSet& src)
{
    for (int i = 0; i < kCentBins; ++i) {
        dst.hnumall[i]   ->Add(src.hnumall[i]);
        dst.hdenall[i]   ->Add(src.hdenall[i]);
        dst.hnumall_pt[i]->Add(src.hnumall_pt[i]);
        dst.hdenall_pt[i]->Add(src.hdenall_pt[i]);
    }
}

bool run_range(Long64_t start, Long64_t end, HistSet& hs,
               const bool applyDijetCut)
{
    TFile* f = TFile::Open(kInputFile, "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "dombdeff worker: cannot open " << kInputFile << std::endl;
        return false;
    }
    TTree* t = static_cast<TTree*>(f->Get("tree"));
    if (!t) {
        std::cerr << "dombdeff worker: missing tree" << std::endl;
        f->Close();
        return false;
    }

    t->SetBranchStatus("*", 0);
    for (const char* b : {"vz","mbd_charge_sum","mbd_nhits_north","mbd_nhits_south",
                          "nJetsSub","jet_sub_e","jet_sub_eta","jet_sub_phi",
                          "jet_sub_time","jet_sub_calib_pt"}) {
        t->SetBranchStatus(b, 1);
    }

    Float_t   vz, mbd_charge_sum;
    Short_t   mbd_nhits_north, mbd_nhits_south, nJetsSub;
    Float_t   jet_sub_e[300], jet_sub_eta[300], jet_sub_phi[300],
              jet_sub_time[300], jet_sub_calib_pt[300];

    t->SetBranchAddress("vz",                &vz);
    t->SetBranchAddress("mbd_charge_sum",    &mbd_charge_sum);
    t->SetBranchAddress("mbd_nhits_north",   &mbd_nhits_north);
    t->SetBranchAddress("mbd_nhits_south",   &mbd_nhits_south);
    t->SetBranchAddress("nJetsSub",          &nJetsSub);
    t->SetBranchAddress("jet_sub_e",         jet_sub_e);
    t->SetBranchAddress("jet_sub_eta",       jet_sub_eta);
    t->SetBranchAddress("jet_sub_phi",       jet_sub_phi);
    t->SetBranchAddress("jet_sub_time",      jet_sub_time);
    t->SetBranchAddress("jet_sub_calib_pt",  jet_sub_calib_pt);

    const Long64_t nentries = t->GetEntries();
    if (end > nentries) end = nentries;

    for (Long64_t i = start; i < end; ++i) {
        t->GetEntry(i);
        if (i % 5000000 == 0) {
            std::cout << "[pid " << getpid() << "] entry " << i << "/" << nentries
                      << " (" << Form("%.2f", 100.0 * (double)(i - start) / std::max((Long64_t)1, end - start))
                      << "% of slice)" << std::endl;
        }

        if (applyDijetCut && !passes_dijet_selection(nJetsSub, jet_sub_e, jet_sub_phi)) continue;

        const int thiscentbin = FindCentBin(mbd_charge_sum);
        const bool mbd_coincidence = (vz > -990 && mbd_nhits_north > 0 && mbd_nhits_south > 0);

        // Leading subjet (max E) with |eta|<0.7 and -5 ns < jet_sub_time < 0 ns.
        // Raw jet_sub_time is used (no MBD-t0 subtraction): the denominator
        // includes events without MBD coincidence where mbd_mean_time is
        // undefined. The window is asymmetric to track the prompt jet peak.
        int leadidx = -1;
        float maxe = -1.0f;
        for (int j = 0; j < nJetsSub; ++j) {
            if (std::abs(jet_sub_eta[j]) >= 0.7f) continue;
            if (jet_sub_e[j] > maxe) { maxe = jet_sub_e[j]; leadidx = j; }
        }
        if (leadidx < 0) continue;
        const double t_lead = jet_sub_time[leadidx];
        if (TMath::IsNaN(t_lead) || t_lead <= -5.0f || t_lead >= 0.0f) continue;

        const float e_lead  = jet_sub_e[leadidx];
        const float pt_lead = jet_sub_calib_pt[leadidx];

        hs.hdenall[nCentBins]   ->Fill(e_lead);
        hs.hdenall_pt[nCentBins]->Fill(pt_lead);
        if (thiscentbin >= 0) {
            hs.hdenall[thiscentbin]   ->Fill(e_lead);
            hs.hdenall_pt[thiscentbin]->Fill(pt_lead);
        }
        if (mbd_coincidence) {
            hs.hnumall[nCentBins]   ->Fill(e_lead);
            hs.hnumall_pt[nCentBins]->Fill(pt_lead);
            if (thiscentbin >= 0) {
                hs.hnumall[thiscentbin]   ->Fill(e_lead);
                hs.hnumall_pt[thiscentbin]->Fill(pt_lead);
            }
        }
    }

    f->Close();
    return true;
}

void compute_efficiencies(const HistSet& hs,
                          std::vector<TH1D*>& heffall,
                          std::vector<TH1D*>& heffall_pt,
                          std::vector<TGraphAsymmErrors*>& geffall,
                          std::vector<TGraphAsymmErrors*>& geffall_pt)
{
    heffall   .assign(kCentBins, nullptr);
    heffall_pt.assign(kCentBins, nullptr);
    geffall   .assign(kCentBins, nullptr);
    geffall_pt.assign(kCentBins, nullptr);
    for (int i = 0; i < kCentBins; ++i) {
        const std::string cent_tag = (i == nCentBins) ? "all" : Form("cent%d", i);
        auto p2 = mbdeff::compute_eff_pair(hs.hnumall[i],    hs.hdenall[i],
                                           std::string("heffall_")    + cent_tag);
        auto p4 = mbdeff::compute_eff_pair(hs.hnumall_pt[i], hs.hdenall_pt[i],
                                           std::string("heffall_pt_") + cent_tag);
        heffall   [i] = p2.h; geffall   [i] = p2.g;
        heffall_pt[i] = p4.h; geffall_pt[i] = p4.g;
    }
}

}  // namespace

void dombdeff(const bool applyDijetCut = false, int nworkers = 32)
{
    const std::string fout_name = applyDijetCut ? "mbdeff_dijet1.root" : "mbdeff_dijet0.root";
    const std::string tag       = applyDijetCut ? "dijet1" : "dijet0";

    TFile* fprobe = TFile::Open(kInputFile, "READ");
    if (!fprobe || fprobe->IsZombie()) {
        std::cerr << "dombdeff: cannot open " << kInputFile << std::endl;
        return;
    }
    TTree* tprobe = static_cast<TTree*>(fprobe->Get("tree"));
    const Long64_t nentries = tprobe ? tprobe->GetEntries() : 0;
    fprobe->Close();

    if (nworkers < 1) nworkers = 1;
    if (nentries > 0 && nworkers > nentries) nworkers = static_cast<int>(nentries);

    HistSet merged{};
    make_hist_set(merged);

    if (nworkers == 1 || nentries == 0) {
        std::cout << "dombdeff: serial mode, nentries=" << nentries << std::endl;
        if (!run_range(0, nentries, merged, applyDijetCut)) {
            std::cerr << "dombdeff: serial run failed" << std::endl;
            delete_hist_set(merged);
            return;
        }
    } else {
        std::vector<Long64_t> starts(nworkers, 0);
        std::vector<Long64_t> ends(nworkers, 0);
        for (int iw = 0; iw < nworkers; ++iw) {
            starts[iw] = (nentries * iw) / nworkers;
            ends[iw]   = (nentries * (iw + 1)) / nworkers;
        }

        std::vector<pid_t> pids(nworkers, 0);
        std::vector<std::string> partials(nworkers);
        std::cout << "dombdeff: launching " << nworkers << " workers for "
                  << nentries << " entries (" << tag << ")" << std::endl;
        for (int iw = 0; iw < nworkers; ++iw) {
            partials[iw] = Form("parallel_tmp_mbdeff_%s_worker%d.root", tag.c_str(), iw);
            const pid_t pid = fork();
            if (pid < 0) {
                std::cerr << "fork() failed for worker " << iw << std::endl;
                pids[iw] = -1;
                continue;
            }
            if (pid == 0) {
                // child
                HistSet worker{};
                make_hist_set(worker, Form("_worker%d", iw));
                const bool ok = run_range(starts[iw], ends[iw], worker, applyDijetCut);
                TFile* fpart = TFile::Open(partials[iw].c_str(), "RECREATE");
                if (fpart && !fpart->IsZombie()) {
                    write_hist_set(fpart, worker);
                    fpart->Close();
                }
                delete_hist_set(worker);
                gSystem->Exit(ok ? 0 : 1);
            }
            pids[iw] = pid;
        }

        bool workers_ok = true;
        for (int iw = 0; iw < nworkers; ++iw) {
            if (pids[iw] <= 0) { workers_ok = false; continue; }
            int status = 0;
            waitpid(pids[iw], &status, 0);
            if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
                std::cerr << "worker " << iw << " exit status " << status << std::endl;
                workers_ok = false;
            }
        }
        if (!workers_ok) {
            std::cerr << "Parallel mbdeff worker failure" << std::endl;
            delete_hist_set(merged);
            return;
        }

        for (int iw = 0; iw < nworkers; ++iw) {
            TFile* fpart = TFile::Open(partials[iw].c_str(), "READ");
            HistSet wr{};
            if (!read_hist_set_into(fpart, wr, Form("_worker%d", iw))) {
                std::cerr << "Failed to read partial " << partials[iw] << std::endl;
                if (fpart) fpart->Close();
                delete_hist_set(merged);
                return;
            }
            add_hist_set(merged, wr);
            delete_hist_set(wr);
            fpart->Close();
            std::remove(partials[iw].c_str());
        }
    }

    std::vector<TH1D*>              heffall,    heffall_pt;
    std::vector<TGraphAsymmErrors*> geffall,    geffall_pt;
    compute_efficiencies(merged, heffall, heffall_pt, geffall, geffall_pt);

    auto write_all_to = [&](TFile* fdest) {
        if (!fdest) return;
        fdest->cd();
        for (int i = 0; i < kCentBins; ++i) {
            const std::string cent_tag = (i == nCentBins) ? "all" : Form("cent%d", i);
            merged.hnumall[i]   ->Write(Form("hnumall_%s",      cent_tag.c_str()), TObject::kOverwrite);
            merged.hdenall[i]   ->Write(Form("hdenall_%s",      cent_tag.c_str()), TObject::kOverwrite);
            heffall[i]          ->Write(Form("heffall_%s",      cent_tag.c_str()), TObject::kOverwrite);
            geffall[i]          ->Write(Form("g_heffall_%s",    cent_tag.c_str()), TObject::kOverwrite);
            merged.hnumall_pt[i]->Write(Form("hnumall_pt_%s",   cent_tag.c_str()), TObject::kOverwrite);
            merged.hdenall_pt[i]->Write(Form("hdenall_pt_%s",   cent_tag.c_str()), TObject::kOverwrite);
            heffall_pt[i]       ->Write(Form("heffall_pt_%s",   cent_tag.c_str()), TObject::kOverwrite);
            geffall_pt[i]       ->Write(Form("g_heffall_pt_%s", cent_tag.c_str()), TObject::kOverwrite);
        }
    };

    TFile* fout = new TFile(fout_name.c_str(), "recreate");
    TFile* fcompat = (!applyDijetCut) ? new TFile("mbdeff.root", "recreate") : nullptr;
    write_all_to(fout);
    write_all_to(fcompat);
    fout->Close();
    if (fcompat) fcompat->Close();

    for (TH1D*              h : heffall)    delete h;
    for (TH1D*              h : heffall_pt) delete h;
    for (TGraphAsymmErrors* g : geffall)    delete g;
    for (TGraphAsymmErrors* g : geffall_pt) delete g;
    delete_hist_set(merged);

    std::cout << "dombdeff: wrote " << fout_name
              << (applyDijetCut ? "" : " (and legacy mbdeff.root)") << std::endl;
}
