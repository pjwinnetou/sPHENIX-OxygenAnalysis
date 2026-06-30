#include <TChain.h>
#include <TFile.h>
#include <TTree.h>
#include <TSystem.h>
#include <TMath.h>

#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <unistd.h>
#include <sys/wait.h>

#include "../Headers/basicplotutils.h"

using namespace std;

static const int   kMaxJets  = 200;
static const float kXjCut_pp = 0.3f;

static void skimppjet_thread(const vector<string>& files, int thread_id)
{
    TChain* chain = new TChain("ttree");
    for (const auto& f : files) chain->Add(f.c_str());

    Int_t   gl1_scaled[64];
    Float_t z_vertex;
    Float_t leadingunsubjet04_timing;
    Float_t subleadingunsubjet04_timing;
    vector<float>* emcalo_e= nullptr;
    vector<float>* pt_calib = nullptr;
    vector<float>* pt       = nullptr;
    vector<float>* energy   = nullptr;
    vector<float>* eta      = nullptr;
    vector<float>* phi      = nullptr;

    chain->SetBranchStatus("*", 0);
    chain->SetBranchStatus("gl1_trigger_vector_scaled",1);
    chain->SetBranchStatus("z_vertex",1);
    chain->SetBranchStatus("leadingunsubjet04_timing",1);
    chain->SetBranchStatus("subleadingunsubjet04_timing",1);
    chain->SetBranchStatus("unsubjet04_emcal_calo_e",1);
    chain->SetBranchStatus("unsubjet04_pt_calib",1);
    chain->SetBranchStatus("unsubjet04_pt",1);
    chain->SetBranchStatus("unsubjet04_e",1);
    chain->SetBranchStatus("unsubjet04_eta",1);
    chain->SetBranchStatus("unsubjet04_phi",1);

    chain->SetBranchAddress("gl1_trigger_vector_scaled",gl1_scaled);
    chain->SetBranchAddress("z_vertex",&z_vertex);
    chain->SetBranchAddress("leadingunsubjet04_timing",&leadingunsubjet04_timing);
    chain->SetBranchAddress("subleadingunsubjet04_timing",&subleadingunsubjet04_timing);
    chain->SetBranchAddress("unsubjet04_emcal_calo_e",&emcalo_e);
    chain->SetBranchAddress("unsubjet04_pt_calib",&pt_calib);
    chain->SetBranchAddress("unsubjet04_pt",&pt);
    chain->SetBranchAddress("unsubjet04_e",&energy);
    chain->SetBranchAddress("unsubjet04_eta",&eta);
    chain->SetBranchAddress("unsubjet04_phi",&phi);

    TFile* wf = TFile::Open(Form("outree_skimppjet_debug_thread%d.root", thread_id), "RECREATE");
    TTree* wt = new TTree("tree", "pp jet skim R=0.4 (debug)");

    Float_t out_vz;
    Float_t out_lead_timing, out_sub_timing;
    Float_t out_dijet_dphi, out_dijet_xj;
    Bool_t  out_isleadtimecut, out_isDtimecut, out_isdijet;
    Short_t out_nJets;
    Float_t out_jet_pt[kMaxJets];
    Float_t out_jet_pt_calib[kMaxJets];
    Float_t out_jet_e[kMaxJets];
    Float_t out_jet_eta[kMaxJets];
    Float_t out_jet_phi[kMaxJets];
    Float_t out_jet_emfrac[kMaxJets];
    Float_t out_leading_jet_raw_pt;

    wt->Branch("vz",&out_vz,"vz/F");
    wt->Branch("lead_timing",&out_lead_timing,"lead_timing/F");
    wt->Branch("sub_timing",&out_sub_timing,"sub_timing/F");
    wt->Branch("dijet_dphi",&out_dijet_dphi,"dijet_dphi/F");
    wt->Branch("dijet_xj",&out_dijet_xj,"dijet_xj/F");
    wt->Branch("isleadtimecut",&out_isleadtimecut,"isleadtimecut/O");
    wt->Branch("isDtimecut",&out_isDtimecut,"isDtimecut/O");
    wt->Branch("isdijet",&out_isdijet,"isdijet/O");
    wt->Branch("nJets",&out_nJets,"nJets/S");
    wt->Branch("jet_pt",out_jet_pt,  "jet_pt[nJets]/F");
    wt->Branch("jet_pt_calib",  out_jet_pt_calib, "jet_pt_calib[nJets]/F");
    wt->Branch("jet_e", out_jet_e,   "jet_e[nJets]/F");
    wt->Branch("jet_eta",  out_jet_eta,      "jet_eta[nJets]/F");
    wt->Branch("jet_phi",  out_jet_phi,      "jet_phi[nJets]/F");
    wt->Branch("jet_emfrac",  out_jet_emfrac,      "jet_emfrac[nJets]/F");
    wt->Branch("leading_jet_raw_pt",  &out_leading_jet_raw_pt,      "leading_jet_raw_pt/F");

    Long64_t nEntries = chain->GetEntries();
    cout << "Thread " << thread_id << ": " << files.size()
         << " files, " << nEntries << " entries." << endl;

    Long64_t nKept = 0;
    for (Long64_t i = 0; i < nEntries; ++i) {
        if (i % 500000 == 0) cout << "  Thread " << thread_id << ": " << i << "/" << nEntries << " (" << Form("%.1f", 100.*i/nEntries) << "%)" << endl;
        chain->GetEntry(i);

        // Trigger (still a hard cut)
        if (gl1_scaled[kJetTrigBit] == 0) continue;

        // Timing flags (saved, not cut)
        out_isleadtimecut = (std::abs(leadingunsubjet04_timing) < kTimeCut);
        out_isDtimecut    = (std::abs(leadingunsubjet04_timing - subleadingunsubjet04_timing) < kDTimeCut);

        // Multiplicity cap (still a hard cut)
        int njets = 0;
        for (int j = 0; j < (int)pt->size(); ++j) {
            if (energy->at(j) < kEnergyCut) continue;
            ++njets;
        }
        if (njets > kMaxNJets) continue;

        // Leading/subleading pick by energy; also track leading by pt
        int leadidx = -1, subidx = -1;
        float maxe_lead = -1, maxe_sub = -1;
        int leadptidx = -1;
        float maxpt_lead = -1;
        for (int j = 0; j < (int)pt->size(); ++j) {
            float e = energy->at(j);
            if (e > maxe_lead) {
                maxe_sub = maxe_lead;
                subidx   = leadidx;
                maxe_lead = e;
                leadidx  = j;
            }
            else if (e > maxe_sub) {
                maxe_sub = e;  subidx = j;
            }

            float _pt = pt->at(j);
            if (_pt > maxpt_lead) {
                leadptidx = j;
                maxpt_lead = _pt;
            }
        }

        // Dijet flag (saved, not cut)
        float xj   = -999.f;
        float dphi = -999.f;
        out_isdijet = false;
        if (leadidx >= 0 && subidx >= 0) {
            xj = energy->at(subidx) / energy->at(leadidx);
            dphi = std::abs(phi->at(leadidx) - phi->at(subidx));
            if (dphi > M_PI)  dphi = 2*M_PI - dphi;
            if (dphi < -M_PI) dphi = 2*M_PI + dphi;
            out_isdijet = (xj >= kXjCut_pp) && (dphi > kDPhiCut);
        }

        out_leading_jet_raw_pt = (leadptidx >= 0) ? pt->at(leadptidx) : -999.f;

        out_vz          = z_vertex;
        out_lead_timing = leadingunsubjet04_timing;
        out_sub_timing  = subleadingunsubjet04_timing;
        out_dijet_dphi  = dphi;
        out_dijet_xj    = xj;

        out_nJets = 0;
        for (int j = 0; j < (int)pt->size() && out_nJets < kMaxJets; ++j) {
            if (energy->at(j) < kEnergyCut) continue;
            float _eta = eta->at(j);
            if (std::abs(_eta) > kEtaCut) continue;
            out_jet_emfrac[out_nJets]   = emcalo_e->at(j) / energy->at(j);
            out_jet_pt[out_nJets]       = pt->at(j);
            out_jet_pt_calib[out_nJets] = pt_calib->at(j);
            out_jet_e[out_nJets]        = energy->at(j);
            out_jet_eta[out_nJets]      = eta->at(j);
            out_jet_phi[out_nJets]      = phi->at(j);
            ++out_nJets;
        }

        wt->Fill();
        ++nKept;
    }

    cout << "Thread " << thread_id << " done: kept " << nKept << " / " << nEntries << " events." << endl;

    wt->Write();
    wf->Close();
    delete chain;
}

// ──────────────────────────────────────────────────────────────────────────────
void skimppjet_parallel_debug(int nthreads = 8)
{
    const char* dataDir = "/sphenix/user/hanpuj/Dataset/Data/";

    vector<string> allFiles;
    void* dirp = gSystem->OpenDirectory(dataDir);
    if (!dirp) { cerr << "ERROR: cannot open " << dataDir << endl; return; }
    const char* entry;
    while ((entry = gSystem->GetDirEntry(dirp))) {
        TString fname(entry);
        if (!fname.EndsWith(".root")) continue;
        allFiles.push_back(string(dataDir) + entry);
    }
    gSystem->FreeDirectory(dirp);

    if (allFiles.empty()) { cerr << "No files found in " << dataDir << endl; return; }
    if (nthreads < 1) nthreads = 1;

    cout << "Found " << allFiles.size() << " files, splitting across "
         << nthreads << " processes." << endl;

    int filesPerThread = (allFiles.size() + nthreads - 1) / nthreads;

    vector<pid_t> pids;
    for (int i = 0; i < nthreads; ++i) {
        int start = i * filesPerThread;
        int end   = min((int)allFiles.size(), start + filesPerThread);
        if (start >= (int)allFiles.size()) break;

        vector<string> myFiles(allFiles.begin() + start, allFiles.begin() + end);

        pid_t pid = fork();
        if (pid == 0) {
            skimppjet_thread(myFiles, i);
            _exit(0);
        } else if (pid < 0) {
            cerr << "Fork failed for thread " << i << endl;
            break;
        }
        pids.push_back(pid);
    }

    bool all_ok = true;
    for (pid_t pid : pids) {
        int status = 0;
        if (waitpid(pid, &status, 0) == -1) {
            cerr << "Error waiting for pid " << pid << endl;
            all_ok = false;
        } else if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
            cerr << "Process " << pid << " exited with error!" << endl;
            all_ok = false;
        }
    }
    if (!all_ok) { cerr << "One or more threads failed." << endl; return; }

    const string outname   = "outree_skimppjet_debug_merged.root";
    const string merge_cmd = Form("hadd -f %s outree_skimppjet_debug_thread*.root", outname.c_str());
    cout << "Merging: " << merge_cmd << endl;
    if (system(merge_cmd.c_str()) != 0) { cerr << "hadd failed!" << endl; return; }

    const string rm_cmd = "rm outree_skimppjet_debug_thread*.root";
    cout << "Cleaning up: " << rm_cmd << endl;
    system(rm_cmd.c_str());

    cout << "Done!! Output: " << outname << endl;
}
