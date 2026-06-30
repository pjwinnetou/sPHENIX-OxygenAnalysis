#include <TFile.h>
#include <TTree.h>
#include <TH1F.h>
#include <TSystem.h>
#include <TMath.h>

#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <unistd.h>
#include <sys/wait.h>

using namespace std;

static const int   kMaxJets = 200;
static const float kEtaCut  = 0.7f;
static const float kVzCut   = 60.0f;

static const int   kNbins = 100;
static const float kPtMin = 0.f;
static const float kPtMax = 100.f;

// 3 selection stages x 2 vz options x 2 variables
static const char* kSelName[3] = {"eta", "etaDijet", "etaDijetTime"};
static const char* kVzName [2] = {"vzAll", "vz60"};
static const char* kVarName[2] = {"pt", "ptcalib"};

static void producer_thread(const string& fname, Long64_t i0, Long64_t i1, int tid)
{
    TFile* fin = TFile::Open(fname.c_str(), "READ");
    if (!fin || fin->IsZombie()) { cerr << "tid " << tid << " cannot open " << fname << endl; _exit(1); }
    TTree* tr = (TTree*)fin->Get("tree");
    if (!tr) { cerr << "tid " << tid << " no tree" << endl; _exit(1); }

    Float_t vz;
    Bool_t  isleadtimecut, isDtimecut, isdijet;
    Short_t nJets;
    Float_t jet_pt[kMaxJets];
    Float_t jet_pt_calib[kMaxJets];
    Float_t jet_eta[kMaxJets];

    tr->SetBranchStatus("*", 0);
    for (const char* b : {"vz","isleadtimecut","isDtimecut","isdijet","nJets","jet_pt","jet_pt_calib","jet_eta"})
        tr->SetBranchStatus(b, 1);

    tr->SetBranchAddress("vz", &vz);
    tr->SetBranchAddress("isleadtimecut", &isleadtimecut);
    tr->SetBranchAddress("isDtimecut",    &isDtimecut);
    tr->SetBranchAddress("isdijet",       &isdijet);
    tr->SetBranchAddress("nJets",         &nJets);
    tr->SetBranchAddress("jet_pt",        jet_pt);
    tr->SetBranchAddress("jet_pt_calib",  jet_pt_calib);
    tr->SetBranchAddress("jet_eta",       jet_eta);

    TH1F* h[3][2][2];
    for (int s=0; s<3; ++s) for (int v=0; v<2; ++v) for (int k=0; k<2; ++k) {
        h[s][v][k] = new TH1F(Form("h_%s_%s_%s", kSelName[s], kVzName[v], kVarName[k]),
                              Form(";jet p_{T} [GeV/c];Counts"),
                              kNbins, kPtMin, kPtMax);
        h[s][v][k]->Sumw2();
    }

    cout << "tid " << tid << ": entries [" << i0 << "," << i1 << ")" << endl;
    for (Long64_t i = i0; i < i1; ++i) {
        if ((i - i0) % 2000000 == 0)
            cout << "  tid " << tid << ": " << (i - i0) << " / " << (i1 - i0) << endl;
        tr->GetEntry(i);

        bool pass_vz60  = (std::abs(vz) < kVzCut);
        bool pass_dijet = isdijet;
        bool pass_time  = (isleadtimecut && isDtimecut);

        for (int j = 0; j < nJets; ++j) {
            if (std::abs(jet_eta[j]) >= kEtaCut) continue;
            const float pt_raw  = jet_pt[j];
            const float pt_cal  = jet_pt_calib[j];

            h[0][0][0]->Fill(pt_raw); h[0][0][1]->Fill(pt_cal);
            if (pass_vz60)        { h[0][1][0]->Fill(pt_raw); h[0][1][1]->Fill(pt_cal); }

            if (pass_dijet) {
                h[1][0][0]->Fill(pt_raw); h[1][0][1]->Fill(pt_cal);
                if (pass_vz60)    { h[1][1][0]->Fill(pt_raw); h[1][1][1]->Fill(pt_cal); }

                if (pass_time) {
                    h[2][0][0]->Fill(pt_raw); h[2][0][1]->Fill(pt_cal);
                    if (pass_vz60){ h[2][1][0]->Fill(pt_raw); h[2][1][1]->Fill(pt_cal); }
                }
            }
        }
    }

    TFile* fout = TFile::Open(Form("hist_ppYieldBkg_controlled_thread%d.root", tid), "RECREATE");
    for (int s=0; s<3; ++s) for (int v=0; v<2; ++v) for (int k=0; k<2; ++k) h[s][v][k]->Write();
    fout->Close();
    fin->Close();
    delete fin;
}

void make_controlled_hists_parallel(int nthreads = 8)
{
    const string fname = "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Skimmer/outree_skimppjet_debug_merged.root";

    TFile* fin = TFile::Open(fname.c_str(), "READ");
    if (!fin || fin->IsZombie()) { cerr << "Cannot open " << fname << endl; return; }
    TTree* tr = (TTree*)fin->Get("tree");
    Long64_t nE = tr->GetEntries();
    fin->Close(); delete fin;

    cout << "Total entries: " << nE << ", splitting across " << nthreads << " procs." << endl;
    Long64_t chunk = (nE + nthreads - 1) / nthreads;

    vector<pid_t> pids;
    for (int i = 0; i < nthreads; ++i) {
        Long64_t s = (Long64_t)i * chunk;
        Long64_t e = std::min(nE, s + chunk);
        if (s >= nE) break;

        pid_t pid = fork();
        if (pid == 0) {
            producer_thread(fname, s, e, i);
            _exit(0);
        } else if (pid < 0) {
            cerr << "Fork failed " << i << endl;
            break;
        }
        pids.push_back(pid);
    }

    bool ok = true;
    for (pid_t p : pids) {
        int st = 0;
        if (waitpid(p, &st, 0) == -1) { cerr << "waitpid err\n"; ok = false; }
        else if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) { cerr << "child " << p << " bad\n"; ok = false; }
    }
    if (!ok) { cerr << "Some children failed\n"; return; }

    const string outname = "hist_ppYieldBkg_controlled_merged.root";
    const string cmd = Form("hadd -f %s hist_ppYieldBkg_controlled_thread*.root", outname.c_str());
    cout << cmd << endl;
    if (system(cmd.c_str()) != 0) { cerr << "hadd failed\n"; return; }
    system("rm hist_ppYieldBkg_controlled_thread*.root");

    cout << "Done. Output: " << outname << endl;
}
