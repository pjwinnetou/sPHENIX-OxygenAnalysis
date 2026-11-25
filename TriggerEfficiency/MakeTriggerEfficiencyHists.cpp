#include <cmath>
#include <fstream>
#include <string>
#include "TChain.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"

void MakeTriggerEfficiencyHists(int chunk, int nper = 30)
{
    const char* filelist = "../Skimmer/input_filelist_nonMBOnly.txt";
    std::ifstream in(filelist);
    std::string line; int nfile = 0;
    TChain* t = new TChain("towerntup");
    while (std::getline(in, line)) { if (nfile >= chunk * nper && nfile < (chunk + 1) * nper) t->Add(line.c_str()); nfile++; }
    if (t->GetNtrees() == 0) { std::cerr << "chunk " << chunk << ": no files" << std::endl; return; }

    t->SetBranchStatus("*", 0);
    for (const char* b : {"vz", "centbin", "RunNumber", "ScaledTriggerBit", "LiveTriggerBit"}) t->SetBranchStatus(b, 1);
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        for (const char* stem : {"nJets_%s", "jet_%s_calib_pt", "jet_%s_eta", "jet_%s_e",
                                 "nJetsSub_%s", "jet_sub_%s_calib_pt", "jet_sub_%s_eta", "jet_sub_%s_e"})
            t->SetBranchStatus(Form(stem, rs), 1);
    }
    Float_t vz; Int_t centbin, RunNumber; Bool_t trig[64], live[64];
    Short_t nJ[kNR], nS[kNR];
    Float_t jpt[kNR][300], jeta[kNR][300], je[kNR][300], spt[kNR][300], seta[kNR][300], se[kNR][300];
    t->SetBranchAddress("vz", &vz); t->SetBranchAddress("centbin", &centbin); t->SetBranchAddress("RunNumber", &RunNumber);
    t->SetBranchAddress("ScaledTriggerBit", trig); t->SetBranchAddress("LiveTriggerBit", live);
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        t->SetBranchAddress(Form("nJets_%s", rs), &nJ[r]);        t->SetBranchAddress(Form("jet_%s_calib_pt", rs), jpt[r]);
        t->SetBranchAddress(Form("jet_%s_eta", rs), jeta[r]);     t->SetBranchAddress(Form("jet_%s_e", rs), je[r]);
        t->SetBranchAddress(Form("nJetsSub_%s", rs), &nS[r]);     t->SetBranchAddress(Form("jet_sub_%s_calib_pt", rs), spt[r]);
        t->SetBranchAddress(Form("jet_sub_%s_eta", rs), seta[r]); t->SetBranchAddress(Form("jet_sub_%s_e", rs), se[r]);
    }

    const char* kind[2] = {"unsub", "sub"};
    const char* sel[3]  = {"all", "live", "scaled"};
    TH2D* h[kNR][2][3];
    for (int r = 0; r < kNR; ++r)
        for (int k = 0; k < 2; ++k)
            for (int s = 0; s < 3; ++s) {
                h[r][k][s] = new TH2D(Form("h_lead_%s_%s_%s", kind[k], sel[s], kJetRSuffix[r]),
                                      ";leading jet p_{T}^{calib} [GeV];centbin", 80, 0, 80, 100, 0, 100);
                h[r][k][s]->Sumw2();
            }
    TH1D* h_run[4];
    const char* runname[4] = {"h_run_mb", "h_run_lead25_all", "h_run_lead25_live", "h_run_lead25_scaled"};
    for (int i = 0; i < 4; ++i) { h_run[i] = new TH1D(runname[i], ";run", 401, 82349.5, 82750.5); h_run[i]->Sumw2(); }

    Long64_t nev = 0, nmb = 0;
    const Long64_t N = t->GetEntries();
    for (Long64_t i = 0; i < N; ++i) {
        t->GetEntry(i); nev++;
        if (!trig[14]) continue;                 // MB trigger (scaled)
        if (!PassAnalysisVzCut(vz)) continue;    // |vz| < 60 cm
        nmb++; h_run[0]->Fill(RunNumber);
        const double cb = centbin + 0.5;
        for (int r = 0; r < kNR; ++r) {
            float lead[2] = {-1.f, -1.f}; int ilead[2] = {-1, -1};
            for (int j = 0; j < nJ[r]; ++j) { if (je[r][j] < 0) continue; if (jpt[r][j] > lead[0]) { lead[0] = jpt[r][j]; ilead[0] = j; } }
            for (int j = 0; j < nS[r]; ++j) { if (se[r][j] < 0) continue; if (spt[r][j] > lead[1]) { lead[1] = spt[r][j]; ilead[1] = j; } }
            if (ilead[0] >= 0 && std::abs(jeta[r][ilead[0]]) >= jet_eta_cut_r[r]) lead[0] = -1.f;
            if (ilead[1] >= 0 && std::abs(seta[r][ilead[1]]) >= jet_eta_cut_r[r]) lead[1] = -1.f;
            for (int k = 0; k < 2; ++k) {
                if (lead[k] < 0) continue;
                h[r][k][0]->Fill(lead[k], cb);
                if (live[18]) h[r][k][1]->Fill(lead[k], cb);
                if (trig[18]) h[r][k][2]->Fill(lead[k], cb);
            }
            if (r == 1 && lead[0] > 25) { h_run[1]->Fill(RunNumber); if (live[18]) h_run[2]->Fill(RunNumber); if (trig[18]) h_run[3]->Fill(RunNumber); }
        }
    }
    TFile* fo = new TFile(Form("out/trigeff_data_chunk%05d.root", chunk), "RECREATE");
    for (int r = 0; r < kNR; ++r) for (int k = 0; k < 2; ++k) for (int s = 0; s < 3; ++s) h[r][k][s]->Write();
    for (int i = 0; i < 4; ++i) h_run[i]->Write();
    fo->Close();
    std::cout << "chunk " << chunk << ": " << t->GetNtrees() << " files, " << nev << " entries, " << nmb << " MB events with |vz|<60" << std::endl;
}
