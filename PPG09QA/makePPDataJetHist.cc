#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>

#include <iostream>
#include "../Headers/basicplotutils.h"

using namespace std;

void makePPDataJetHist()
{
    const char* skimFile = "../Skimmer/outree_skimppjet_merged.root";
    const char* outFile  = "outhist_pp_jetpthist_r04.root";

    TFile* fin = TFile::Open(skimFile, "READ");
    if (!fin || fin->IsZombie()) {
        cerr << "ERROR: cannot open " << skimFile << endl;
        return;
    }
    TTree* t = (TTree*)fin->Get("tree");

    // ── Trigger efficiency ─────────────────────────────────────────────────
    TFile* filetrigeff = TFile::Open("/sphenix/user/hanpuj/CaloDataAna24_ppg09/offline/analysis_unfold_test/output_jetefficiency.root", "READ");
    TF1*   feff = (TF1*)filetrigeff->Get("jettrig_04_pt_nominal");

    // ── Histograms ─────────────────────────────────────────────────────────
    TH1D* hptraw = new TH1D("h_jet04_pt_calib_raw", "p_{T}^{calib} [GeV];Counts",1000, 0., 100.);
    hptraw->Sumw2();
    TH1D* hptw = new TH1D("h_jet04_pt_calib_w", "p_{T}^{calib} [GeV];Counts",100, 0., 100.);
    hptw->Sumw2();
    TH1D* hpt  = new TH1D("h_jet04_pt_calib", "p_{T}^{calib} [GeV];Counts",n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
    hpt->Sumw2();
    TH1D* hvz  = new TH1D("hvz", ";v_{z} [cm];Counts", 80, -200, 200);
    hvz->Sumw2();

    // ── Branch setup ───────────────────────────────────────────────────────
    const int kMaxJets = 200;
    Float16_t vz;
    Short_t   nJets;
    Float_t jet_pt[kMaxJets];
    Float_t jet_pt_calib[kMaxJets];
    Float_t jet_e[kMaxJets];
    Float_t jet_eta[kMaxJets];
    Float_t jet_phi[kMaxJets];

    t->SetBranchAddress("vz",          &vz);
    t->SetBranchAddress("nJets",       &nJets);
    t->SetBranchAddress("jet_pt",       jet_pt);
    t->SetBranchAddress("jet_pt_calib", jet_pt_calib);
    t->SetBranchAddress("jet_e",        jet_e);
    t->SetBranchAddress("jet_eta",      jet_eta);
    t->SetBranchAddress("jet_phi",      jet_phi);

    // ── Event loop ─────────────────────────────────────────────────────────
    Long64_t nEntries = t->GetEntries();
    cout << "Processing total " << nEntries << endl;

    for (Long64_t i = 0; i < nEntries; ++i) {
        if (i % 500000 == 0)
            cout << "  Event " << i << "/" << nEntries << " (" << Form("%.1f", 100.*i/nEntries) << "%)" << endl;

        t->GetEntry(i);
        hvz->Fill(vz);

        double vzapp = (vz <-990) ? 0 : vz;

        for (int j = 0; j < nJets; ++j) {
            if(jet_e[j]<0) continue;
            double w = 1./feff->Eval(jet_pt[j]);
            if(check_bad_jet_eta(jet_eta[j], vzapp, 0.4)) continue;
            if(std::abs(jet_eta[j]) > kEtaCut) continue;
            hptw->Fill(jet_pt_calib[j], w);
            hpt ->Fill(jet_pt_calib[j], w);
            hptraw->Fill(jet_pt_calib[j]);
        }
    }

    // ── Save ───────────────────────────────────────────────────────────────
    TFile* fout = TFile::Open(outFile, "RECREATE");
    hptw->Write();
    hpt ->Write();
    hptraw->Write();
    hvz ->Write();
    fout->Close();

    cout << "Done. Histograms saved to " << outFile << endl;

    fin->Close();
    filetrigeff->Close();
}
