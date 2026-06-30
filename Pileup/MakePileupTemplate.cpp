#include <iostream>

#include "TFile.h"
#include "TH1D.h"
#include "TRandom3.h"
#include "TTree.h"

using namespace std;

void MakeNoPileupTemplate()
{
    const char *input_name = "../TTrees/Out_Pro001_pcdb001_MBonly_VtxCut150_run82525_merged.root";

    TFile *f = TFile::Open(input_name);
    if (!f || f->IsZombie()) { cerr << "Failed to open " << input_name << endl; return; }
    TTree *t = (TTree*)f->Get("towerntup");
    if (!t) { cerr << "Failed to find TTree 'towerntup'" << endl; f->Close(); return; }

    Float_t         vz, mbd_charge_south, mbd_charge_north;
    Short_t         mbd_nhits_south, mbd_nhits_north;
    Bool_t          ScaledTriggerBit[64];
    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("vz",                1); t->SetBranchAddress("vz",                &vz);
    t->SetBranchStatus("mbd_nhits_south",   1); t->SetBranchAddress("mbd_nhits_south",   &mbd_nhits_south);
    t->SetBranchStatus("mbd_nhits_north",   1); t->SetBranchAddress("mbd_nhits_north",   &mbd_nhits_north);
    t->SetBranchStatus("mbd_charge_south",  1); t->SetBranchAddress("mbd_charge_south",  &mbd_charge_south);
    t->SetBranchStatus("mbd_charge_north",  1); t->SetBranchAddress("mbd_charge_north",  &mbd_charge_north);
    t->SetBranchStatus("ScaledTriggerBit",  1); t->SetBranchAddress("ScaledTriggerBit",   ScaledTriggerBit);

    TH1D *h1 = new TH1D("h_nopileup", "No-pileup template;MBD charge sum;Events", 200, 0, 650);

    Long64_t nentries = t->GetEntries();
    for (Long64_t i = 0; i < nentries; ++i) {
        t->GetEntry(i);
        if (i % 100000 == 0) cout << "Processing " << i << " / " << nentries << " (" << 100.*i/nentries << "%)" << endl;
        if (ScaledTriggerBit[14] != 1) continue;
        if (std::abs(vz) > 60.f) continue;
        if (mbd_nhits_south < 1 || mbd_nhits_north < 1) continue;
        h1->Fill(mbd_charge_south + mbd_charge_north);
    }

    cout << "h1 entries: " << h1->GetEntries() << endl;
    if (h1->GetEntries() == 0) { cerr << "No events passed selection." << endl; return; }

    TFile *wf = new TFile("out_mbdchargesum_nopileup.root", "recreate");
    h1->Write();
    wf->Close();
    cout << "h1 written to h1_nopileup.root" << endl;
}

void MakePileupTemplate(int npileup_trials = 100000)
{
    TFile *f = TFile::Open("out_mbdchargesum_nopileup.root");
    TH1D *h1 = (TH1D*)f->Get("h_nopileup");
    h1->SetDirectory(nullptr);
    f->Close();

    TH1D *h2 = new TH1D("h_pileup", "Pileup template (double interaction);MBD charge sum;Events", 200, 0, 650);
    TH1D *h3 = new TH1D("h_triplepileup", "Pileup template (triple interaction);MBD charge sum;Events", 200, 0, 650);
    TRandom3 rng(42);
    for (int i = 0; i < npileup_trials; ++i) {
        if (i % 10000 == 0) cout << "Generating pileup trial " << i << " / " << npileup_trials << endl;
        h2->Fill(h1->GetRandom(&rng) + h1->GetRandom(&rng));
        h3->Fill(h1->GetRandom(&rng) + h1->GetRandom(&rng) + h1->GetRandom(&rng));
    }

    if (h2->Integral() > 0) h2->Scale(h1->Integral() / h2->Integral());
    if (h3->Integral() > 0) h3->Scale(h1->Integral() / h3->Integral());

    TFile *wf = new TFile("out_mbdchargesum_pileup.root", "recreate");
    h1->Write();
    h2->Write();
    h3->Write();
    wf->Close();
}
