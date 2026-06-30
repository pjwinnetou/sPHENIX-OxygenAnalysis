// Make h_reco_pt_record_all for PPQA MC comparison.
// Applies: isdijet, |eta|<0.7, check_bad_jet_eta, raw pT > 19 GeV.
// Weighted by mc_weight (cross-section weight, no vz reweight).
// Output: mc_record_hist_qa.root -> h_reco_pt_record_all

#include "TFile.h"
#include "TH1D.h"
#include "TTree.h"

#include "../../Headers/basicplotutils.h"

static const float  kEtaCut_mc  = 0.7f;
static const float  kJetR_mc    = 0.4f;
static const int    kMaxJets_mc = 300;

void MakeMCRecoRecordHist_PPQA()
{
  TFile* fmc = TFile::Open("../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) {
    std::cerr << "Cannot open MC tree file" << std::endl;
    return;
  }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree in MC file" << std::endl;
    fmc->Close();
    return;
  }

  Float_t  mc_vz     = 0.f;
  Double_t mc_weight = 0.0;
  Int_t    nJetsReco = 0;
  Float_t  jet_reco_e[kMaxJets_mc]   = {0.f};
  Float_t  jet_reco_pt[kMaxJets_mc]  = {0.f};
  Float_t  jet_reco_eta[kMaxJets_mc] = {0.f};

  tree->SetBranchStatus("*", 0);
  tree->SetBranchStatus("vz",        1); tree->SetBranchAddress("vz",        &mc_vz);
  tree->SetBranchStatus("weight",    1); tree->SetBranchAddress("weight",    &mc_weight);
  tree->SetBranchStatus("nJetsReco", 1); tree->SetBranchAddress("nJetsReco", &nJetsReco);
  tree->SetBranchStatus("jet_reco_e",   1); tree->SetBranchAddress("jet_reco_e",   jet_reco_e);
  tree->SetBranchStatus("jet_reco_pt",  1); tree->SetBranchAddress("jet_reco_pt",  jet_reco_pt);
  tree->SetBranchStatus("jet_reco_eta", 1); tree->SetBranchAddress("jet_reco_eta", jet_reco_eta);

  TH1D* h = new TH1D("h_reco_pt_record_all", ";p_{T}^{reco} [GeV];Counts", 1000, 0, 100);
  h->Sumw2();
  h->SetDirectory(nullptr);

  const Long64_t nentries = tree->GetEntries();
  std::cout << "MakeMCRecoRecordHist_PPQA: " << nentries << " entries" << std::endl;

  for (Long64_t i = 0; i < nentries; ++i) {
    tree->GetEntry(i);
    if (i % 500000 == 0)
      std::cout << "  entry " << i << " / " << nentries << std::endl;

    if (nJetsReco == 0) continue;  // inclusive skim sets nJetsReco=0 for non-dijet events

    const float vz_for_bad_eta = (mc_vz < -990.f) ? 0.f : mc_vz;

    for (int j = 0; j < nJetsReco && j < kMaxJets_mc; ++j) {
      if (std::abs(jet_reco_eta[j]) >= kEtaCut_mc) continue;
      if (check_bad_jet_eta(jet_reco_eta[j], vz_for_bad_eta, kJetR_mc)) continue;
      const double raw_pt = static_cast<double>(jet_reco_pt[j]);
      if (raw_pt < 19.0) continue;
      h->Fill(raw_pt, mc_weight);
    }
  }

  fmc->Close();

  TFile* fout = TFile::Open("mc_record_hist_qa.root", "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Cannot create mc_record_hist_qa.root" << std::endl;
    return;
  }
  fout->cd();
  h->Write();
  fout->Close();

  std::cout << "MakeMCRecoRecordHist_PPQA: done -> mc_record_hist_qa.root" << std::endl;
}
