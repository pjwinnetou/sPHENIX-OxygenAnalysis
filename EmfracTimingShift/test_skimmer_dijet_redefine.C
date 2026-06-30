// A/B test: compare upstream isdijet (decided on full subtracted-jet container
// in CaloAna.cc, including jets that never reach the tree) vs a "redefine"
// strictly from on-tape jets (jet_sub_*) using the same xj>0.2, dphi>3π/4 rule
// upstream uses.
//
// Rank by E (upstream uses jet->get_e() in CaloAna.cc:679-687).
//
// Run with:
//   root -l -b -q 'test_skimmer_dijet_redefine.C'
#include "TFile.h"
#include "TTree.h"

#include <cmath>
#include <iostream>

void test_skimmer_dijet_redefine()
{
  const char *path =
      "../TTrees/Data/Pro001_pcdb001_v001_VtxCut0_dst_calofitting-00082391-part000/"
      "outtree_dst_calofitting-00082391-part000.root";

  TFile *f = TFile::Open(path, "READ");
  if (!f || f->IsZombie()) { std::cerr << "cannot open " << path << std::endl; return; }
  TTree *t = dynamic_cast<TTree *>(f->Get("towerntup"));
  if (!t) { std::cerr << "no towerntup tree" << std::endl; return; }

  constexpr int kMaxJets = 200;
  Bool_t  isdijet = false;
  Short_t nJetsSub = 0;
  Float_t jet_sub_e[kMaxJets]   = {0};
  Float_t jet_sub_phi[kMaxJets] = {0};

  t->SetBranchStatus("*", 0);
  for (const char *b : {"isdijet","nJetsSub","jet_sub_e","jet_sub_phi"}) {
    if (t->GetBranch(b)) t->SetBranchStatus(b, 1);
  }
  t->SetBranchAddress("isdijet",   &isdijet);
  t->SetBranchAddress("nJetsSub",  &nJetsSub);
  t->SetBranchAddress("jet_sub_e",  jet_sub_e);
  t->SetBranchAddress("jet_sub_phi",jet_sub_phi);

  Long64_t n_total          = 0;
  Long64_t n_orig_only      = 0;
  Long64_t n_new_only       = 0;
  Long64_t n_both           = 0;
  Long64_t n_neither        = 0;
  Long64_t n_orig           = 0;
  Long64_t n_new            = 0;

  const Long64_t nentries = t->GetEntries();
  for (Long64_t ie = 0; ie < nentries; ++ie) {
    t->GetEntry(ie);
    ++n_total;

    // Redefine isdijet on the on-tape jets only (rank by E, same as upstream).
    int lead = -1, sub = -1;
    float e_lead = -1.f, e_sub = -1.f;
    for (int j = 0; j < nJetsSub; ++j) {
      const float ej = jet_sub_e[j];
      if (ej <= 0) continue;
      if (ej > e_lead) {
        e_sub = e_lead; sub = lead;
        e_lead = ej;    lead = j;
      } else if (ej > e_sub) {
        e_sub = ej;     sub = j;
      }
    }

    bool isdijet_new = false;
    if (lead >= 0 && sub >= 0) {
      float dphi = std::abs(jet_sub_phi[lead] - jet_sub_phi[sub]);
      if (dphi > M_PI) dphi = 2.f*M_PI - dphi;
      const float xj = e_sub / e_lead;
      if (dphi > 3.f*M_PI/4.f && xj > 0.2f) isdijet_new = true;
    }

    if (isdijet)     ++n_orig;
    if (isdijet_new) ++n_new;
    if      ( isdijet &&  isdijet_new) ++n_both;
    else if ( isdijet && !isdijet_new) ++n_orig_only;
    else if (!isdijet &&  isdijet_new) ++n_new_only;
    else                                ++n_neither;
  }

  std::cout << "===== isdijet redefinition test =====" << std::endl;
  std::cout << "File:   " << path << std::endl;
  std::cout << "Total entries: " << n_total << std::endl;
  std::cout << std::endl;
  std::cout << "Original (upstream, on full JetsSub container):" << std::endl;
  std::cout << "  isdijet==1:  " << n_orig << "  (" << 100.*n_orig/std::max<Long64_t>(1,n_total) << "%)" << std::endl;
  std::cout << std::endl;
  std::cout << "Redefined (using only on-tape jet_sub_* with E>0, rank by E,";
  std::cout << " xj>0.2, dphi>3pi/4):" << std::endl;
  std::cout << "  isdijet_new==1:  " << n_new << "  (" << 100.*n_new/std::max<Long64_t>(1,n_total) << "%)" << std::endl;
  std::cout << std::endl;
  std::cout << "Cross-tabulation:" << std::endl;
  std::cout << "  both (orig==1 & new==1):    " << n_both       << std::endl;
  std::cout << "  orig==1 & new==0 (lost):    " << n_orig_only  << std::endl;
  std::cout << "  orig==0 & new==1 (gained):  " << n_new_only   << std::endl;
  std::cout << "  neither:                    " << n_neither    << std::endl;

  f->Close();
}
