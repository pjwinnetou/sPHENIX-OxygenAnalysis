// Quick A/B test: for one upstream calofitting tree, count how often the
// leading/subleading subjet finder yields BOTH indices under the current rule
// (jet_sub_pt >= jet_pt_cut) vs the proposed rule (drop the pt cut), restricted
// to isdijet==1 events.
//
// Run with:
//   root -l -b -q 'test_skimmer_dijet_fix.C'
#include "TFile.h"
#include "TTree.h"

#include <iostream>

void test_skimmer_dijet_fix()
{
  const char *path =
      "../TTrees/Data/Pro001_pcdb001_v001_VtxCut0_dst_calofitting-00082391-part000/"
      "outtree_dst_calofitting-00082391-part000.root";
  const float jet_pt_cut = 8.0;  // jet12 trigger (matches Headers/basicplotutils.h)

  TFile *f = TFile::Open(path, "READ");
  if (!f || f->IsZombie()) { std::cerr << "cannot open " << path << std::endl; return; }
  TTree *t = dynamic_cast<TTree *>(f->Get("towerntup"));
  if (!t) { std::cerr << "no towerntup tree" << std::endl; return; }

  constexpr int kMaxJets = 200;
  Bool_t  isdijet = false;
  Short_t nJetsSub = 0;
  Float_t jet_sub_e[kMaxJets]   = {0};
  Float_t jet_sub_pt[kMaxJets]  = {0};
  Float_t jet_sub_eta[kMaxJets] = {0};

  t->SetBranchStatus("*", 0);
  for (const char *b : {"isdijet","nJetsSub","jet_sub_e","jet_sub_pt","jet_sub_eta"}) {
    if (t->GetBranch(b)) t->SetBranchStatus(b, 1);
  }
  t->SetBranchAddress("isdijet",     &isdijet);
  t->SetBranchAddress("nJetsSub",    &nJetsSub);
  t->SetBranchAddress("jet_sub_e",    jet_sub_e);
  t->SetBranchAddress("jet_sub_pt",   jet_sub_pt);
  t->SetBranchAddress("jet_sub_eta",  jet_sub_eta);

  Long64_t n_isdijet = 0;
  Long64_t n_both_old = 0;
  Long64_t n_both_new = 0;
  Long64_t n_lead_only_old = 0;
  Long64_t n_lead_only_new = 0;
  Long64_t n_none_old = 0;
  Long64_t n_none_new = 0;

  const Long64_t nentries = t->GetEntries();
  for (Long64_t ie = 0; ie < nentries; ++ie) {
    t->GetEntry(ie);
    if (!isdijet) continue;
    ++n_isdijet;

    auto find_lead_sub = [&](bool apply_pt_cut, int &lead, int &sub) {
      lead = sub = -1;
      float lead_max = -1.f, sub_max = -1.f;
      for (int j = 0; j < nJetsSub; ++j) {
        if (jet_sub_e[j] < 0) continue;
        if (apply_pt_cut && jet_sub_pt[j] < jet_pt_cut) continue;
        if (jet_sub_pt[j] > lead_max) {
          sub_max = lead_max; sub = lead;
          lead_max = jet_sub_pt[j]; lead = j;
        } else if (jet_sub_pt[j] > sub_max) {
          sub_max = jet_sub_pt[j]; sub = j;
        }
      }
    };

    int lead_old, sub_old, lead_new, sub_new;
    find_lead_sub(true,  lead_old, sub_old);
    find_lead_sub(false, lead_new, sub_new);

    if (lead_old >= 0 && sub_old >= 0) ++n_both_old;
    else if (lead_old >= 0)            ++n_lead_only_old;
    else                                ++n_none_old;

    if (lead_new >= 0 && sub_new >= 0) ++n_both_new;
    else if (lead_new >= 0)            ++n_lead_only_new;
    else                                ++n_none_new;
  }

  std::cout << "===== A/B test on " << path << " =====" << std::endl;
  std::cout << "Total entries in tree: " << nentries << std::endl;
  std::cout << "isdijet==1 events:     " << n_isdijet << std::endl;
  std::cout << std::endl;
  std::cout << "Current rule (jet_sub_pt >= " << jet_pt_cut << "):" << std::endl;
  std::cout << "  both found:    " << n_both_old      << "  (" << 100.*n_both_old/std::max<Long64_t>(1,n_isdijet) << "%)" << std::endl;
  std::cout << "  lead only:     " << n_lead_only_old << "  (" << 100.*n_lead_only_old/std::max<Long64_t>(1,n_isdijet) << "%)" << std::endl;
  std::cout << "  neither:       " << n_none_old      << "  (" << 100.*n_none_old/std::max<Long64_t>(1,n_isdijet) << "%)" << std::endl;
  std::cout << std::endl;
  std::cout << "Proposed rule (no pt cut):" << std::endl;
  std::cout << "  both found:    " << n_both_new      << "  (" << 100.*n_both_new/std::max<Long64_t>(1,n_isdijet) << "%)" << std::endl;
  std::cout << "  lead only:     " << n_lead_only_new << "  (" << 100.*n_lead_only_new/std::max<Long64_t>(1,n_isdijet) << "%)" << std::endl;
  std::cout << "  neither:       " << n_none_new      << "  (" << 100.*n_none_new/std::max<Long64_t>(1,n_isdijet) << "%)" << std::endl;

  f->Close();
}
