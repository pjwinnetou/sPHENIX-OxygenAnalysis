#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <set>
#include <cmath>
#include <sys/types.h>
#include <dirent.h>

#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TSystem.h"

#include "../../Headers/basicplotutils.h"

using std::cout;
using std::cerr;
using std::endl;
using std::string;
using std::vector;
using std::set;

namespace
{
   const char* kHanpujDir = "/sphenix/user/hanpuj/Dataset/Data";
   const char* kPpOldDir  = "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/TTrees/Data/ppData";

   constexpr float kVzCut     = 60.0f;
   constexpr float kJetEtaCut = 0.7f;
   constexpr float kPtLo      = 19.0f;
   constexpr float kPtHi      = 70.0f;
   constexpr int   kMinRun    = 51093;

   // ---- Apply main skim cuts to one hanpuj run file, return jet count in [19,70]
   long long count_main(int run)
   {
      TString path = Form("%s/output_data_%d.root", kHanpujDir, run);
      if (gSystem->AccessPathName(path)) return -1;
      TFile* f = TFile::Open(path, "READ");
      if (!f || f->IsZombie()) { if (f) delete f; return -1; }
      TTree* t = (TTree*)f->Get("ttree");
      if (!t) { f->Close(); delete f; return -1; }

      Int_t   gl1_scaled[64];
      Float_t z_vertex;
      Float_t lead_t, sub_t;
      std::vector<float>* pt     = nullptr;
      std::vector<float>* energy = nullptr;
      std::vector<float>* eta    = nullptr;
      std::vector<float>* phi    = nullptr;

      t->SetBranchStatus("*", 0);
      t->SetBranchStatus("gl1_trigger_vector_scaled", 1);
      t->SetBranchStatus("z_vertex", 1);
      t->SetBranchStatus("leadingunsubjet04_timing", 1);
      t->SetBranchStatus("subleadingunsubjet04_timing", 1);
      t->SetBranchStatus("unsubjet04_pt", 1);
      t->SetBranchStatus("unsubjet04_e", 1);
      t->SetBranchStatus("unsubjet04_eta", 1);
      t->SetBranchStatus("unsubjet04_phi", 1);

      t->SetBranchAddress("gl1_trigger_vector_scaled", gl1_scaled);
      t->SetBranchAddress("z_vertex", &z_vertex);
      t->SetBranchAddress("leadingunsubjet04_timing", &lead_t);
      t->SetBranchAddress("subleadingunsubjet04_timing", &sub_t);
      t->SetBranchAddress("unsubjet04_pt", &pt);
      t->SetBranchAddress("unsubjet04_e", &energy);
      t->SetBranchAddress("unsubjet04_eta", &eta);
      t->SetBranchAddress("unsubjet04_phi", &phi);

      long long n_jets = 0;
      const Long64_t N = t->GetEntries();
      for (Long64_t i = 0; i < N; ++i) {
         t->GetEntry(i);
         // main skim cuts
         if (gl1_scaled[kJetTrigBit] == 0) continue;
         if (std::abs(lead_t) >= kTimeCut) continue;
         if (std::abs(lead_t - sub_t) >= kDTimeCut) continue;

         int njets = 0;
         for (size_t j = 0; j < pt->size(); ++j) {
            if (energy->at(j) < kEnergyCut) continue;
            ++njets;
         }
         if (njets > kMaxNJets) continue;

         int leadidx = -1, subidx = -1;
         float maxe_lead = -1, maxe_sub = -1;
         for (size_t j = 0; j < pt->size(); ++j) {
            float e = energy->at(j);
            if (e > maxe_lead) { maxe_sub = maxe_lead; subidx = leadidx; maxe_lead = e; leadidx = (int)j; }
            else if (e > maxe_sub) { maxe_sub = e; subidx = (int)j; }
         }
         if (leadidx < 0 || subidx < 0) continue;
         float xj = energy->at(subidx) / energy->at(leadidx);
         if (xj < 0.3f) continue;
         float dphi = std::fabs(phi->at(leadidx) - phi->at(subidx));
         if (dphi > M_PI)  dphi = 2*M_PI - dphi;
         if (dphi < -M_PI) dphi = 2*M_PI + dphi;
         if (dphi <= kDPhiCut) continue;

         if (std::fabs(z_vertex) >= kVzCut) continue;

         double vz_bad = (z_vertex < -990) ? 0 : z_vertex;
         for (size_t j = 0; j < pt->size(); ++j) {
            if (energy->at(j) < kEnergyCut) continue;
            float _eta = eta->at(j);
            if (std::fabs(_eta) > kJetEtaCut) continue;
            if (check_bad_jet_eta(_eta, vz_bad, 0.4)) continue;
            float _pt = pt->at(j);
            if (_pt >= kPtLo && _pt < kPtHi) ++n_jets;
         }
      }

      f->Close();
      delete f;
      return n_jets;
   }

   // ---- Count jets in pp-old chain for a run, |vz|<60, |eta|<0.7, pt in [19,70]
   long long count_ppold(int run)
   {
      TChain* c = new TChain("towerntup");
      TString pattern = Form("%s/Ana521_2025p007_v001_VtxCut60_dst_jetcalo-%08d-*/outtree_*.root", kPpOldDir, run);
      int nadded = c->Add(pattern);
      if (nadded == 0 || c->GetEntries() == 0) { delete c; return -1; }

      Float_t vz;
      Short_t nJets;
      Float_t jet_pt[10000];
      Float_t jet_eta[10000];

      c->SetBranchStatus("*", 0);
      c->SetBranchStatus("vz", 1);
      c->SetBranchStatus("nJets", 1);
      c->SetBranchStatus("jet_pt", 1);
      c->SetBranchStatus("jet_eta", 1);
      c->SetBranchAddress("vz", &vz);
      c->SetBranchAddress("nJets", &nJets);
      c->SetBranchAddress("jet_pt", jet_pt);
      c->SetBranchAddress("jet_eta", jet_eta);

      long long n_jets = 0;
      const Long64_t N = c->GetEntries();
      for (Long64_t i = 0; i < N; ++i) {
         c->GetEntry(i);
         if (std::fabs(vz) >= kVzCut) continue;
         for (int j = 0; j < nJets; ++j) {
            if (std::fabs(jet_eta[j]) > kJetEtaCut) continue;
            float _pt = jet_pt[j];
            if (_pt >= kPtLo && _pt < kPtHi) ++n_jets;
         }
      }
      delete c;
      return n_jets;
   }

   // ---- Gather all runs >= kMinRun present in hanpuj
   vector<int> collect_runs()
   {
      set<int> runs;
      DIR* d = opendir(kHanpujDir);
      if (!d) { cerr << "cannot open " << kHanpujDir << endl; return {}; }
      struct dirent* e;
      while ((e = readdir(d))) {
         string nm = e->d_name;
         if (nm.rfind("output_data_", 0) != 0) continue;
         if (nm.size() < 13 + 4) continue;
         size_t dot = nm.find(".root");
         if (dot == string::npos) continue;
         string runs_str = nm.substr(12, dot - 12);
         int r = 0;
         try { r = std::stoi(runs_str); } catch (...) { continue; }
         if (r >= kMinRun) runs.insert(r);
      }
      closedir(d);
      return vector<int>(runs.begin(), runs.end());
   }
}  // namespace

void run_by_run_ratio_19_70()
{
   vector<int> runs = collect_runs();
   cout << "Runs to process: " << runs.size() << endl;

   const char* outpath = "run_by_run_ratio_19_70.txt";
   std::ofstream out(outpath);
   out << "# run    main_jets    ppold_jets    ratio(ppold/main)\n";

   int done = 0;
   long long main_sum = 0, ppold_sum = 0;
   for (int run : runs) {
      ++done;
      long long m = count_main(run);
      long long p = count_ppold(run);
      double ratio = (m > 0) ? (double)p / (double)m : -1.0;
      out << run << "\t" << m << "\t" << p << "\t" << ratio << "\n";
      out.flush();
      if (m > 0) main_sum += m;
      if (p > 0) ppold_sum += p;
      if (done % 25 == 0)
         cerr << "  done " << done << "/" << runs.size()
              << "  (sum so far  main=" << main_sum
              << "  ppold=" << ppold_sum
              << "  ratio=" << (main_sum > 0 ? (double)ppold_sum / main_sum : -1.0) << ")" << endl;
   }
   out << "# overall  main=" << main_sum << "  ppold=" << ppold_sum
       << "  ratio=" << (main_sum > 0 ? (double)ppold_sum / main_sum : -1.0) << "\n";
   out.close();

   cout << "Wrote " << outpath << endl;
   cout << "Overall: main=" << main_sum << " ppold=" << ppold_sum
        << " ratio=" << (main_sum > 0 ? (double)ppold_sum / main_sum : -1.0) << endl;
}
