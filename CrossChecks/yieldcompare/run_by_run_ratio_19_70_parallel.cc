#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <set>
#include <map>
#include <cmath>
#include <algorithm>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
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

   struct Counts { long long uncalib = 0, calib = 0; bool ok = false; };

   // Apply main skim cuts to one hanpuj run file, return jet counts in [19,70].
   Counts count_main(int run)
   {
      Counts r;
      TString path = Form("%s/output_data_%d.root", kHanpujDir, run);
      if (gSystem->AccessPathName(path)) return r;
      TFile* f = TFile::Open(path, "READ");
      if (!f || f->IsZombie()) { if (f) delete f; return r; }
      TTree* t = (TTree*)f->Get("ttree");
      if (!t) { f->Close(); delete f; return r; }
      r.ok = true;

      Int_t   gl1_scaled[64];
      Float_t z_vertex;
      Float_t lead_t, sub_t;
      std::vector<float>* pt       = nullptr;
      std::vector<float>* pt_calib = nullptr;
      std::vector<float>* energy   = nullptr;
      std::vector<float>* eta      = nullptr;
      std::vector<float>* phi      = nullptr;

      t->SetBranchStatus("*", 0);
      t->SetBranchStatus("gl1_trigger_vector_scaled", 1);
      t->SetBranchStatus("z_vertex", 1);
      t->SetBranchStatus("leadingunsubjet04_timing", 1);
      t->SetBranchStatus("subleadingunsubjet04_timing", 1);
      t->SetBranchStatus("unsubjet04_pt", 1);
      t->SetBranchStatus("unsubjet04_pt_calib", 1);
      t->SetBranchStatus("unsubjet04_e", 1);
      t->SetBranchStatus("unsubjet04_eta", 1);
      t->SetBranchStatus("unsubjet04_phi", 1);

      t->SetBranchAddress("gl1_trigger_vector_scaled", gl1_scaled);
      t->SetBranchAddress("z_vertex", &z_vertex);
      t->SetBranchAddress("leadingunsubjet04_timing", &lead_t);
      t->SetBranchAddress("subleadingunsubjet04_timing", &sub_t);
      t->SetBranchAddress("unsubjet04_pt", &pt);
      t->SetBranchAddress("unsubjet04_pt_calib", &pt_calib);
      t->SetBranchAddress("unsubjet04_e", &energy);
      t->SetBranchAddress("unsubjet04_eta", &eta);
      t->SetBranchAddress("unsubjet04_phi", &phi);

      const Long64_t N = t->GetEntries();
      for (Long64_t i = 0; i < N; ++i) {
         t->GetEntry(i);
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
            float _pt  = pt->at(j);
            float _ptc = pt_calib->at(j);
            if (_pt  >= kPtLo && _pt  < kPtHi) ++r.uncalib;
            if (_ptc >= kPtLo && _ptc < kPtHi) ++r.calib;
         }
      }
      f->Close();
      delete f;
      return r;
   }

   Counts count_ppold(int run)
   {
      Counts r;
      TChain* c = new TChain("towerntup");
      TString pattern = Form("%s/Ana521_2025p007_v001_VtxCut60_dst_jetcalo-%08d-*/outtree_*.root", kPpOldDir, run);
      int nadded = c->Add(pattern);
      if (nadded == 0 || c->GetEntries() == 0) { delete c; return r; }
      r.ok = true;

      Float_t vz;
      Short_t nJets;
      Float_t jet_pt[10000];
      Float_t jet_calib_pt[10000];
      Float_t jet_eta[10000];
      Bool_t  scaled_trig[64];

      c->SetBranchStatus("*", 0);
      c->SetBranchStatus("vz", 1);
      c->SetBranchStatus("nJets", 1);
      c->SetBranchStatus("jet_pt", 1);
      c->SetBranchStatus("jet_calib_pt", 1);
      c->SetBranchStatus("jet_eta", 1);
      c->SetBranchStatus("ScaledTriggerBit", 1);
      c->SetBranchAddress("vz", &vz);
      c->SetBranchAddress("nJets", &nJets);
      c->SetBranchAddress("jet_pt", jet_pt);
      c->SetBranchAddress("jet_calib_pt", jet_calib_pt);
      c->SetBranchAddress("jet_eta", jet_eta);
      c->SetBranchAddress("ScaledTriggerBit", scaled_trig);

      const Long64_t N = c->GetEntries();
      for (Long64_t i = 0; i < N; ++i) {
         c->GetEntry(i);
         if (!scaled_trig[kJetTrigBit]) continue;
         if (std::fabs(vz) >= kVzCut) continue;
         for (int j = 0; j < nJets; ++j) {
            if (std::fabs(jet_eta[j]) > kJetEtaCut) continue;
            float _pt  = jet_pt[j];
            float _ptc = jet_calib_pt[j];
            if (_pt  >= kPtLo && _pt  < kPtHi) ++r.uncalib;
            if (_ptc >= kPtLo && _ptc < kPtHi) ++r.calib;
         }
      }
      delete c;
      return r;
   }

   set<int> collect_ppold_runs()
   {
      set<int> runs;
      DIR* d = opendir(kPpOldDir);
      if (!d) return runs;
      const string prefix = "Ana521_2025p007_v001_VtxCut60_dst_jetcalo-";
      struct dirent* e;
      while ((e = readdir(d))) {
         string nm = e->d_name;
         if (nm.rfind(prefix, 0) != 0) continue;
         // Format: <prefix><8-digit run>-partNNN
         if (nm.size() < prefix.size() + 8) continue;
         try { runs.insert(std::stoi(nm.substr(prefix.size(), 8))); } catch (...) {}
      }
      closedir(d);
      return runs;
   }

   vector<int> collect_runs()
   {
      set<int> ppold = collect_ppold_runs();
      set<int> runs;
      int skipped_no_ppold = 0;
      DIR* d = opendir(kHanpujDir);
      if (!d) return {};
      struct dirent* e;
      while ((e = readdir(d))) {
         string nm = e->d_name;
         if (nm.rfind("output_data_", 0) != 0) continue;
         size_t dot = nm.find(".root");
         if (dot == string::npos) continue;
         try {
            int r = std::stoi(nm.substr(12, dot - 12));
            if (r < kMinRun) continue;
            if (ppold.find(r) == ppold.end()) { ++skipped_no_ppold; continue; }
            runs.insert(r);
         } catch (...) {}
      }
      closedir(d);
      cout << "Skipped " << skipped_no_ppold << " hanpuj runs with no pp-old counterpart" << endl;
      return vector<int>(runs.begin(), runs.end());
   }

   void worker(const vector<int>& my_runs, int tid)
   {
      TString path = Form("run_by_run_ratio_19_70_thread%d.txt", tid);
      std::ofstream out(path.Data());
      for (size_t i = 0; i < my_runs.size(); ++i) {
         int run = my_runs[i];
         Counts M = count_main(run);
         Counts P = count_ppold(run);
         long long mu = M.ok ? M.uncalib : -1;
         long long pu = P.ok ? P.uncalib : -1;
         long long mc = M.ok ? M.calib   : -1;
         long long pc = P.ok ? P.calib   : -1;
         double ru = (mu > 0) ? (double)pu / mu : -1.0;
         double rc = (mc > 0) ? (double)pc / mc : -1.0;
         out << run
             << "\t" << mu << "\t" << pu << "\t" << ru
             << "\t" << mc << "\t" << pc << "\t" << rc << "\n";
         out.flush();
         cerr << "[tid " << tid << "] " << (i+1) << "/" << my_runs.size()
              << "  run=" << run
              << "  uncalib m=" << mu << " p=" << pu << " r=" << ru
              << "  calib m=" << mc << " p=" << pc << " r=" << rc << endl;
      }
      out.close();
   }
}  // namespace

void run_by_run_ratio_19_70_parallel(int nthreads = 8)
{
   vector<int> runs = collect_runs();
   cout << "Runs: " << runs.size() << "  threads: " << nthreads << endl;
   if (runs.empty()) return;

   // Round-robin assignment so each worker sees a mix of small/large run files.
   vector<vector<int>> chunks(nthreads);
   for (size_t i = 0; i < runs.size(); ++i) chunks[i % nthreads].push_back(runs[i]);

   vector<pid_t> pids;
   for (int t = 0; t < nthreads; ++t) {
      if (chunks[t].empty()) continue;
      pid_t pid = fork();
      if (pid == 0) {
         worker(chunks[t], t);
         _exit(0);
      } else if (pid > 0) {
         pids.push_back(pid);
      } else {
         cerr << "fork failed for tid " << t << endl;
      }
   }
   bool ok = true;
   for (pid_t pid : pids) {
      int st = 0;
      if (waitpid(pid, &st, 0) == -1 || !WIFEXITED(st) || WEXITSTATUS(st) != 0) {
         cerr << "worker pid " << pid << " failed" << endl;
         ok = false;
      }
   }
   if (!ok) cerr << "WARNING: one or more workers failed" << endl;

   // Merge per-thread outputs into final file, sorted by run, with overall summary.
   struct Row { long long mu, pu, mc, pc; double ru, rc; };
   std::map<int, Row> all;
   for (int t = 0; t < nthreads; ++t) {
      TString path = Form("run_by_run_ratio_19_70_thread%d.txt", t);
      std::ifstream in(path.Data());
      int r; long long mu, pu, mc, pc; double ru, rc;
      while (in >> r >> mu >> pu >> ru >> mc >> pc >> rc) all[r] = {mu, pu, mc, pc, ru, rc};
   }

   std::ofstream out("run_by_run_ratio_19_70.txt");
   out << "# run    main_uncalib  ppold_uncalib  ratio_uncalib"
          "    main_calib  ppold_calib  ratio_calib\n";
   long long smu = 0, spu = 0, smc = 0, spc = 0;
   for (auto& kv : all) {
      out << kv.first
          << "\t" << kv.second.mu << "\t" << kv.second.pu << "\t" << kv.second.ru
          << "\t" << kv.second.mc << "\t" << kv.second.pc << "\t" << kv.second.rc << "\n";
      if (kv.second.mu > 0) smu += kv.second.mu;
      if (kv.second.pu > 0) spu += kv.second.pu;
      if (kv.second.mc > 0) smc += kv.second.mc;
      if (kv.second.pc > 0) spc += kv.second.pc;
   }
   out << "# overall_uncalib  main=" << smu << "  ppold=" << spu
       << "  ratio=" << (smu > 0 ? (double)spu / smu : -1.0) << "\n";
   out << "# overall_calib    main=" << smc << "  ppold=" << spc
       << "  ratio=" << (smc > 0 ? (double)spc / smc : -1.0) << "\n";
   out.close();

   // remove per-thread txt files now that the merged file is written
   for (int t = 0; t < nthreads; ++t) {
      TString path = Form("run_by_run_ratio_19_70_thread%d.txt", t);
      gSystem->Unlink(path);
   }

   cout << "Wrote run_by_run_ratio_19_70.txt\n"
        << "  uncalib: main=" << smu << "  ppold=" << spu
        << "  ratio=" << (smu > 0 ? (double)spu / smu : -1.0) << "\n"
        << "  calib:   main=" << smc << "  ppold=" << spc
        << "  ratio=" << (smc > 0 ? (double)spc / smc : -1.0) << endl;
}
