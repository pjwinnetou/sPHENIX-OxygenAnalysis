#include <TFile.h>
#include <TH1D.h>
#include <TMath.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <utility>
#include <vector>

using namespace std;

namespace {

static const int kMaxJets = 2048;

float wrapped_dphi(const float phi1, const float phi2)
{
  float dphi = std::abs(phi1 - phi2);
  if (dphi > TMath::Pi()) dphi = 2 * TMath::Pi() - dphi;
  return dphi;
}

bool passes_shifted_time_cut(const float jet_t)
{
  return std::fabs(jet_t + 2) < 6;
}

bool passes_pair_cuts(const int i, const int j,
                      const float jet_et[],
                      const float jet_t[],
                      const float jet_phi[])
{
  const int lead = (jet_et[i] >= jet_et[j]) ? i : j;
  const int sub = (lead == i) ? j : i;

  if (std::abs(jet_t[i] - jet_t[j]) >= 3) return false;
  if (wrapped_dphi(jet_phi[i], jet_phi[j]) < 3 * TMath::Pi() / 4) return false;
  if (jet_et[lead] <= 0) return false;
  if (jet_et[sub] / jet_et[lead] < 0.3) return false;
  return true;
}

pair<int, int> find_leading_subleading_by_et(const int jet_n, const float jet_et[])
{
  int lead = -1;
  int sub = -1;

  for (int i = 0; i < jet_n; ++i) {
    if(jet_et[i] <= 0) continue;
    if (lead < 0 || jet_et[i] > jet_et[lead]) {
      sub = lead;
      lead = i;
    } else if (sub < 0 || jet_et[i] > jet_et[sub]) {
      sub = i;
    }
  }

  return {lead, sub};
}

bool make_timing_spectra_thread(const char* input_name,
                                const char* output_name,
                                int thread_id,
                                Long64_t start,
                                Long64_t end)
{
  TFile* fin = TFile::Open(input_name, "READ");
  if (!fin || fin->IsZombie()) {
    cerr << "ERROR: cannot open input file " << input_name << endl;
    return false;
  }

  TTree* tree = static_cast<TTree*>(fin->Get("jet_tree"));
  if (!tree) {
    cerr << "ERROR: cannot find jet_tree in " << input_name << endl;
    fin->Close();
    return false;
  }

  Float_t zvtx = 0;
  Int_t jet_n = 0;
  Int_t calib_jet_n = 0;
  Float_t alljetfrcoh[kMaxJets] = {0};
  Float_t alljetfrcem[kMaxJets] = {0};
  Float_t jet_et[kMaxJets] = {0};
  Float_t jet_pt[kMaxJets] = {0};
  Float_t jet_t[kMaxJets] = {0};
  Float_t jet_pt_calib[kMaxJets] = {0};
  Float_t jet_eta[kMaxJets] = {0};
  Float_t jet_phi[kMaxJets] = {0};

  tree->SetBranchStatus("*", 0);
  tree->SetBranchStatus("zvtx", 1);
  tree->SetBranchStatus("jet_n", 1);
  tree->SetBranchStatus("calib_jet_n", 1);
  tree->SetBranchStatus("alljetfrcoh", 1);
  tree->SetBranchStatus("alljetfrcem", 1);
  tree->SetBranchStatus("jet_et", 1);
  tree->SetBranchStatus("jet_pt", 1);
  tree->SetBranchStatus("jet_t", 1);
  tree->SetBranchStatus("jet_pt_calib", 1);
  tree->SetBranchStatus("jet_eta", 1);
  tree->SetBranchStatus("jet_phi", 1);

  tree->SetBranchAddress("zvtx", &zvtx);
  tree->SetBranchAddress("jet_n", &jet_n);
  tree->SetBranchAddress("calib_jet_n", &calib_jet_n);
  tree->SetBranchAddress("alljetfrcoh", alljetfrcoh);
  tree->SetBranchAddress("alljetfrcem", alljetfrcem);
  tree->SetBranchAddress("jet_et", jet_et);
  tree->SetBranchAddress("jet_pt", jet_pt);
  tree->SetBranchAddress("jet_t", jet_t);
  tree->SetBranchAddress("jet_pt_calib", jet_pt_calib);
  tree->SetBranchAddress("jet_eta", jet_eta);
  tree->SetBranchAddress("jet_phi", jet_phi);

  TH1D* h_cut1 = new TH1D("h_jet_pt_cut1", ";jet p_{T} [GeV];Counts", 13, 15.0, 80.0);
  TH1D* h_cut2 = new TH1D("h_jet_pt_cut2", ";jet p_{T} [GeV];Counts", 13, 15.0, 80.0);
  TH1D* h_events_cut1 = new TH1D("h_events_cut1", ";Selection;Events", 1, 0.0, 1.0);
  TH1D* h_events_cut2 = new TH1D("h_events_cut2", ";Selection;Events", 1, 0.0, 1.0);

  h_cut1->Sumw2();
  h_cut2->Sumw2();
  h_events_cut1->Sumw2();
  h_events_cut2->Sumw2();

  const Long64_t nentries = tree->GetEntries();
  if (start < 0) start = 0;
  if (end < 0 || end > nentries) end = nentries;
  if (start >= end) {
    TFile* fout_empty = TFile::Open(output_name, "RECREATE");
    h_cut1->Write();
    h_cut2->Write();
    h_events_cut1->Write();
    h_events_cut2->Write();
    fout_empty->Close();
    fin->Close();
    return true;
  }

  cout << "Thread " << thread_id << ": processing entries " << start << " to " << end
       << " (" << end - start << " total) from " << input_name << endl;

  for (Long64_t ievt = start; ievt < end; ++ievt) {
    if ((ievt - start) % 500000 == 0) {
      cout << "Thread " << thread_id << ": Event " << (ievt - start) << "/" << (end - start)
           << " (" << Form("%.1f", 100.0 * (ievt - start) / (end - start)) << "%)" << endl;
    }

    tree->GetEntry(ievt);
    if (jet_n < 0 || jet_n > kMaxJets) continue;

    const pair<int, int> leading_pair = find_leading_subleading_by_et(jet_n, jet_et);
    const int lead_idx = leading_pair.first;
    const int sub_idx = leading_pair.second;

    bool pass_cut1 = true;
    if (lead_idx < 0 || sub_idx < 0) pass_cut1 = false;

    int n_jets_et_gt5 = 0;
    for (int i = 0; i < jet_n; ++i) {
      if (jet_et[i] > 5) ++n_jets_et_gt5;
    }
    if (n_jets_et_gt5 >= 10) pass_cut1 = false;
    if (pass_cut1 && !passes_shifted_time_cut(jet_t[lead_idx])) pass_cut1 = false;
    if (pass_cut1 && std::abs(jet_t[lead_idx] - jet_t[sub_idx]) >= 3) pass_cut1 = false;
    if (pass_cut1 && wrapped_dphi(jet_phi[lead_idx], jet_phi[sub_idx]) < 3 * TMath::Pi() / 4) pass_cut1 = false;
    if (pass_cut1 && (jet_et[lead_idx] <= 0 || jet_et[sub_idx] / jet_et[lead_idx] < 0.3)) pass_cut1 = false;

    if (pass_cut1) {
      h_events_cut1->Fill(0.5);
      for (int i = 0; i < jet_n; ++i) {
        if(jet_et[i] <= 0) continue;

        if (std::fabs(jet_eta[i]) >= 0.7) continue;
        h_cut1->Fill(jet_pt[i]);
      }
    }

    vector<int> timed_jets;
    timed_jets.reserve(jet_n);
    for (int i = 0; i < jet_n; ++i) {
      if(jet_et[i] <= 0) continue;
      if (passes_shifted_time_cut(jet_t[i])) timed_jets.push_back(i);
    }

    int best_i = -1;
    int best_j = -1;
    float best_lead_et = -999;

    for (size_t ia = 0; ia < timed_jets.size(); ++ia) {
      for (size_t ib = ia + 1; ib < timed_jets.size(); ++ib) {
        const int i = timed_jets[ia];
        const int j = timed_jets[ib];
        if (!passes_pair_cuts(i, j, jet_et, jet_t, jet_phi)) continue;

        const float pair_lead_et = std::max(jet_et[i], jet_et[j]);
        if (pair_lead_et > best_lead_et) {
          best_lead_et = pair_lead_et;
          best_i = i;
          best_j = j;
        }
      }
    }

    if (best_i < 0 || best_j < 0) continue;

    h_events_cut2->Fill(0.5);
    const float threshold_et = std::min(jet_et[best_i], jet_et[best_j]);
    for (size_t i = 0; i < timed_jets.size(); ++i) {
      const int idx = timed_jets[i];
      if(jet_et[idx] <= 0) continue;
      const bool is_pair_jet = (idx == best_i || idx == best_j);
      if (!is_pair_jet && jet_et[idx] >= threshold_et) continue;
      if (std::fabs(jet_eta[idx]) >= 0.7) continue;
      h_cut2->Fill(jet_pt[idx]);
    }
  }

  TFile* fout = TFile::Open(output_name, "RECREATE");
  if (!fout || fout->IsZombie()) {
    cerr << "ERROR: cannot create output file " << output_name << endl;
    fin->Close();
    return false;
  }

  h_cut1->Write();
  h_cut2->Write();
  h_events_cut1->Write();
  h_events_cut2->Write();

  fout->Close();
  fin->Close();
  return true;
}

}  // namespace

void make_timing_spectra(int nthreads=8, const char* input_name = "outree_skim_trigger22_merged.root",const char* output_name = "timing_spectra.root")
{
  if (nthreads < 1) nthreads = 1;

  TFile* fin = TFile::Open(input_name, "READ");
  if (!fin || fin->IsZombie()) {
    cerr << "ERROR: cannot open input file " << input_name << endl;
    return;
  }

  TTree* tree = static_cast<TTree*>(fin->Get("jet_tree"));
  if (!tree) {
    cerr << "ERROR: cannot find jet_tree in " << input_name << endl;
    fin->Close();
    return;
  }

  const Long64_t nentries = tree->GetEntries();
  fin->Close();

  const Long64_t entries_per_thread = (nentries + nthreads - 1) / nthreads;
  const string output_stem = string(output_name);
  const size_t dot_pos = output_stem.rfind(".root");
  const string thread_prefix =
      (dot_pos == string::npos) ? output_stem : output_stem.substr(0, dot_pos);

  vector<pid_t> pids;
  for (int i = 0; i < nthreads; ++i) {
    const Long64_t start = i * entries_per_thread;
    const Long64_t end = std::min(nentries, start + entries_per_thread);
    if (start >= nentries) break;

    const string thread_output = Form("%s_thread%d.root", thread_prefix.c_str(), i);
    const pid_t pid = fork();
    if (pid == 0) {
      _exit(make_timing_spectra_thread(input_name, thread_output.c_str(), i, start, end) ? 0 : 1);
    } else if (pid < 0) {
      cerr << "ERROR: fork failed for thread " << i << endl;
      break;
    }
    pids.push_back(pid);
  }

  bool all_ok = true;
  for (size_t i = 0; i < pids.size(); ++i) {
    int status = 0;
    if (waitpid(pids[i], &status, 0) == -1) {
      cerr << "ERROR: waitpid failed for process " << pids[i] << endl;
      all_ok = false;
    } else if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
      cerr << "ERROR: process " << pids[i] << " exited with failure." << endl;
      all_ok = false;
    }
  }

  if (!all_ok) {
    cerr << "ERROR: one or more worker threads failed." << endl;
    return;
  }

  const string merge_cmd = Form("hadd -f %s %s_thread*.root", output_name, thread_prefix.c_str());
  cout << "Merging: " << merge_cmd << endl;
  if (system(merge_cmd.c_str()) != 0) {
    cerr << "ERROR: hadd failed." << endl;
    return;
  }

  const string cleanup_cmd = Form("rm -f %s_thread*.root", thread_prefix.c_str());
  cout << "Cleaning up: " << cleanup_cmd << endl;
  if (system(cleanup_cmd.c_str()) != 0) {
    cerr << "WARNING: failed to remove temporary thread files." << endl;
  }

  cout << "Wrote spectra to " << output_name << endl;
}

void make_timing_spectra_range(const char* input_name = "outree_skim_trigger22_merged.root",
                               const char* output_name = "timing_spectra_range.root",
                               int thread_id = 0,
                               Long64_t start = 0,
                               Long64_t end = 10000)
{
  make_timing_spectra_thread(input_name, output_name, thread_id, start, end);
}
