#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include "TFile.h"
#include "TSystem.h"
#include "TTree.h"

namespace {

struct CountResult {
  Long64_t num   = 0;  // |vz|<60 & Nhit_S>=1 & Nhit_N>=1 & trig[14]==1
  Long64_t denom = 0;  // trig[14]==1 & |vz|<250
};

std::string TempFile(int ip)
{
  char buf[64];
  std::snprintf(buf, sizeof(buf), "tmp_count_mb_passing_data_%02d.dat", ip);
  return buf;
}

bool WriteResult(const std::string& path, const CountResult& r)
{
  std::ofstream out(path);
  if (!out) return false;
  out << r.num << ' ' << r.denom << '\n';
  return static_cast<bool>(out);
}

bool ReadResult(const std::string& path, CountResult& r)
{
  std::ifstream in(path);
  if (!in) return false;
  in >> r.num >> r.denom;
  return static_cast<bool>(in);
}

bool CountRange(const char* input, Long64_t start, Long64_t end, int worker_id, CountResult& out)
{
  TFile* fin = TFile::Open(input, "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "ERROR: cannot open " << input << std::endl;
    return false;
  }
  TTree* tree = static_cast<TTree*>(fin->Get("towerntup"));
  if (!tree) {
    std::cerr << "ERROR: missing towerntup in " << input << std::endl;
    fin->Close();
    return false;
  }

  tree->SetBranchStatus("*", 0);
  for (const char* br : {"vz", "mbd_nhits_south", "mbd_nhits_north", "ScaledTriggerBit"}) {
    tree->SetBranchStatus(br, 1);
  }

  Float_t vz = 0.f;
  Short_t nhits_s = 0, nhits_n = 0;
  Bool_t  scaled_trigger_bit[64] = {};
  tree->SetBranchAddress("vz", &vz);
  tree->SetBranchAddress("mbd_nhits_south", &nhits_s);
  tree->SetBranchAddress("mbd_nhits_north", &nhits_n);
  tree->SetBranchAddress("ScaledTriggerBit", scaled_trigger_bit);

  const Long64_t nentries = tree->GetEntries();
  if (start < 0) start = 0;
  if (end < 0 || end > nentries) end = nentries;
  if (start > end) start = end;
  const Long64_t total_events = end - start;

  std::cout << "Worker " << worker_id
            << ": processing entries " << start << " to " << end
            << " (" << total_events << " events)" << std::endl;

  for (Long64_t i = start; i < end; ++i) {
    const Long64_t processed = i - start;
    if (processed % 1000000 == 0 && processed > 0) {
      std::cout << "Worker " << worker_id << ": " << processed << "/" << total_events << std::endl;
    }
    tree->GetEntry(i);
    if (scaled_trigger_bit[14] != 1) continue;
    if (std::abs(vz) >= 250.0f) continue;
    ++out.denom;
    if (std::abs(vz) < 60.0f && nhits_s >= 1 && nhits_n >= 1) {
      ++out.num;
    }
  }

  std::cout << "Worker " << worker_id << ": done (num=" << out.num << ", denom=" << out.denom << ")" << std::endl;

  fin->Close();
  return true;
}

}  // namespace

void count_mb_passing_data(
    const char* input   = "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/TTrees/Out_Pro001_pcdb001_MBonly_VtxCut150_merged_part1.root",
    const char* outtxt  = "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/mb_passing_count.txt",
    int nproc = 60)
{
  if (nproc < 1) nproc = 1;

  TFile* fin = TFile::Open(input, "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "ERROR: cannot open " << input << std::endl;
    return;
  }
  TTree* tree = static_cast<TTree*>(fin->Get("towerntup"));
  if (!tree) {
    std::cerr << "ERROR: missing towerntup in " << input << std::endl;
    fin->Close();
    return;
  }
  const Long64_t nentries = tree->GetEntries();
  fin->Close();

  if (nentries <= 0) {
    std::cerr << "ERROR: no entries in towerntup" << std::endl;
    return;
  }

  if (nproc > nentries) nproc = static_cast<int>(nentries);
  const Long64_t entries_per_proc = (nentries + nproc - 1) / nproc;

  std::vector<pid_t> pids;
  pids.reserve(nproc);

  for (int ip = 0; ip < nproc; ++ip) {
    const Long64_t start = ip * entries_per_proc;
    const Long64_t end   = std::min(start + entries_per_proc, nentries);
    if (start >= end) break;

    const pid_t pid = fork();
    if (pid == 0) {
      CountResult partial;
      const bool ok = CountRange(input, start, end, ip, partial) && WriteResult(TempFile(ip), partial);
      _exit(ok ? 0 : 1);
    }
    if (pid < 0) {
      std::cerr << "ERROR: fork failed for worker " << ip << std::endl;
      break;
    }
    pids.push_back(pid);
  }

  bool all_success = true;
  for (pid_t pid : pids) {
    int status = 0;
    if (waitpid(pid, &status, 0) == -1) {
      std::cerr << "ERROR: waitpid failed for process " << pid << std::endl;
      all_success = false;
    } else if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
      std::cerr << "ERROR: worker process " << pid << " failed" << std::endl;
      all_success = false;
    }
  }
  if (!all_success) return;

  CountResult total;
  for (int ip = 0; ip < static_cast<int>(pids.size()); ++ip) {
    CountResult partial;
    if (!ReadResult(TempFile(ip), partial)) {
      std::cerr << "ERROR: failed to read " << TempFile(ip) << std::endl;
      return;
    }
    total.num   += partial.num;
    total.denom += partial.denom;
    gSystem->Unlink(TempFile(ip).c_str());
  }

  const double frac = (total.denom > 0) ? static_cast<double>(total.num) / static_cast<double>(total.denom) : 0.0;

  std::cout << "Trigger[14]==1 & |vz|<250 (denom):                 " << total.denom << std::endl;
  std::cout << "Trigger[14]==1 & |vz|<60 & Nhit_S>=1 & N>=1 (num): " << total.num   << std::endl;
  std::cout << "Fraction:                                          " << frac        << std::endl;

  std::ofstream ofs(outtxt, std::ios::app);
  ofs.setf(std::ios::fixed);
  ofs.precision(6);
  ofs << frac << std::endl;
  ofs.close();
  std::cout << "Appended fraction to " << outtxt << std::endl;
}
