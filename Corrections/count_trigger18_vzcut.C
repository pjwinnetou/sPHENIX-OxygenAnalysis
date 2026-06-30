#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>

#include "TFile.h"
#include "TTree.h"

namespace {

TTree* get_tree(TFile* file)
{
  if (!file) return nullptr;

  if (auto* t = dynamic_cast<TTree*>(file->Get("towerntup"))) return t;
  if (auto* t = dynamic_cast<TTree*>(file->Get("tree"))) return t;
  return nullptr;
}

bool has_branch(TTree* tree, const char* name)
{
  return tree && tree->GetBranch(name);
}

}  // namespace

void count_trigger18_vzcut(const char* infile = "../TTrees/Out_Pro001_pcdb001_VtxCut0_merged.root")
{
  std::unique_ptr<TFile> file(TFile::Open(infile, "READ"));
  if (!file || file->IsZombie()) {
    std::cerr << "Failed to open input file: " << infile << std::endl;
    return;
  }

  TTree* tree = get_tree(file.get());
  if (!tree) {
    std::cerr << "Could not find TTree named 'towerntup' or 'tree' in " << infile << std::endl;
    return;
  }

  Bool_t scaled_bits[64] = {false};
  Float_t vz = 0;
  Short_t mbd_nhits_south = 0;
  Short_t mbd_nhits_north = 0;

  tree->SetBranchStatus("*", 0);
  tree->SetBranchStatus("ScaledTriggerBit", 1);
  tree->SetBranchStatus("vz", 1);
  tree->SetBranchStatus("mbd_nhits_south", 1);
  tree->SetBranchStatus("mbd_nhits_north", 1);

  tree->SetBranchAddress("ScaledTriggerBit", scaled_bits);
  tree->SetBranchAddress("vz", &vz);
  tree->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
  tree->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);

  Long64_t n_total = tree->GetEntries();
  Long64_t n_trigger18 = 0;
  Long64_t n_quality_all = 0;
  Long64_t n_quality_trigger18 = 0;

  for (Long64_t i = 0; i < n_total; ++i) {
    if (i % 10000000 == 0) {
      std::cout << "Processing " << i << " / " << n_total << " (" << (100.0 * static_cast<double>(i) / static_cast<double>(n_total)) << "%)" << std::endl;
    }
    tree->GetEntry(i);

    const bool pass_quality = (std::abs(vz) < 60 && mbd_nhits_south > 0 && mbd_nhits_north > 0);
    const bool fire_trigger18 = (scaled_bits[18] == 1);

    if (pass_quality) ++n_quality_all;
    if (!fire_trigger18) continue;

    ++n_trigger18;
    if (pass_quality) ++n_quality_trigger18;
  }

  const double frac_quality_among_trigger18 = (n_trigger18 > 0) ? static_cast<double>(n_quality_trigger18) / n_trigger18 : 0.0;
  const double frac_quality_among_all = (n_total > 0) ? static_cast<double>(n_quality_all) / n_total : 0.0;

  std::cout << "Input file: " << infile << '\n'
            << "Tree: " << tree->GetName() << '\n'
            << "Total events: " << n_total << '\n'
            << "Events with trigger bit [18] fired: " << n_trigger18 << '\n'
            << "Events passing |vz|<60 and nhit_south>0 and nhit_north>0: " << n_quality_all << '\n'
            << "Trigger[18] events passing |vz|<60 and nhit_south>0 and nhit_north>0: " << n_quality_trigger18 << '\n'
            << "Fraction passing cuts among trigger[18] events: " << frac_quality_among_trigger18 << '\n'
            << "Fraction passing cuts among all events: " << frac_quality_among_all << std::endl;
}
