#include <iostream>
#include <string>
#include <unordered_set>

#include "TFile.h"
#include "TH1D.h"
#include "TKey.h"

// Build a "no bkg subtraction" clone of HistMaker/inputdatarecohist_jet_isMB0_dijet0.root.
// HistMaker now multiplies the canonical h_sub_jet_pt_calib_cent_{all,0..3} by the
// BkgPurity window-method purity (see MakeInputDataRecoHistJet.cpp around line 426),
// and snapshots the pre-multiplication values under _mbdeffcorr aliases. To undo the
// multiplication for the cross-check, replace those 5 canonical hists with their
// _mbdeffcorr siblings; copy every other key through unchanged.
//
// The downstream chain (makeunfolding_baseline / makeunfolding /
// check_unfold_iter_total_metric / get_final_spectra) reads only those 5 canonical
// names from this file, so the bootstraps, JES variations, fine-binning, and _raw
// hists do not need to be touched.

void make_nobkgremoved_input()
{
  const char* in_path  = "../../HistMaker/inputdatarecohist_jet_isMB0_dijet0.root";
  const char* out_path = "inputdatarecohist_jet_isMB0_dijet0_nobkgremoved.root";

  TFile* fin = TFile::Open(in_path, "READ");
  if (!fin || fin->IsZombie()) { std::cerr << "Cannot open " << in_path << std::endl; return; }

  TFile* fout = TFile::Open(out_path, "RECREATE");
  if (!fout || fout->IsZombie()) { std::cerr << "Cannot create " << out_path << std::endl; return; }

  const std::unordered_set<std::string> canonical = {
    "h_sub_jet_pt_calib_cent_all",
    "h_sub_jet_pt_calib_cent_0",
    "h_sub_jet_pt_calib_cent_1",
    "h_sub_jet_pt_calib_cent_2",
    "h_sub_jet_pt_calib_cent_3",
  };

  // Pass 1: copy every key except the 5 canonical names.
  TIter next(fin->GetListOfKeys());
  TKey* key = nullptr;
  while ((key = (TKey*) next())) {
    const std::string kname = key->GetName();
    if (canonical.count(kname)) continue;
    TObject* obj = fin->Get(kname.c_str());
    if (!obj) continue;
    fout->cd();
    obj->Write(kname.c_str(), TObject::kOverwrite);
    delete obj;
  }

  // Pass 2: for each canonical name, write the _mbdeffcorr sibling under the
  // canonical name.
  for (const std::string& target : canonical) {
    const std::string src_name = target + "_mbdeffcorr";
    TH1D* h = static_cast<TH1D*>(fin->Get(src_name.c_str()));
    if (!h) {
      std::cerr << "Missing " << src_name << " in " << in_path
                << "; output will NOT contain " << target << std::endl;
      continue;
    }
    TH1D* hclone = static_cast<TH1D*>(h->Clone(target.c_str()));
    hclone->SetDirectory(nullptr);
    fout->cd();
    hclone->Write(target.c_str(), TObject::kOverwrite);
    std::cout << "Wrote " << target << " <- " << src_name
              << " (integral " << hclone->Integral() << ")" << std::endl;
    delete hclone;
  }

  fout->Close();
  fin->Close();
  std::cout << "Wrote " << out_path << std::endl;
}
