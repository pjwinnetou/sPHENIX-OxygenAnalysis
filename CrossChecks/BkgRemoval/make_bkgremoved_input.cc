#include <iostream>

#include "TFile.h"
#include "TKey.h"
#include "TObject.h"

// Build the "bkg-removed" input for the local CrossChecks/BkgRemoval/ chain by
// copying ../../HistMaker/inputdatarecohist_jet_isMB0_dijet0.root through
// unchanged. The nominal HistMaker (MakeInputDataRecoHistJet.cpp) already
// multiplies the canonical h_sub_jet_pt_calib_cent_{all,0..3} by the BkgPurity
// window-method purity, so any additional multiplication here would
// double-apply it. The mirror script make_nobkgremoved_input.cc swaps in the
// _mbdeffcorr (pre-purity) snapshots to produce the no-bkg-subtraction leg.

void make_bkgremoved_input()
{
  const char* in_path  = "../../HistMaker/inputdatarecohist_jet_isMB0_dijet0.root";
  const char* out_path = "inputdatarecohist_jet_isMB0_dijet0_bkgremoved.root";

  TFile* fin = TFile::Open(in_path, "READ");
  if (!fin || fin->IsZombie()) { std::cerr << "Cannot open " << in_path << std::endl; return; }

  TFile* fout = TFile::Open(out_path, "RECREATE");
  if (!fout || fout->IsZombie()) { std::cerr << "Cannot create " << out_path << std::endl; return; }

  TIter next(fin->GetListOfKeys());
  TKey* key = nullptr;
  while ((key = (TKey*) next())) {
    const char* kname = key->GetName();
    TObject* obj = fin->Get(kname);
    if (!obj) continue;
    fout->cd();
    obj->Write(kname, TObject::kOverwrite);
    delete obj;
  }

  fout->Close();
  fin->Close();
  std::cout << "Wrote " << out_path << " (plain copy of " << in_path << ")" << std::endl;
}
