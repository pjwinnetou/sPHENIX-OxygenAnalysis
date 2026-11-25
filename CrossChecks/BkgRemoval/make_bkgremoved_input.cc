#include <iostream>

#include "TFile.h"
#include "TKey.h"
#include "TObject.h"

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
