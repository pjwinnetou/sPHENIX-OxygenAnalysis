#include <vector>

#include "TFile.h"
#include "TH1.h"
#include "TKey.h"

void make_zero_prior_dijet1()
{
  const char* fname = "prior_systematics_dijet1_ptrecoweight0.root";

  TFile* fin = TFile::Open(fname, "READ");
  if (!fin || fin->IsZombie()) { printf("cannot open %s\n", fname); return; }

  std::vector<TH1*> hists;
  for (auto k : *fin->GetListOfKeys()) {
    TObject* o = static_cast<TKey*>(k)->ReadObj();
    TH1* h = dynamic_cast<TH1*>(o);
    if (!h) continue;
    h = static_cast<TH1*>(h->Clone());
    h->SetDirectory(nullptr);
    h->Reset("ICES");  // zero all bin contents and errors
    hists.push_back(h);
  }
  fin->Close();

  TFile* fout = TFile::Open(fname, "RECREATE");
  for (TH1* h : hists) h->Write();
  fout->Close();
  printf("Wrote %d zeroed histograms to %s\n", static_cast<int>(hists.size()), fname);
}
