#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>
#include "../Headers/basicplotutils.h"

void calcncoll()
{ 
  double nColl[nCentBins];
  TFile *f = new TFile("mbdana_npart_82400.root");
  TNtuple *t = (TNtuple*)f->Get("tn_npart");
  Float_t bin, cent_low, cent_high, npart, ncoll;
  t->SetBranchAddress("bin", &bin);
  t->SetBranchAddress("cent_low", &cent_low);
  t->SetBranchAddress("cent_high", &cent_high);
  t->SetBranchAddress("npart", &npart);
  t->SetBranchAddress("ncoll", &ncoll);

  double ncollsum[nCentBins]={0.};
  for(int i=0; i<t->GetEntries(); i++){
    t->GetEntry(i);
    for(int j=0; j<nCentBins; j++){
      if(bin>centbins[j] && bin<=centbins[j+1]) ncollsum[j] += ncoll;
    }
  }
  for(int i=0; i<nCentBins; i++){
    nColl[i] = ncollsum[i]/(centbins[i+1]-centbins[i]);
    std::cout << "Centrality: " << cent_str[i] << ", ncoll: " << nColl[i] << std::endl;
  }
}
