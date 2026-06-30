#define debugging_cxx
#include "debugging.h"
#include <TH2.h>
#include <TStyle.h>
#include <TCanvas.h>

void debugging::Loop()
{
   if (fChain == 0) return;


   TFile *f = new TFile("out_debug.root","recreate");
   TH1D* h = new TH1D("h","",10,15,80);

   Long64_t nentries = fChain->GetEntriesFast();

   Long64_t nbytes = 0, nb = 0;
   for (Long64_t jentry=0; jentry<nentries;jentry++) {
      Long64_t ientry = LoadTree(jentry);
      if (ientry < 0) break;
      nb = fChain->GetEntry(jentry);   nbytes += nb;

      int leadingjet_idx=-1;
      int subleadingjet_idx=-1;
      float leadingjete=-1;
      float subleadingjete=-1;

      int njetscut = 0;
      for(int i=0; i<jet_n; i++){
        float e = jet_et[i];

        if(e<0) continue;
        if(e>5) njetscut++;

        if( e >  leadingjete)
        {
          subleadingjete = leadingjete;
          subleadingjet_idx = leadingjet_idx;
          leadingjet_idx = i;
          leadingjete = e;
        }
        else if(e < leadingjete && e>subleadingjete)
        {
          subleadingjete = e;
          subleadingjet_idx = i;
        }
      }

      if(subleadingjet_idx<0 || leadingjet_idx<0) continue;
      if( njetscut>=10) continue;

      if(std::abs(jet_t[leadingjet_idx] + 2) > 6) continue;
      if(std::abs(jet_t[leadingjet_idx] - jet_t[subleadingjet_idx]) > 3) continue;

      float dphi = std::abs(jet_phi[leadingjet_idx] - jet_phi[subleadingjet_idx]);
      if(dphi > M_PI) dphi = 2*M_PI - dphi;
      if(dphi < 3*M_PI/4) continue;
      if(jet_et[subleadingjet_idx]/jet_et[leadingjet_idx] < 0.3) continue;

      for(int i=0; i<jet_n; i++){
        float e = jet_et[i];
        if(e<0)continue;
        if(std::abs(jet_eta[i]) >0.7) continue;
        h->Fill(jet_pt[i]);
      }
   }
   f->cd();
   h->Write();
}
