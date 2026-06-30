#include <vector>
#include <iostream>
#include <cmath>

#include "TFile.h"
#include "TTree.h"
#include "TH2D.h"
#include "TCanvas.h"

void plot_samebin_jet_multiplicity(const char* infile = "../Skimmer/outree_skimjet_data_for_trigger_jet12_merged.root",
                                   const char* outroot = "samebin_jet_multiplicity.root",
                                   const char* outpdf = "samebin_jet_multiplicity.pdf",
                                   bool require_mbd = false)
{
  TFile *f = TFile::Open(infile, "READ");
  if(!f || f->IsZombie()){
    std::cerr << "Failed to open input file: " << infile << std::endl;
    return;
  }

  TTree *t = static_cast<TTree*>(f->Get("tree"));
  if(!t){
    std::cerr << "Failed to get tree from: " << infile << std::endl;
    f->Close();
    return;
  }

  t->SetBranchStatus("*", 0);
  t->SetBranchStatus("vz", 1);
  t->SetBranchStatus("mbd_nhits_north", 1);
  t->SetBranchStatus("mbd_nhits_south", 1);
  t->SetBranchStatus("nJetsSub", 1);
  t->SetBranchStatus("jet_sub_pt", 1);
  t->SetBranchStatus("jet_sub_eta", 1);
  t->SetBranchStatus("jet_sub_mbd_time", 1);

  Float_t vz = 0;
  Short_t mbd_nhits_north = 0, mbd_nhits_south = 0, nJetsSub = 0;
  Float_t jet_sub_pt[300];
  Float_t jet_sub_eta[300];
  Float_t jet_sub_mbd_time[300];

  t->SetBranchAddress("vz", &vz);
  t->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
  t->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
  t->SetBranchAddress("nJetsSub", &nJetsSub);
  t->SetBranchAddress("jet_sub_pt", jet_sub_pt);
  t->SetBranchAddress("jet_sub_eta", jet_sub_eta);
  t->SetBranchAddress("jet_sub_mbd_time", jet_sub_mbd_time);

  const int nPtBins = 100;
  const double ptMin = 0.0;
  const double ptMax = 100.0;
  const double ptBinWidth = (ptMax - ptMin) / nPtBins;
  const int maxCountY = 20;

  TH2D *h_samebin_mult = new TH2D("h_samebin_mult",
                                  ";subjet p_{T} [GeV];Jets in same p_{T} bin per event",
                                  nPtBins, ptMin, ptMax,
                                  maxCountY, 0.5, maxCountY + 0.5);

  const Long64_t nentries = t->GetEntries();
  for(Long64_t i = 0; i < nentries; ++i){
    t->GetEntry(i);
    if(i % 1000000 == 0){
      std::cout << "Processing entry " << i << "/" << nentries
                << " (" << 100.0 * static_cast<double>(i) / static_cast<double>(nentries) << "%)" << std::endl;
    }

    if(require_mbd && !(vz > -990 && mbd_nhits_north > 0 && mbd_nhits_south > 0)) continue;

    std::vector<int> counts(nPtBins, 0);
    for(int j = 0; j < nJetsSub; ++j){
      if(j >= 300) break;
      if(std::abs(jet_sub_eta[j]) > 0.7) continue;
      if(std::abs(jet_sub_mbd_time[j]) > 8) continue;

      const double pt = jet_sub_pt[j];
      if(pt < ptMin || pt >= ptMax) continue;
      const int ibin = static_cast<int>((pt - ptMin) / ptBinWidth);
      if(ibin < 0 || ibin >= nPtBins) continue;
      counts[ibin]++;
    }

    for(int ibin = 0; ibin < nPtBins; ++ibin){
      if(counts[ibin] <= 0) continue;
      const double x = ptMin + (ibin + 0.5) * ptBinWidth;
      const double y = counts[ibin] > maxCountY ? maxCountY : counts[ibin];
      h_samebin_mult->Fill(x, y);
    }
  }

  TCanvas *c = new TCanvas("c_samebin_jet_multiplicity", "", 900, 700);
  c->SetMargin(0.12, 0.14, 0.12, 0.08);
  c->SetLogz();
  h_samebin_mult->Draw("COLZ");

  TFile *fout = TFile::Open(outroot, "RECREATE");
  h_samebin_mult->Write();
  c->Write();
  fout->Close();

  c->SaveAs(outpdf);
  f->Close();
}
