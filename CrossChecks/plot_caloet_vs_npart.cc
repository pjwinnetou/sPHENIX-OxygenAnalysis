// plot_caloet_vs_npart.cc
// Plots totalcalo_et (= totalemcal_et + totalihcal_et + totalohcal_et) vs npart
// using pure MB O+O MC events, no reweighting.
// Produces: profile (mean totalcalo_et per npart), 2D histogram, and 1D projection.
// Output: caloet_vs_npart.root + caloet_vs_npart.pdf

#include <cmath>
#include <iostream>

#include "TChain.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TPad.h"
#include "TLatex.h"
#include "TAxis.h"

void plot_caloet_vs_npart(const char* infile = "../TTrees/MC/outtree_MB_merged.root")
{
  TChain* chain = new TChain("towerntup");
  chain->Add(infile);

  Float_t  vz           = 0.f;
  Short_t  mbd_nhits_south = 0, mbd_nhits_north = 0;
  Float_t  mbd_charge_sum_south = 0.f, mbd_charge_sum_north = 0.f;
  Float_t  totalemcal_et = 0.f, totalihcal_et = 0.f, totalohcal_et = 0.f;
  Int_t    npart = 0, ncoll = 0;
  Bool_t   isMinBias = false;

  chain->SetBranchAddress("vz",               &vz);
  chain->SetBranchAddress("mbd_nhits_south",  &mbd_nhits_south);
  chain->SetBranchAddress("mbd_nhits_north",  &mbd_nhits_north);
  chain->SetBranchAddress("mbd_charge_south", &mbd_charge_sum_south);
  chain->SetBranchAddress("mbd_charge_north", &mbd_charge_sum_north);
  chain->SetBranchAddress("totalemcal_et",    &totalemcal_et);
  chain->SetBranchAddress("totalihcal_et",    &totalihcal_et);
  chain->SetBranchAddress("totalohcal_et",    &totalohcal_et);
  chain->SetBranchAddress("npart",            &npart);
  chain->SetBranchAddress("ncoll",            &ncoll);
  chain->SetBranchAddress("isMinBias",        &isMinBias);

  // 2D histogram: npart (x) vs totalcalo_et (y)
  TH2D* h2 = new TH2D("h2_caloet_vs_npart",
                        ";N_{part};Total Calo E_{T} (GeV)",
                        30, 0, 30,
                        150, 0, 300);
  h2->Sumw2();

  // Profile: mean totalcalo_et per npart bin
  TProfile* prof = new TProfile("prof_caloet_vs_npart",
                                 ";N_{part};<Total Calo E_{T}> (GeV)",
                                 30, 0, 30);

  // Also vs ncoll
  TProfile* prof_ncoll = new TProfile("prof_caloet_vs_ncoll",
                                       ";N_{coll};<Total Calo E_{T}> (GeV)",
                                       30, 0, 30);
  TH2D* h2_ncoll = new TH2D("h2_caloet_vs_ncoll",
                              ";N_{coll};Total Calo E_{T} (GeV)",
                              30, 0, 30,
                              150, 0, 300);
  h2_ncoll->Sumw2();

  // 1D totalcalo_et for a few npart slices
  TH1D* h_et_npart0  = new TH1D("h_et_npart0",  "N_{part} = 2;Total Calo E_{T} (GeV);counts", 150, 0, 300);
  TH1D* h_et_npart1  = new TH1D("h_et_npart1",  "N_{part} 3-4;Total Calo E_{T} (GeV);counts",  150, 0, 300);
  TH1D* h_et_npart2  = new TH1D("h_et_npart2",  "N_{part} 5-8;Total Calo E_{T} (GeV);counts",  150, 0, 300);
  TH1D* h_et_npart3  = new TH1D("h_et_npart3",  "N_{part} 9-16;Total Calo E_{T} (GeV);counts", 150, 0, 300);
  TH1D* h_et_npart4  = new TH1D("h_et_npart4",  "N_{part} >= 17;Total Calo E_{T} (GeV);counts",150, 0, 300);

  const Long64_t nEntries = chain->GetEntries();
  std::cout << "Total entries: " << nEntries << std::endl;

  long long npass = 0;
  for (Long64_t iev = 0; iev < nEntries; ++iev) {
    if (iev % 1000000 == 0) std::cout << "  " << iev << "/" << nEntries << std::endl;
    chain->GetEntry(iev);

    // Basic event selection (same as analysis)
    if (std::abs(vz) > 60.f) continue;
    if (mbd_nhits_south < 1 || mbd_nhits_north < 1) continue;

    const float mbd_charge_sum = mbd_charge_sum_south + mbd_charge_sum_north;
    if (mbd_charge_sum > 200.f) continue;  // same cut as jet analysis
    if (mbd_charge_sum < 1.f)   continue;  // remove noise

    const float totalcalo_et = totalemcal_et + totalihcal_et + totalohcal_et;
    if (totalcalo_et < 0.f || !std::isfinite(totalcalo_et)) continue;
    if (npart <= 0) continue;

    h2->Fill(npart, totalcalo_et);
    prof->Fill(npart, totalcalo_et);
    prof_ncoll->Fill(ncoll, totalcalo_et);
    h2_ncoll->Fill(ncoll, totalcalo_et);

    if (npart == 2)                        h_et_npart0->Fill(totalcalo_et);
    else if (npart >= 3  && npart <= 4)    h_et_npart1->Fill(totalcalo_et);
    else if (npart >= 5  && npart <= 8)    h_et_npart2->Fill(totalcalo_et);
    else if (npart >= 9  && npart <= 16)   h_et_npart3->Fill(totalcalo_et);
    else if (npart >= 17)                  h_et_npart4->Fill(totalcalo_et);

    ++npass;
  }

  std::cout << "Events passing cuts: " << npass << std::endl;

  // Save histograms
  TFile* fout = TFile::Open("caloet_vs_npart.root", "RECREATE");
  h2->Write();
  prof->Write();
  prof_ncoll->Write();
  h_et_npart0->Write();
  h_et_npart1->Write();
  h_et_npart2->Write();
  h_et_npart3->Write();
  h_et_npart4->Write();
  h2_ncoll->Write();
  fout->Close();

  // Draw
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetPadLeftMargin(0.14);
  gStyle->SetPadRightMargin(0.05);
  gStyle->SetPadBottomMargin(0.12);
  gStyle->SetPadTopMargin(0.05);

  TCanvas* c1 = new TCanvas("c1", "", 1200, 500);
  c1->Divide(2, 1);

  // Left: profile
  c1->cd(1);
  prof->SetMarkerStyle(20);
  prof->SetMarkerSize(0.8);
  prof->SetLineColor(kBlack);
  prof->GetXaxis()->SetTitle("N_{part}");
  prof->GetYaxis()->SetTitle("<Total Calo E_{T}> (GeV)");
  prof->GetXaxis()->SetTitleSize(0.05);
  prof->GetYaxis()->SetTitleSize(0.05);
  prof->Draw("E1");
  TLatex lat;
  lat.SetNDC();
  lat.SetTextSize(0.04);
  lat.DrawLatex(0.2, 0.88, "O+O MB MC, no reweighting");
  lat.DrawLatex(0.2, 0.82, "|v_{z}|<60, MBD nhit #geq 1 each side");

  // Right: 2D
  c1->cd(2);
  gStyle->SetPalette(kBird);
  gPad->SetLogz();
  h2->Draw("COLZ");
  h2->GetXaxis()->SetTitle("N_{part}");
  h2->GetYaxis()->SetTitle("Total Calo E_{T} (GeV)");
  h2->GetXaxis()->SetTitleSize(0.05);
  h2->GetYaxis()->SetTitleSize(0.05);
  // overlay profile on top
  prof->SetLineColor(kRed);
  prof->SetMarkerColor(kRed);
  prof->Draw("E1 SAME");

  c1->SaveAs("caloet_vs_npart.pdf");

  // Second canvas: 1D slices
  TCanvas* c2 = new TCanvas("c2", "", 800, 600);
  gStyle->SetPadLeftMargin(0.12);
  int colors[5] = {kGray+2, kBlue-3, kGreen+2, kOrange+1, kRed};
  const char* labels[5] = {"N_{part}=2", "N_{part}=3-4", "N_{part}=5-8", "N_{part}=9-16", "N_{part}#geq17"};
  TH1D* hslices[5] = {h_et_npart0, h_et_npart1, h_et_npart2, h_et_npart3, h_et_npart4};
  double ymax = 0;
  for (int i = 0; i < 5; ++i) {
    if (hslices[i]->GetMaximum() > ymax) ymax = hslices[i]->GetMaximum();
  }
  for (int i = 0; i < 5; ++i) {
    hslices[i]->Scale(1.0 / (hslices[i]->Integral() > 0 ? hslices[i]->Integral() : 1));
    hslices[i]->SetLineColor(colors[i]);
    hslices[i]->SetLineWidth(2);
  }
  double ymax2 = 0;
  for (int i = 0; i < 5; ++i) if (hslices[i]->GetMaximum() > ymax2) ymax2 = hslices[i]->GetMaximum();
  hslices[0]->GetYaxis()->SetRangeUser(0, ymax2 * 1.3);
  hslices[0]->GetXaxis()->SetTitle("Total Calo E_{T} (GeV)");
  hslices[0]->GetYaxis()->SetTitle("Normalized counts");
  hslices[0]->Draw("HIST");
  for (int i = 1; i < 5; ++i) hslices[i]->Draw("HIST SAME");
  TLatex lat2;
  lat2.SetNDC();
  lat2.SetTextSize(0.038);
  lat2.DrawLatex(0.14, 0.93, "O+O MB MC, no reweighting, |v_{z}|<60, MBD nhit #geq 2");
  for (int i = 0; i < 5; ++i) {
    lat2.SetTextColor(colors[i]);
    lat2.DrawLatex(0.62, 0.88 - 0.06*i, labels[i]);
  }
  c2->SaveAs("caloet_vs_npart_slices.pdf");

  // Third canvas: ncoll 2D + profile
  TCanvas* c3 = new TCanvas("c3", "", 1200, 500);
  c3->Divide(2, 1);
  c3->cd(1);
  gPad->SetRightMargin(0.05);
  prof_ncoll->SetMarkerStyle(20);
  prof_ncoll->SetMarkerSize(0.8);
  prof_ncoll->SetLineColor(kBlack);
  prof_ncoll->GetXaxis()->SetTitle("N_{coll}");
  prof_ncoll->GetYaxis()->SetTitle("<Total Calo E_{T}> (GeV)");
  prof_ncoll->GetXaxis()->SetTitleSize(0.05);
  prof_ncoll->GetYaxis()->SetTitleSize(0.05);
  prof_ncoll->Draw("E1");
  TLatex lat3;
  lat3.SetNDC();
  lat3.SetTextSize(0.04);
  lat3.DrawLatex(0.2, 0.88, "O+O MB MC, no reweighting");
  lat3.DrawLatex(0.2, 0.82, "|v_{z}|<60, MBD nhit #geq 1 each side");
  c3->cd(2);
  gPad->SetRightMargin(0.16);
  gPad->SetLogz();
  gStyle->SetPalette(kBird);
  h2_ncoll->Draw("COLZ");
  h2_ncoll->GetXaxis()->SetTitle("N_{coll}");
  h2_ncoll->GetYaxis()->SetTitle("Total Calo E_{T} (GeV)");
  h2_ncoll->GetXaxis()->SetTitleSize(0.05);
  h2_ncoll->GetYaxis()->SetTitleSize(0.05);
  prof_ncoll->SetLineColor(kRed);
  prof_ncoll->SetMarkerColor(kRed);
  prof_ncoll->Draw("E1 SAME");
  c3->SaveAs("caloet_vs_ncoll.pdf");

  std::cout << "Saved caloet_vs_npart.pdf, caloet_vs_npart_slices.pdf, caloet_vs_ncoll.pdf" << std::endl;
}
