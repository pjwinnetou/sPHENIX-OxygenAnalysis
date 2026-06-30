#include <algorithm>
#include <cmath>
#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TMatrixD.h"
#include "TVectorD.h"

#include "RooUnfold.h"
#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"

int main() {
  gStyle->SetOptStat(0);

  const double bins[] = {20., 28., 36., 44., 52., 60., 70., 80.};
  const int nBins = sizeof(bins) / sizeof(double) - 1;
  const int nEvents = 1000;
  const double pMatch = 0.70;
  const double pMiss = 0.20;
  const double pFake = 0.10;


  TRandom3 rng(12345);

  TH1D* hTruth = new TH1D("hTruth", ";Jet p_{T} [GeV];Counts", nBins, bins);
  TH1D* hMeasured = new TH1D("hMeasured", ";Jet p_{T} [GeV];Counts", nBins, bins);
  TH1D* hMiss = new TH1D("hMiss", ";Jet p_{T} [GeV];Counts", nBins, bins);
  TH1D* hFake = new TH1D("hFake", ";Jet p_{T} [GeV];Counts", nBins, bins);
  TH1D* hRecoMatched = new TH1D("hRecoMatched", ";Jet p_{T} [GeV];Counts", nBins, bins);

  TH1D* hRecoTemplate = new TH1D("hRecoTemplate", "", nBins, bins);
  TH1D* hTruthTemplate = new TH1D("hTruthTemplate", "", nBins, bins);
  TH2D* hMatrixTemplate = new TH2D("hMatrixTemplate", "",nBins, bins,nBins, bins);
  RooUnfoldResponse response(hRecoTemplate, hTruthTemplate, hMatrixTemplate, "response", "");

  int nMatch = 0;
  int nMissCount = 0;
  int nFakeCount = 0;

  for (int i = 0; i < nEvents; ++i) {
    const double choice = rng.Uniform();

    if (choice < pMatch) {
      const double truthPt = 20.0 + 60.0 * rng.Uniform();
      double recoPt = rng.Gaus(truthPt, 3.0);
      if (recoPt < 20.0) recoPt = 20.001;
      if (recoPt >= 80.0) recoPt = 79.999;

      hTruth->Fill(truthPt);
      hMeasured->Fill(recoPt);
      hRecoMatched->Fill(recoPt);
      response.Fill(recoPt, truthPt);
      ++nMatch;
      continue;
    }

    if (choice < pMatch + pMiss) {
      const double truthPt = 20.0 + 60.0 * rng.Uniform();
      hTruth->Fill(truthPt);
      hMiss->Fill(truthPt);
      response.Miss(truthPt);
      ++nMissCount;
      continue;
    }

    const double recoPt = 20.0 + 60.0 * rng.Uniform();
    hMeasured->Fill(recoPt);
    hFake->Fill(recoPt);
    response.Fake(recoPt);
    ++nFakeCount;
  }

  std::cout << "response.FakeEntries() = " << response.FakeEntries() << std::endl;
  std::cout << "response.Hfakes()->GetEntries() = " << response.Hfakes()->GetEntries() << std::endl;
  std::cout << "response.Hfakes()->Integral() = " << response.Hfakes()->Integral() << std::endl;

  std::cout << "\n================ INPUT SUMMARY ================\n";
  std::cout << "nMatch = " << nMatch << " nMiss = " << nMissCount << " nFake = " << nFakeCount << std::endl;
  std::cout << "hTruth integral      = " << hTruth->Integral() << std::endl;
  std::cout << "hMeasured integral   = " << hMeasured->Integral() << std::endl;
  std::cout << "hMiss integral       = " << hMiss->Integral() << std::endl;
  std::cout << "hFake integral       = " << hFake->Integral() << std::endl;
  std::cout << "hRecoMatched integral= " << hRecoMatched->Integral() << std::endl;

  std::cout << "\n================ DIRECT HISTOGRAMS ================\n";
  for (int ib = 1; ib <= nBins; ++ib) {
    std::cout << "bin " << ib
              << " truth=" << hTruth->GetBinContent(ib)
              << " recoMatched=" << hRecoMatched->GetBinContent(ib)
              << " measured=" << hMeasured->GetBinContent(ib)
              << " miss=" << hMiss->GetBinContent(ib)
              << " fake=" << hFake->GetBinContent(ib)
              << std::endl;
  }

  std::cout << "\n================ RESPONSE INTERNAL HISTS ================\n";
  for (int ib = 1; ib <= response.Htruth()->GetNbinsX(); ++ib) {
    std::cout << "bin " << ib
              << " responseTruth=" << response.Htruth()->GetBinContent(ib)
              << " responseMeasured=" << response.Hmeasured()->GetBinContent(ib)
              << " responseFakes=" << response.Hfakes()->GetBinContent(ib)
              << std::endl;
  }

  std::cout << "\n================ Hresponse INCLUDING OVERFLOW ================\n";
  TH2* hRespRaw = response.Hresponse();
  for (int iy = 0; iy <= hRespRaw->GetNbinsY() + 1; ++iy) {
    for (int ix = 0; ix <= hRespRaw->GetNbinsX() + 1; ++ix) {
      const double v = hRespRaw->GetBinContent(ix, iy);
      if (v != 0.0) {
        std::cout << "ix=" << ix << " iy=" << iy << " value=" << v << std::endl;
      }
    }
  }

  std::cout << "\n================ Mresponse MATRIX ================\n";
  const TMatrixD& m = response.Mresponse();
  for (int i = 0; i < m.GetNrows(); ++i) {
    for (int j = 0; j < m.GetNcols(); ++j) {
      if (m(i, j) != 0.0) {
        std::cout << "row=" << i << " col=" << j << " value=" << m(i, j) << std::endl;
      }
    }
  }

  std::cout << "\n================ VECTORS PASSED TO BAYES ================\n";
  TVectorD vmeas = response.Vmeasured();
  TVectorD vtruth = response.Vtruth();
  TVectorD vfakes = response.Vfakes();
  for (int i = 0; i < vmeas.GetNrows(); ++i) std::cout << "vmeas[" << i << "] = " << vmeas[i] << std::endl;
  for (int i = 0; i < vtruth.GetNrows(); ++i) std::cout << "vtruth[" << i << "] = " << vtruth[i] << std::endl;
  for (int i = 0; i < vfakes.GetNrows(); ++i) std::cout << "vfakes[" << i << "] = " << vfakes[i] << std::endl;

  std::cout << "\n================ response.Print() ================\n";
  response.Print();

  response.Hfakes()->Reset();
response.Hfakes()->Add(hFake);
response.ClearCache();

  RooUnfoldBayes unfold(&response, hMeasured, 1, false, true);
  TH1D* hUnfolded = static_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kErrors));
  hUnfolded->SetName("hUnfolded");
  hUnfolded->SetDirectory(nullptr);

  TH1D* hRatio = static_cast<TH1D*>(hUnfolded->Clone("hRatio"));
  hRatio->SetDirectory(nullptr);
  hRatio->Divide(hTruth);

  std::cout << "\n================ UNFOLDED RESULT ================\n";
  for (int ib = 1; ib <= nBins; ++ib) {
    std::cout << "bin " << ib
              << " [" << hTruth->GetXaxis()->GetBinLowEdge(ib)
              << ", " << hTruth->GetXaxis()->GetBinUpEdge(ib) << "]"
              << " truth=" << hTruth->GetBinContent(ib)
              << " measured=" << hMeasured->GetBinContent(ib)
              << " unfolded=" << hUnfolded->GetBinContent(ib)
              << " ratio=" << hRatio->GetBinContent(ib)
              << std::endl;
  }

  double maxAbsDiff = 0.0;
  double maxRatioDiff = 0.0;
  double maxTop = 0.0;
  double maxRatio = 0.0;
  for (int ib = 1; ib <= nBins; ++ib) {
    maxAbsDiff = std::max(maxAbsDiff, std::abs(hUnfolded->GetBinContent(ib) - hTruth->GetBinContent(ib)));
    maxRatioDiff = std::max(maxRatioDiff, std::abs(hRatio->GetBinContent(ib) - 1.0));
    maxTop = std::max(maxTop, hTruth->GetBinContent(ib));
    maxTop = std::max(maxTop, hMeasured->GetBinContent(ib));
    maxTop = std::max(maxTop, hUnfolded->GetBinContent(ib));
    maxRatio = std::max(maxRatio, hRatio->GetBinContent(ib));
  }

  std::cout << "\nMax absolute bin difference = " << maxAbsDiff << std::endl;
  std::cout << "Max absolute ratio deviation = " << maxRatioDiff << std::endl;

  TH2D* hResponse = static_cast<TH2D*>(response.HresponseNoOverflow()->Clone("hResponse"));
  hResponse->SetDirectory(nullptr);

  TCanvas c("c", "", 1200, 900);
  c.Divide(2, 2);

  c.cd(1);
  gPad->SetLogy();
  hTruth->SetLineColor(kBlack);
  hTruth->SetMarkerColor(kBlack);
  hTruth->SetMarkerStyle(20);
  hTruth->SetLineWidth(2);
  hMeasured->SetLineColor(kRed + 1);
  hMeasured->SetMarkerColor(kRed + 1);
  hMeasured->SetMarkerStyle(24);
  hMeasured->SetLineWidth(2);
  hUnfolded->SetLineColor(kBlue + 1);
  hUnfolded->SetMarkerColor(kBlue + 1);
  hUnfolded->SetMarkerStyle(21);
  hUnfolded->SetLineWidth(2);
  hTruth->SetMinimum(1.0);
  hTruth->SetMaximum(std::max(400.0, 1.5 * maxTop));
  hTruth->SetTitle("Simple self-closure");
  hTruth->Draw("E1");
  hMeasured->Draw("E1 SAME");
  hUnfolded->Draw("E1 SAME");
  TLegend leg(0.55, 0.65, 0.88, 0.88);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.AddEntry(hTruth, "Truth", "lep");
  leg.AddEntry(hMeasured, "Measured", "lep");
  leg.AddEntry(hUnfolded, "Unfolded", "lep");
  leg.Draw();

  c.cd(2);
  gPad->SetLogz();
  hResponse->SetTitle("Response matrix");
  hResponse->GetXaxis()->SetTitle("Reco jet p_{T} [GeV]");
  hResponse->GetYaxis()->SetTitle("Truth jet p_{T} [GeV]");
  hResponse->Draw("COLZ TEXT");

  c.cd(3);
  hRatio->SetLineColor(kBlue + 1);
  hRatio->SetMarkerColor(kBlue + 1);
  hRatio->SetMarkerStyle(21);
  hRatio->SetLineWidth(2);
  hRatio->SetTitle("Closure ratio");
  hRatio->GetYaxis()->SetTitle("Unfolded / truth");
  hRatio->SetMinimum(0.0);
  hRatio->SetMaximum(std::max(2.0, 1.2 * maxRatio));
  hRatio->Draw("E1");
  TLine line(20.0, 1.0, 80.0, 1.0);
  line.SetLineStyle(2);
  line.Draw("SAME");

  c.cd(4);
  TLatex text;
  text.SetNDC();
  text.SetTextSize(0.045);
  text.DrawLatex(0.10, 0.85, Form("Events = %d", nEvents));
  text.DrawLatex(0.10, 0.72, Form("Matched = %d", nMatch));
  text.DrawLatex(0.10, 0.59, Form("Miss = %d", nMissCount));
  text.DrawLatex(0.10, 0.46, Form("Fake = %d", nFakeCount));
  text.DrawLatex(0.10, 0.30, Form("Max |unfolded - truth| = %.3e", maxAbsDiff));
  text.DrawLatex(0.10, 0.17, Form("Max |ratio - 1| = %.3e", maxRatioDiff));

  c.SaveAs("00_self_closure_miss_fake.pdf");

  TFile outFile("00_self_closure_miss_fake.root", "RECREATE");
  hTruth->Write();
  hMeasured->Write();
  hMiss->Write();
  hFake->Write();
  hRecoMatched->Write();
  hResponse->Write();
  static_cast<TH1D*>(response.Htruth()->Clone("hResponseTruth"))->Write();
  static_cast<TH1D*>(response.Hmeasured()->Clone("hResponseMeasured"))->Write();
  static_cast<TH1D*>(response.Hfakes()->Clone("hResponseFakes"))->Write();
  hUnfolded->Write();
  hRatio->Write();
  outFile.Close();

  return 0;
}

