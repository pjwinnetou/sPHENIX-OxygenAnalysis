// Redraw caloet_vs_npart plots from saved root file with log z scale
{
  TFile* fin = TFile::Open("caloet_vs_npart.root", "READ");

  TH2D*     h2         = (TH2D*)fin->Get("h2_caloet_vs_npart");
  TProfile* prof       = (TProfile*)fin->Get("prof_caloet_vs_npart");
  TProfile* prof_ncoll = (TProfile*)fin->Get("prof_caloet_vs_ncoll");
  // need a 2D for ncoll too — not saved, will skip for now
  TH1D* hslices[5];
  hslices[0] = (TH1D*)fin->Get("h_et_npart0");
  hslices[1] = (TH1D*)fin->Get("h_et_npart1");
  hslices[2] = (TH1D*)fin->Get("h_et_npart2");
  hslices[3] = (TH1D*)fin->Get("h_et_npart3");
  hslices[4] = (TH1D*)fin->Get("h_et_npart4");

  h2->SetDirectory(nullptr);
  prof->SetDirectory(nullptr);
  prof_ncoll->SetDirectory(nullptr);
  for (int i = 0; i < 5; ++i) hslices[i]->SetDirectory(nullptr);
  fin->Close();

  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetPadLeftMargin(0.14);
  gStyle->SetPadRightMargin(0.14);
  gStyle->SetPadBottomMargin(0.12);
  gStyle->SetPadTopMargin(0.05);

  TCanvas* c1 = new TCanvas("c1", "", 1200, 500);
  c1->Divide(2, 1);

  // Left: profile
  c1->cd(1);
  gPad->SetRightMargin(0.05);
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
  lat.DrawLatex(0.2, 0.82, "|v_{z}|<60, MBD nhit #geq 2");

  // Right: 2D with log z
  c1->cd(2);
  gPad->SetRightMargin(0.16);
  gPad->SetLogz();
  gStyle->SetPalette(kBird);
  h2->Draw("COLZ");
  h2->GetXaxis()->SetTitle("N_{part}");
  h2->GetYaxis()->SetTitle("Total Calo E_{T} (GeV)");
  h2->GetXaxis()->SetTitleSize(0.05);
  h2->GetYaxis()->SetTitleSize(0.05);
  prof->SetLineColor(kRed);
  prof->SetMarkerColor(kRed);
  prof->Draw("E1 SAME");

  c1->SaveAs("caloet_vs_npart.pdf");

  // 1D slices
  TCanvas* c2 = new TCanvas("c2", "", 800, 600);
  gStyle->SetPadRightMargin(0.05);
  int colors[5] = {kGray+2, kBlue-3, kGreen+2, kOrange+1, kRed};
  const char* labels[5] = {"N_{part}=2", "N_{part}=3-4", "N_{part}=5-8", "N_{part}=9-16", "N_{part}#geq17"};
  for (int i = 0; i < 5; ++i) {
    hslices[i]->Scale(1.0 / (hslices[i]->Integral() > 0 ? hslices[i]->Integral() : 1));
    hslices[i]->SetLineColor(colors[i]);
    hslices[i]->SetLineWidth(2);
  }
  double ymax = 0;
  for (int i = 0; i < 5; ++i) if (hslices[i]->GetMaximum() > ymax) ymax = hslices[i]->GetMaximum();
  hslices[0]->GetYaxis()->SetRangeUser(0, ymax * 1.3);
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

  // ncoll profile
  TCanvas* c3 = new TCanvas("c3", "", 600, 500);
  gStyle->SetPadRightMargin(0.05);
  prof_ncoll->SetMarkerStyle(20);
  prof_ncoll->SetMarkerSize(0.8);
  prof_ncoll->SetLineColor(kBlack);
  prof_ncoll->GetXaxis()->SetTitle("N_{coll}");
  prof_ncoll->GetYaxis()->SetTitle("<Total Calo E_{T}> (GeV)");
  prof_ncoll->Draw("E1");
  TLatex lat3;
  lat3.SetNDC();
  lat3.SetTextSize(0.04);
  lat3.DrawLatex(0.18, 0.88, "O+O MB MC, no reweighting");
  c3->SaveAs("caloet_vs_ncoll.pdf");

  printf("Done.\n");
}
