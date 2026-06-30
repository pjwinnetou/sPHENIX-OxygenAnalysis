#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TParameter.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "../Headers/basicplotutils.h"
#include "../Unfolding/pp_unfolding_utils_unsub.h"

namespace
{
constexpr const char* kUnfoldFile    = "../Unfolding/unfolding_output_pp_unsub.root";
constexpr const char* kDataFile      = "../HistMaker/inputdatarecohist_pp_unsub.root";
constexpr const char* kIterScanFile  = "../Unfolding/itertotal_pp_unsub_bin3to9.root";
constexpr const char* kBestIterParam = "selected_iter_total_metric_pp_unsub";
constexpr const char* kOutputRoot    = "final_spectrum_pp_unsub.root";
constexpr const char* kOutputPlot    = "c_pp_cross_section_unsub.pdf";

int load_best_iter(int fallback)
{
   TFile* fiter = TFile::Open(kIterScanFile, "READ");
   if (!fiter || fiter->IsZombie()) {
      std::cerr << "Missing " << kIterScanFile
                << "; using fallback iter=" << fallback << std::endl;
      if (fiter) fiter->Close();
      return fallback;
   }
   TParameter<int>* p = static_cast<TParameter<int>*>(fiter->Get(kBestIterParam));
   if (!p) {
      std::cerr << "Missing " << kBestIterParam << " in " << kIterScanFile
                << "; using fallback iter=" << fallback << std::endl;
      fiter->Close();
      return fallback;
   }
   const int iter = p->GetVal();
   fiter->Close();
   return (iter > 0) ? iter : fallback;
}

void draw_cross_section(TH1D* hxs)
{
   gStyle->SetOptStat(0);
   gStyle->SetEndErrorSize(0);

   const double xmin = 19.0;
   const double xmax = 70.0;

   TCanvas* c = new TCanvas("c_pp_cross_section_unsub", "", 700, 600);
   c->cd();
   c->SetTicks(1, 1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.05);
   c->SetTopMargin(0.06);
   c->SetBottomMargin(0.12);
   c->SetLogy();

   hxs->SetTitle("");
   hxs->SetMarkerColor(kBlack);
   hxs->SetLineColor(kBlack);
   hxs->SetLineWidth(2);
   hxs->SetMarkerStyle(kFullCircle);
   hxs->SetMarkerSize(1.3);
   hxs->GetXaxis()->CenterTitle();
   hxs->GetYaxis()->CenterTitle();
   hxs->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
   hxs->GetYaxis()->SetTitle("#frac{d#sigma}{dp_{T}d#eta} [pb/GeV]");
   hxs->GetXaxis()->SetTitleSize(0.045);
   hxs->GetYaxis()->SetTitleSize(0.045);
   hxs->GetXaxis()->SetLabelSize(0.040);
   hxs->GetYaxis()->SetLabelSize(0.040);
   hxs->GetYaxis()->SetTitleOffset(1.55);
   hxs->GetXaxis()->SetRangeUser(xmin, xmax);
   hxs->SetMinimum(1e-4);
   hxs->SetMaximum(std::max(1e-1, hxs->GetMaximum() * 120.0));
   hxs->Draw("PE");

   TLegend* leg = new TLegend(0.42, 0.80, 0.58, 0.88);
   SetLegendStyle(leg);
   leg->SetTextSize(0.030);
   leg->AddEntry(hxs, "Data", "pel");
   leg->Draw();

   const double xpos = 0.68, ypos = 0.88, ydiff = 0.05;
   drawText("#bf{#it{sPHENIX}} Internal",         xpos, ypos,             1, 22);
   drawText("p+p #sqrt{s} = 200 GeV (unsub)",             xpos, ypos -     ydiff, 1, 21);
   drawText("|#eta^{jet}| < 0.7",                 xpos, ypos - 2 * ydiff, 1, 18);
   drawText("anti-k_{t} #it{R}=0.4",              xpos, ypos - 3 * ydiff, 1, 18);

   c->SaveAs(kOutputPlot);
   delete leg;
   delete c;
}
}  // namespace

void get_final_spectra_unsub(int force_iter = -1)
{
   TFile* funfold = TFile::Open(kUnfoldFile, "READ");
   TFile* fdata   = TFile::Open(kDataFile, "READ");
   if (!funfold || funfold->IsZombie() || !fdata || fdata->IsZombie()) {
      std::cerr << "Failed to open pp final-spectra inputs" << std::endl;
      return;
   }

   RooUnfoldResponse* response  = static_cast<RooUnfoldResponse*>(funfold->Get("response"));
   TH1D* hdata                  = static_cast<TH1D*>(fdata->Get(PPUnfoldingUnsub::data_hist_name()));
   TH1D* hpurity                = static_cast<TH1D*>(funfold->Get("h_purity"));
   TH1D* hefficiency            = static_cast<TH1D*>(funfold->Get("h_efficiency"));
   if (!response || !hdata || !hpurity || !hefficiency) {
      std::cerr << "Missing required final-spectra inputs" << std::endl;
      funfold->Close();
      fdata->Close();
      return;
   }

   const int iter = (force_iter > 0) ? force_iter : load_best_iter(3);
   std::cout << "Final-spectra iteration: " << iter << std::endl;

   TH1D* hpurity_corrected = static_cast<TH1D*>(hdata->Clone("h_purity_corrected_pp_unsub"));
   hpurity_corrected->SetDirectory(nullptr);
   hpurity_corrected->Multiply(hpurity);

   RooUnfoldBayes unfold(response, hpurity_corrected, iter);
   TH1D* htmp = static_cast<TH1D*>(unfold.Hunfold());
   TH1D* hunfolded = static_cast<TH1D*>(htmp->Clone("h_final_unfolded_pp_unsub"));
   hunfolded->SetDirectory(nullptr);
   hunfolded->Divide(hefficiency);

   // Global corrections.
   TH1D* hxs = static_cast<TH1D*>(hunfolded->Clone("h_cross_section_pp_unsub"));
   hxs->SetDirectory(nullptr);
   hxs->Scale(1.0 / kJetEtaAcceptance);   // /= 2*0.7
   TH1ScaleByWidth(hxs);                  // -> dN/dpT
   hxs->Scale(1.0 / kPpTotalLumiPbInv);   // -> dsigma/(dpT deta) [pb/GeV]

   TFile* fout = TFile::Open(kOutputRoot, "RECREATE");
   if (fout && !fout->IsZombie()) {
      hpurity_corrected->Write("h_purity_corrected_pp_unsub");
      hunfolded        ->Write("h_final_unfolded_pp_unsub");
      hxs              ->Write("h_cross_section_pp_unsub");
      TParameter<int>("selected_iter", iter).Write();
      TParameter<int>("forced_iter", force_iter).Write();
      fout->Close();
   }

   draw_cross_section(hxs);

   delete hpurity_corrected;
   delete hunfolded;
   delete hxs;
   funfold->Close();
   fdata->Close();
}
