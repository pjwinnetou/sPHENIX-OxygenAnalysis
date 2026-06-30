// Twin of compare_mbdeff_dijet.cc for the t_jet ±3 ns variant. Overlays dijet0
// vs dijet1 for both E- and pT-binned heffall histograms. Outputs land in the
// existing plots_mbdeff_dijet_compare/ directory with file names tagged _tjet3ns.

#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

#include "../Headers/basicplotutils.h"

namespace {
struct Cfg {
  std::string heff_prefix;
  std::string xtitle;
  double xmin, xmax;
  std::string out_tag;  // "" for E-binned, "_pt" for pT-binned
};

void run_one(TFile* f0, TFile* f1, TFile* fout, const char* plot_dir,
             const std::vector<std::string>& names,
             const std::vector<std::string>& labels,
             const Cfg& cfg, const std::string& multipdf)
{
  for (size_t i = 0; i < names.size(); ++i) {
    TH1D* h0 = static_cast<TH1D*>(f0->Get(names[i].c_str()));
    TH1D* h1 = static_cast<TH1D*>(f1->Get(names[i].c_str()));
    if (!h0 || !h1) { std::cerr << "Missing " << names[i] << std::endl; continue; }

    h0 = static_cast<TH1D*>(h0->Clone(Form("%s_dijet0_tjet3ns", names[i].c_str())));
    h1 = static_cast<TH1D*>(h1->Clone(Form("%s_dijet1_tjet3ns", names[i].c_str())));
    h0->SetDirectory(nullptr); h1->SetDirectory(nullptr);

    h0->SetMarkerStyle(kFullCircle); h0->SetMarkerSize(1.0);
    h0->SetMarkerColor(kBlue + 1); h0->SetLineColor(kBlue + 1); h0->SetLineWidth(2);
    h1->SetMarkerStyle(kFullSquare); h1->SetMarkerSize(1.0);
    h1->SetMarkerColor(kRed + 1); h1->SetLineColor(kRed + 1); h1->SetLineWidth(2);

    TCanvas* c = new TCanvas(Form("c_mbdeff_compare_%s_tjet3ns", names[i].c_str()), "", 800, 700);
    SetBasicCanvas(c);
    c->SetLeftMargin(0.14); c->SetBottomMargin(0.13);
    c->SetTopMargin(0.08);  c->SetRightMargin(0.04);
    c->SetTicks(1, 1);

    TH1D* frame = static_cast<TH1D*>(h0->Clone(Form("hframe_%s_tjet3ns", names[i].c_str())));
    frame->SetDirectory(nullptr); frame->Reset(); frame->SetTitle("");
    frame->GetXaxis()->SetTitle(cfg.xtitle.c_str());
    frame->GetYaxis()->SetTitle("MBD efficiency");
    frame->GetXaxis()->SetRangeUser(cfg.xmin, cfg.xmax);
    frame->GetYaxis()->SetRangeUser(0.0, 1.35);
    frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleSize(0.045); frame->GetYaxis()->SetTitleSize(0.045);
    frame->GetXaxis()->SetLabelSize(0.040); frame->GetYaxis()->SetLabelSize(0.040);
    frame->GetYaxis()->SetTitleOffset(1.45);
    frame->GetXaxis()->SetNdivisions(505); frame->GetYaxis()->SetNdivisions(505);
    frame->Draw();

    h0->Draw("e p same");
    h1->Draw("e p same");

    TLine* lunity = new TLine(cfg.xmin, 1.0, cfg.xmax, 1.0);
    lunity->SetLineStyle(2); lunity->SetLineColor(kGray + 1); lunity->Draw();

    TLegend* leg = new TLegend(0.40, 0.20, 0.85, 0.36);
    SetLegendStyle(leg); leg->SetTextSize(0.032);
    leg->AddEntry(h0, "No dijet cut (dijet0)", "lep");
    leg->AddEntry(h1, "Dijet cut (dijet1)",    "lep");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal",             0.58, 0.84, 1, 24);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV",      0.58, 0.78, 1, 22);
    drawText(labels[i].c_str(),                       0.58, 0.72, 1, 20);
    drawText("|t_{jet} - shift| < 3 ns",              0.58, 0.66, 1, 18);

    // file stem: insert "_tjet3ns" right after the heffall(_pt) prefix
    std::string stem;
    auto inject = [&](const std::string& pref) {
      return pref + "tjet3ns_" + names[i].substr(pref.size());
    };
    if (names[i].rfind("heffall_pt_", 0) == 0)     stem = inject("heffall_pt_");
    else if (names[i].rfind("heffall_", 0) == 0)   stem = inject("heffall_");
    else                                            stem = names[i] + "_tjet3ns";

    const std::string out_pdf = std::string(plot_dir) + "/c_mbdeff_compare_" + stem + ".pdf";
    c->SaveAs(out_pdf.c_str());

    if (i == 0) c->SaveAs((multipdf + "(").c_str());
    else if (i + 1 == names.size()) c->SaveAs((multipdf + ")").c_str());
    else c->SaveAs(multipdf.c_str());

    fout->cd();
    h0->Write();
    h1->Write();

    delete frame; delete leg; delete c;
  }
}
}  // namespace

void compare_mbdeff_dijet_tjet3ns()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  TFile* f0 = TFile::Open("mbdeff_tjet3ns_dijet0.root", "READ");
  TFile* f1 = TFile::Open("mbdeff_tjet3ns_dijet1.root", "READ");
  if (!f0 || f0->IsZombie() || !f1 || f1->IsZombie()) {
    std::cerr << "compare_mbdeff_dijet_tjet3ns: cannot open mbdeff_tjet3ns_dijet{0,1}.root" << std::endl;
    return;
  }

  const char* plot_dir = "plots_mbdeff_dijet_compare";
  gSystem->mkdir(plot_dir, true);

  TFile* fout = TFile::Open("compare_mbdeff_dijet0_vs_dijet1_tjet3ns.root", "RECREATE");

  const std::vector<std::string> labels = {"0-20%", "20-40%", "40-60%", "60-80%", "0-100%"};

  // E-binned
  {
    Cfg cfg{"heffall_", "jet energy [GeV]", 10.0, 75.0, ""};
    std::vector<std::string> names = {"heffall_cent0","heffall_cent1","heffall_cent2",
                                      "heffall_cent3","heffall_all"};
    run_one(f0, f1, fout, plot_dir, names, labels, cfg,
            "compare_mbdeff_dijet0_vs_dijet1_tjet3ns.pdf");
  }
  // pT-binned
  {
    Cfg cfg{"heffall_pt_", "jet p_{T}^{calib} [GeV]", 8.0, 65.0, "_pt"};
    std::vector<std::string> names = {"heffall_pt_cent0","heffall_pt_cent1","heffall_pt_cent2",
                                      "heffall_pt_cent3","heffall_pt_all"};
    run_one(f0, f1, fout, plot_dir, names, labels, cfg,
            "compare_mbdeff_dijet0_vs_dijet1_tjet3ns_pt.pdf");
  }

  fout->Close(); f0->Close(); f1->Close();
  std::cout << "compare_mbdeff_dijet_tjet3ns: wrote tjet3ns compare PDFs (E+pT) "
            << "in " << plot_dir << "/ and compare_mbdeff_dijet0_vs_dijet1_tjet3ns{,_pt}.pdf" << std::endl;
}
