#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "TBox.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"
#include "../../Headers/analysiscuts.h"

namespace
{
  // Local copy of pp total luminosity; ppAnalysis/Headers/basicplotutils.h cannot
  // be included alongside ../../Headers/basicplotutils.h (file-scope symbol collisions).
  constexpr double kPpTotalLumiPbInv = 21.27728;

  TGraphAsymmErrors* make_syst_graph(TGraphAsymmErrors* gnom, TH1D* h_up, TH1D* h_dn,
                                     const char* name)
  {
    if (!h_up || !h_dn) return nullptr;
    int n = gnom->GetN();
    TGraphAsymmErrors* gsys = new TGraphAsymmErrors(n);
    gsys->SetName(name);
    for (int i = 0; i < n; ++i) {
      double x, y;
      gnom->GetPoint(i, x, y);
      int bin = h_up->FindBin(x);
      double half_bw = 0.5 * h_up->GetBinWidth(bin);
      double exl = (gnom->GetErrorXlow(i)  > 0) ? gnom->GetErrorXlow(i)  : half_bw;
      double exh = (gnom->GetErrorXhigh(i) > 0) ? gnom->GetErrorXhigh(i) : half_bw;
      gsys->SetPoint(i, x, y);
      gsys->SetPointError(i, exl, exh,
                          TMath::Abs(y * h_dn->GetBinContent(bin)),
                          TMath::Abs(y * h_up->GetBinContent(bin)));
    }
    return gsys;
  }

  std::vector<std::pair<double, double>> read_ptbins(const char* path)
  {
    std::vector<std::pair<double, double>> bins;
    std::ifstream in(path);
    if (!in) { std::cerr << "read_ptbins: cannot open " << path << "\n"; return bins; }
    std::string line;
    std::getline(in, line);  // header
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream iss(line);
      double lo, hi;
      if (iss >> lo >> hi) bins.emplace_back(lo, hi);
    }
    return bins;
  }

  // Close a band polygon from upper/lower curves (both left-to-right).
  TGraph* make_band_smooth(const std::vector<double>& xUp, const std::vector<double>& yUp,
                           const std::vector<double>& xDn, const std::vector<double>& yDn,
                           const char* name)
  {
    std::vector<double> px, py;
    px.reserve(xUp.size() + xDn.size() + 1);
    py.reserve(xUp.size() + xDn.size() + 1);
    for (size_t i = 0; i < xUp.size(); ++i) { px.push_back(xUp[i]); py.push_back(yUp[i]); }
    for (int i = static_cast<int>(xDn.size()) - 1; i >= 0; --i) { px.push_back(xDn[i]); py.push_back(yDn[i]); }
    px.push_back(px.front()); py.push_back(py.front());
    TGraph* g = new TGraph(static_cast<int>(px.size()), px.data(), py.data());
    g->SetName(name);
    return g;
  }

  // The first two columns of the RAA txt files are bin indices (0,1,2,...) —
  // physical pT edges come from `bins` (ptbins_200GeV.txt). Errors are
  // pdf and scale envelopes combined in quadrature around R_AA_central.
  // Returns a closed polygon TGraph for "F same"/"L same" drawing.
  TGraph* read_raa_band(const char* path,
                        const std::vector<std::pair<double, double>>& bins,
                        const char* name)
  {
    std::ifstream in(path);
    if (!in) { std::cerr << "read_raa_band: cannot open " << path << "\n"; return nullptr; }
    std::vector<double> xUp, yUp, xDn, yDn;
    std::string line;
    std::getline(in, line);  // header
    int ipt = 0;
    int nbins = static_cast<int>(bins.size());
    while (std::getline(in, line) && ipt < nbins) {
      if (line.empty() || line[0] == '#') { continue; }
      std::istringstream iss(line);
      double idx_lo, idx_hi, central, smin, smax, pmin, pmax;
      if (!(iss >> idx_lo >> idx_hi >> central >> smin >> smax >> pmin >> pmax)) continue;
      double xc = 0.5 * (bins[ipt].first + bins[ipt].second);
      double dp_up = pmax - central, ds_up = smax - central;
      double dp_dn = central - pmin, ds_dn = central - smin;
      double ey_up = std::sqrt(dp_up * dp_up + ds_up * ds_up);
      double ey_dn = std::sqrt(dp_dn * dp_dn + ds_dn * ds_dn);
      // Rescale 90% CL → 1σ (68% CL) under Gaussian assumption: divide by 1.645.
      constexpr double k90to68 = 1.6449;
      ey_up /= k90to68;
      ey_dn /= k90to68;
      double yU = central + ey_up;
      double yD = central - ey_dn;
      // Extend first/last point to the outer bin edge so band spans the
      // full pT range (e.g. 10..50) instead of only between bin centers.
      if (ipt == 0) {
        xUp.push_back(bins[ipt].first);  yUp.push_back(yU);
        xDn.push_back(bins[ipt].first);  yDn.push_back(yD);
      }
      xUp.push_back(xc); yUp.push_back(yU);
      xDn.push_back(xc); yDn.push_back(yD);
      if (ipt == nbins - 1) {
        xUp.push_back(bins[ipt].second); yUp.push_back(yU);
        xDn.push_back(bins[ipt].second); yDn.push_back(yD);
      }
      ++ipt;
    }
    return make_band_smooth(xUp, yUp, xDn, yDn, name);
  }
}

void draw_raa_with_cnm()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  constexpr double xrangemin = 19.0;
  constexpr double xrangemax = 60.0;

  // ---- inclusive data ----
  const std::string fin_name = "../final_spectra_OO_dijet0_ptrecoweight0";
  TFile* fin = TFile::Open(Form("%s.root", fin_name.c_str()), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "draw_raa_with_cnm: failed to open " << fin_name << ".root" << std::endl;
    return;
  }
  TGraphAsymmErrors* graa_in = dynamic_cast<TGraphAsymmErrors*>(fin->Get("graa"));
  if (!graa_in) {
    std::cerr << "draw_raa_with_cnm: graa not found" << std::endl;
    fin->Close();
    return;
  }
  TGraphAsymmErrors* graa = static_cast<TGraphAsymmErrors*>(graa_in->Clone("graa_draw"));

  TH1D* h_sys_raa_incl_up = nullptr;
  TH1D* h_sys_raa_incl_dn = nullptr;
  {
    TFile* fsys = TFile::Open("../../Systematics/systematics_combined_dijet0_ptrecoweight0.root", "READ");
    if (fsys && !fsys->IsZombie()) {
      h_sys_raa_incl_up = static_cast<TH1D*>(fsys->Get("h_sys_total_up_raa_incl"));
      h_sys_raa_incl_dn = static_cast<TH1D*>(fsys->Get("h_sys_total_down_raa_incl"));
      if (h_sys_raa_incl_up) h_sys_raa_incl_up->SetDirectory(nullptr);
      if (h_sys_raa_incl_dn) h_sys_raa_incl_dn->SetDirectory(nullptr);
      fsys->Close();
    } else {
      std::cerr << "draw_raa_with_cnm: could not open systematics file — syst band skipped\n";
    }
  }

  // ---- build theory bands from RAA txt files (pdf+scale in quadrature, 90% CL) ----
  auto ptbins = read_ptbins("ptbins_200GeV.txt");
  TGraph* g_nnnpdf = read_raa_band(
      "RAA_200GeV_nNNPDF30_nlo_as_0118_A16_Z8_nNNPDF30_nlo_as_0118_p_90.0_LO_median.txt",
      ptbins, "g_nnnpdf");
  TGraph* g_epps   = read_raa_band(
      "RAA_200GeV_EPPS21nlo_CT18Anlo_O16_CT18ANLO_90.0.txt",
      ptbins, "g_epps");
  TGraph* g_tuju   = read_raa_band(
      "RAA_200GeV_TUJU21_nlo_16_8_TUJU21_nlo_1_1_90.0.txt",
      ptbins, "g_tuju");

  g_nnnpdf->SetFillColorAlpha(kCyan + 1,   0.35);
  g_nnnpdf->SetLineColor(kCyan + 2);   g_nnnpdf->SetLineWidth(2);
  g_epps  ->SetFillColorAlpha(kViolet - 4, 0.35);
  g_epps  ->SetLineColor(kViolet + 2); g_epps  ->SetLineWidth(2);
  g_tuju  ->SetFillColorAlpha(kOrange - 3, 0.35);
  g_tuju  ->SetLineColor(kOrange + 1); g_tuju  ->SetLineWidth(2);

  // ---- canvas ----
  graa->SetMarkerColor(kBlack);
  graa->SetTitle("");
  graa->SetLineColor(kBlack);
  graa->SetLineWidth(2);
  graa->SetMarkerStyle(kFullCircle);
  graa->SetMarkerSize(1.25);
  for (int ip = graa->GetN() - 1; ip >= 0; --ip) {
    double x, y;
    graa->GetPoint(ip, x, y);
    if (x > 60.0) graa->RemovePoint(ip);
  }

  TCanvas* c = new TCanvas("c_raa_incl_cnm", "", 700, 600);
  c->cd();
  c->SetTicks(1, 1);
  c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
  c->SetTopMargin(0.07);  c->SetBottomMargin(0.11);

  TH1D* hframe_raa = new TH1D("hframe_raa_cnm", ";p_{T} [GeV];R_{AA}", 100, xrangemin, xrangemax);
  hframe_raa->GetXaxis()->CenterTitle();
  hframe_raa->GetYaxis()->CenterTitle();
  hframe_raa->GetYaxis()->SetRangeUser(0.0, 1.6);
  hframe_raa->GetXaxis()->SetTitleSize(0.045);
  hframe_raa->GetXaxis()->SetTitleOffset(1.1);
  hframe_raa->GetYaxis()->SetTitleSize(0.046);
  hframe_raa->GetYaxis()->SetLabelSize(0.043);
  hframe_raa->GetXaxis()->SetLabelSize(0.043);
  hframe_raa->Draw();

  TGraphAsymmErrors* graa_sys = make_syst_graph(graa, h_sys_raa_incl_up, h_sys_raa_incl_dn, "graa_sys");
  if (graa_sys) {
    graa_sys->SetFillColorAlpha(kCyan-1, 0.15);
    graa_sys->SetLineColor(kBlack);
    graa_sys->SetMarkerColor(kBlack);
    graa_sys->SetMarkerStyle(kFullCircle);
    graa_sys->SetLineWidth(1);
    graa_sys->Draw("5 same");
  }

  // Theory bands underneath the data points (fill + outline).
  // Draw order: nNNPDF first (back), EPPS21 middle, TUJU21 last (front).
  g_nnnpdf->Draw("F same"); g_nnnpdf->Draw("L same");
  g_epps  ->Draw("F same"); g_epps  ->Draw("L same");
  g_tuju  ->Draw("F same"); g_tuju  ->Draw("L same");

  graa->Draw("PE same");

  dashedLine(xrangemin, 1.0, xrangemax, 1.0, kBlack);

  const double boxdiff_raa = 1.6;
  TBox* glbraapp = new TBox(xrangemax - boxdiff_raa, 1.0 - pplumiuncup, xrangemax, 1.0 + pplumiuncdown);
  glbraapp->SetLineColor(kBlack);
  glbraapp->SetFillColorAlpha(kGray, 0.5);
  glbraapp->Draw("L same");
  TBox* glbraaoo = new TBox(xrangemax - 2*boxdiff_raa, 1.0 - oo_inclusive_cross_section_unc, xrangemax - boxdiff_raa, 1.0 + oo_inclusive_cross_section_unc);
  glbraaoo->SetLineColor(kBlack);
  glbraaoo->SetFillColorAlpha(kCyan-2, 0.5);
  glbraaoo->Draw("L same");

  TLegend* leg_raa = new TLegend(0.5353, 0.769, 0.7623, 0.821);
  SetLegendStyle(leg_raa);
  leg_raa->SetTextSize(0.0315);
  leg_raa->AddEntry(graa_sys, "#kern[-0.1]{} Data Cent. 0-100%", "PF");
  leg_raa->Draw("same");

  TLegend* leg_th = new TLegend(0.28, 0.18, 0.62, 0.40);
  SetLegendStyle(leg_th);
  leg_th->SetHeader("MadGraph5_aMC@NLO + Pythia8");
  leg_th->SetTextSize(0.030);
  leg_th->AddEntry(g_nnnpdf, "nNNPDF3.0 (68% CL) NLO",  "f");
  leg_th->AddEntry(g_epps,   "EPPS21 (68% CL) NLO",     "f");
  leg_th->AddEntry(g_tuju,   "TUJU21 (68% CL) NLO",     "f");
  leg_th->Draw("same");

  const double sphenixposx   = 0.17;
  const double sphenixposy   = 0.8735;
  const double sphenix_ydiff = 0.042;
  drawText("#bf{#it{sPHENIX}} Preliminary", sphenixposx, sphenixposy, 1, 22);
  drawText(Form("O+O %.1f nb^{-1}, #kern[-0.34]{#it{p}+#it{p}} %.1f pb^{-1} (200 GeV)",
                kOOTotalLumiPbInv*1000., kPpTotalLumiPbInv),
           sphenixposx, sphenixposy + 0.07, 1, 21);
  drawText("|#eta| < 0.7",                          sphenixposx, sphenixposy - 1 * sphenix_ydiff,         1, 19);
  drawText("anti-k_{t} #kern[-0.86]{#it{R}}=0.4",   sphenixposx, sphenixposy - 2 * sphenix_ydiff - 0.005, 1, 19);

  double xboxtxt = 41.221;
  double xboxdiff = 0.8;
  TBox* glbcenttxtincl = new TBox(xboxtxt - xboxdiff, 1.413, xboxtxt, 1.473);
  glbcenttxtincl->SetLineColor(kBlack);
  glbcenttxtincl->SetFillColorAlpha(kGray, 0.8);
  TBox* glbcenttxtinclpp = new TBox(xboxtxt - 2*xboxdiff, 1.413, xboxtxt - xboxdiff, 1.473);
  glbcenttxtinclpp->SetLineColor(kBlack);
  glbcenttxtinclpp->SetFillColorAlpha(kCyan-2, 0.5);
  glbcenttxtincl->Draw("L same");
  glbcenttxtinclpp->Draw("L same");
  drawText("#LTT_{AA}#GT and lumi. unc.", 0.586, sphenixposy - 0.033, 1, 18);

  c->SaveAs("c_raa_incl_dijet0_ptrecoweight0_with_cnm.pdf");

  fin->Close();
}
