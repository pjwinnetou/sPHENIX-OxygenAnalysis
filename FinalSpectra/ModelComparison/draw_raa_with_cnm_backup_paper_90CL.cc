#include <iostream>
#include <string>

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

  // Close a band polygon from upper/lower digitized curves (both left-to-right).
  TGraph* make_band_smooth(int nUp, const double* xUp, const double* yUp,
                           int nDn, const double* xDn, const double* yDn)
  {
    const int kMax = 256;
    double px[kMax], py[kMax];
    int k = 0;
    for (int i = 0; i < nUp; ++i) { px[k] = xUp[i]; py[k++] = yUp[i]; }
    for (int i = nDn - 1; i >= 0; --i) { px[k] = xDn[i]; py[k++] = yDn[i]; }
    px[k] = px[0]; py[k++] = py[0];
    return new TGraph(k, px, py);
  }
}

void draw_raa_with_cnm()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  constexpr double xrangemin = 19.0;
  constexpr double xrangemax = 60.0;

  // -----------------------------------------------------------------------
  // CNM nPDF band points (digitized; lifted verbatim from
  // figure_oo_200gev_cnm.C). Variable->label mapping kept consistent with
  // the original file's legend:
  //   gP  (epps21_* arrays) -> nNNPDF3.0
  //   gT  (tuju21_* arrays) -> EPPS21
  //   gE  (ennpdf_* arrays) -> TUJU21
  // -----------------------------------------------------------------------
  const int nEP_up = 27;
  double epps21_xup[nEP_up] = {
      10.0,
      10.443222260289643, 11.527506469684992, 12.724368216687157, 13.417024054585873,
      14.738874720423054, 15.503792074741082, 16.269161898584457, 17.154779932806026,
      17.915117966465004, 18.935902323308312, 19.918636798057538, 20.901952587113236,
      22.961221455691394, 25.223370330595344, 26.596414116616554, 29.357829236817867,
      31.03060710475698,  32.79869807547679,  34.335034519118665, 36.03003914733267,
      37.89992424665874,  41.73427113403151,  43.79455107019793,  45.95654006465218,
      48.45820185432453,
      50.0};
  double epps21_yup[nEP_up] = {
      1.1523,
      1.1659050966608087, 1.199121265377856,  1.2323374340949034, 1.2372583479789105,
      1.2298769771529,    1.2212653778558877, 1.213884007029877,  1.213884007029877,
      1.2163444639718806, 1.218804920913884,  1.218804920913884,  1.2384885764499123,
      1.2507908611599299, 1.259402460456942,  1.2606326889279438, 1.2409490333919158,
      1.2409490333919158, 1.2458699472759227, 1.2458699472759227, 1.239718804920914,
      1.2360281195079088, 1.1363796133567663, 1.1363796133567663, 1.1216168717047452,
      1.1216168717047452,
      1.1216};
  const int nEP_dn = 30;
  double epps21_xdn[nEP_dn] = {
      10.0,
      10.418091292704522, 10.985204066460161, 11.555313616242614, 12.038431216984717,
      12.755062484591935, 13.417024054585873, 14.011696427369278, 14.738874720423054,
      15.503792074741082, 16.269161898584457, 17.113498017351585, 18.088606922561237,
      18.890334247132092, 19.918636798057538, 20.751417658838722, 21.88102899523648,
      23.07213115564909,  25.284215228605557, 26.660571129860738, 29.570796793594777,
      31.255709326283515, 32.64103193973866,  34.16998308321691,  37.808720426230344,
      41.63384019529277,  43.584026932388134, 45.84594849723139,  48.45820185432453,
      50.0};
  double epps21_ydn[nEP_dn] = {
      0.9764,
      0.9764499121265379, 0.9764499121265379, 0.9702987697715291, 0.9641476274165203,
      0.9629173989455186, 0.9506151142355009, 0.9493848857644992, 0.9481546572934975,
      0.9395430579964852, 0.9321616871704745, 0.9309314586994728, 0.9137082601054483,
      0.9124780316344465, 0.9161687170474517, 0.9014059753954307, 0.8977152899824254,
      0.8891036906854131, 0.8780316344463973, 0.8780316344463973, 0.8595782073813709,
      0.8608084358523727, 0.8374340949033393, 0.8325131810193321, 0.8202108963093147,
      0.788224956063269,  0.7869947275922672, 0.7463971880492092, 0.7427065026362039,
      0.7405};

  const int nTU_up = 28;
  double tuju21_xup[nTU_up] = {
      10.0,
      10.468413849874905, 11.527506469684992, 12.693747812637092, 13.384736817160436,
      14.457507595402895, 15.578680117197116, 16.50605753696282,  17.446555130025114,
      18.709155874310227, 19.444464617528126, 20.901952587113236, 21.88102899523648,
      23.01660950095856,  24.21112430475486,  25.406345696711625, 26.789349816587833,
      27.976713434327635, 29.42864745430045,  31.33110569168865,  33.11631875210763,
      35.34222079474152,  37.71773608214722,  41.4337027787275,   43.689162195392974,
      46.513512401507136, 48.809727328891135,
      50.0};
  double tuju21_yup[nTU_up] = {
      1.1417,
      1.1302284710017576, 1.1043936731107207, 1.11792618629174,   1.11792618629174,
      1.1043936731107207, 1.0871704745166961, 1.0859402460456944, 1.0859402460456944,
      1.0785588752196837, 1.0797891036906855, 1.0502636203866433, 1.0490333919156416,
      1.0478031634446399, 1.0342706502636205, 1.036731107205624,  1.0355008787346223,
      1.0342706502636205, 1.0305799648506153, 1.0293497363796134, 0.9936731107205625,
      0.9949033391915643, 0.9702987697715291, 0.9998242530755712, 0.9998242530755712,
      1.071177504393673,  1.0699472759226714,
      1.0693};
  const int nTU_dn = 29;
  double tuju21_xdn[nTU_dn] = {
      10.0,
      10.418091292704522, 11.444485883337093, 12.067470838177295, 12.847590255360275,
      13.777365612030625, 14.597513254599502, 15.429264025484782, 16.46633673177639,
      17.404571075629196, 18.7542869042285,   19.397672717687858, 20.651663826359517,
      21.619016362282256, 22.360679774997884, 23.69178031483462,  24.80153611760084,
      27.24499354135273,  28.79738427979886,  30.732990618496657, 33.35655114249285,
      35.0032513529237,   37.446094632759205, 39.20012156773028,  41.03630955364074,
      43.479144670882334, 46.067398405805115, 49.63990223485784,
      50.0};
  double tuju21_ydn[nTU_dn] = {
      0.9637,
      0.9592267135325132, 0.9481546572934975, 0.9469244288224956, 0.9469244288224956,
      0.9456942003514939, 0.9321616871704745, 0.9223198594024605, 0.9223198594024605,
      0.9186291739894552, 0.9124780316344465, 0.9137082601054483, 0.8866432337434096,
      0.8854130052724078, 0.8718804920913885, 0.869420035149385,  0.8632688927943761,
      0.8657293497363797, 0.8780316344463973, 0.8768014059753956, 0.8571177504393674,
      0.8558875219683657, 0.8349736379613357, 0.8362038664323375, 0.8718804920913885,
      0.8718804920913885, 0.9137082601054483, 0.91493848857645,
      0.9151};

  const int nEN_up = 29;
  double ennpdf_xup[nEN_up] = {
      10.0,
      10.443222260289643, 11.555313616242614, 12.511566605237645, 13.514353826793236,
      14.457507595402895, 15.541190988335716, 16.625795775008623, 17.65799943299415,
      18.529715194551326, 19.58551864740976,  20.60196687638915,  21.723442802432587,
      22.46868867554706,  23.57789190858141,  24.741852756977302, 26.08868495019189,
      27.24499354135273,  29.216703650711466, 31.180494397562175, 33.11631875210763,
      35.25717192926289,  37.26608806586302,  39.01168324393382,  41.03630955364074,
      43.900194168576334, 46.513512401507136, 48.92746825099267,
      50.0};
  double ennpdf_yup[nEN_up] = {
      1.1012,
      1.0982425307557118, 1.0908611599297013, 1.0785588752196837, 1.0699472759226714,
      1.0699472759226714, 1.0453427065026364, 1.0391915641476275, 1.036731107205624,
      1.0084358523725836, 1.0084358523725836, 0.9985940246045695, 0.9973637961335677,
      0.9862917398945519, 0.9887521968365554, 0.960456942003515,  0.960456942003515,
      0.9592267135325132, 0.9284710017574693, 0.9272407732864676, 0.9247803163444641,
      0.9210896309314588, 0.9173989455184535, 0.9161687170474517, 0.9370826010544817,
      0.9370826010544817, 1.0182776801405975, 1.0195079086115995,
      1.0201};
  const int nEN_dn = 30;
  double ennpdf_xdn[nEN_dn] = {
      10.0,
      10.34306066487353,  10.544353814746058, 11.253088951347065, 12.33200007025956,
      12.878581764762815, 13.449389176673131, 14.457507595402895, 15.39213445719424,
      16.46633673177639,  17.573115925451884, 18.48512458254391,  19.4913693908003,
      20.8014751204099,   21.566991538345608, 22.092923602115476, 23.63476751281949,
      24.682313020664708, 26.214701252316768, 27.708387032548657, 28.658952800344597,
      30.58525451447986,  31.558387789981854, 32.32796976854038,  33.59852622661834,
      35.598600323112315, 37.62697068625319,  42.64912187969662,  48.10920805051359,
      50.0};
  double ennpdf_ydn[nEN_dn] = {
      1.0072,
      1.0072056239015819, 1.0072056239015819, 0.996133567662566,  0.9887521968365554,
      0.9887521968365554, 0.9838312829525484, 0.9789103690685415, 0.9629173989455186,
      0.9370826010544817, 0.9370826010544817, 0.9087873462214413, 0.9087873462214413,
      0.8891036906854131, 0.8878734622144113, 0.864499121265378,  0.8583479789103692,
      0.8325131810193321, 0.8300527240773288, 0.8300527240773288, 0.7783831282952549,
      0.7796133567662566, 0.7771528998242532, 0.747627416520211,  0.7439367311072057,
      0.7439367311072057, 0.6971880492091389, 0.6553602811950792, 0.6110720562390158,
      0.5957};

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

  // ---- build theory bands (colors mirror figure_oo_200gev_cnm.C) ----
  // Variable->label mapping kept from figure_oo_200gev_cnm.C:
  //   epps21_*=nNNPDF, tuju21_*=EPPS21, ennpdf_*=TUJU21.
  TGraph* g_nnnpdf = make_band_smooth(nEP_up, epps21_xup, epps21_yup, nEP_dn, epps21_xdn, epps21_ydn);
  TGraph* g_epps   = make_band_smooth(nTU_up, tuju21_xup, tuju21_yup, nTU_dn, tuju21_xdn, tuju21_ydn);
  TGraph* g_tuju   = make_band_smooth(nEN_up, ennpdf_xup, ennpdf_yup, nEN_dn, ennpdf_xdn, ennpdf_ydn);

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

  TLegend* leg_raa = new TLegend(0.321, 0.769, 0.548, 0.821);
  SetLegendStyle(leg_raa);
  leg_raa->SetTextSize(0.0315);
  leg_raa->AddEntry(graa_sys, "#kern[-0.1]{} Data 0-100%", "PF");
  leg_raa->Draw("same");

  TLegend* leg_th = new TLegend(0.28, 0.18, 0.62, 0.40);
  SetLegendStyle(leg_th);
  leg_th->SetHeader("MadGraph5_aMC@NLO + Pythia8");
  leg_th->SetTextSize(0.030);
  leg_th->AddEntry(g_nnnpdf, "nNNPDF3.0 (90% CL) NLO",  "f");
  leg_th->AddEntry(g_epps,   "EPPS21 (90% CL) NLO",     "f");
  leg_th->AddEntry(g_tuju,   "TUJU21 (90% CL) NLO",     "f");
  leg_th->Draw("same");

  const double sphenixposx   = 0.65;
  const double sphenixposy   = 0.875;
  const double sphenix_ydiff = 0.042;
  drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 22);
  drawText(Form("O+O %.1f nb^{-1}, #kern[-0.34]{#it{pp}} %.1f pb^{-1}, #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",
                kOOTotalLumiPbInv*1000., kPpTotalLumiPbInv),
           sphenixposx - 0.3, sphenixposy + 0.07, 1, 21);
  drawText("|#eta| < 0.7",                          sphenixposx, sphenixposy - 1 * sphenix_ydiff,         1, 19);
  drawText("anti-k_{t} #kern[-0.61]{#it{R}}=0.4",   sphenixposx, sphenixposy - 2 * sphenix_ydiff - 0.005, 1, 19);

  double xboxtxt = 30.5;
  double xboxdiff = 0.8;
  TBox* glbcenttxtincl = new TBox(xboxtxt - xboxdiff, 1.413, xboxtxt, 1.473);
  glbcenttxtincl->SetLineColor(kBlack);
  glbcenttxtincl->SetFillColorAlpha(kGray, 0.8);
  TBox* glbcenttxtinclpp = new TBox(xboxtxt - 2*xboxdiff, 1.413, xboxtxt - xboxdiff, 1.473);
  glbcenttxtinclpp->SetLineColor(kBlack);
  glbcenttxtinclpp->SetFillColorAlpha(kCyan-2, 0.5);
  glbcenttxtincl->Draw("L same");
  glbcenttxtinclpp->Draw("L same");
  drawText("#LTT_{AA}#GT and lumi. unc.", sphenixposx - 0.28, sphenixposy - 0.033, 1, 18);

  c->SaveAs("c_raa_incl_dijet0_ptrecoweight0_with_cnm.pdf");

  fin->Close();
}
