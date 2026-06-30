// bintest: re-do nominal (dijet0, ptrecoweight0) unfolding with the last reco
// bin [60,70] dropped, then compute RAA/RCP. Reuses the existing nominal
// response TH2 + data hist from ../unfolding_output_dijet0_ptrecoweight0.root.
// Does NOT touch any main code or any file outside bintest/.
//
// Truncation strategy:
//   - keep reco bins 1..n_reco-1 (= [16..60]); drop the last bin [60,70].
//   - keep truth binning unchanged.
//   - rebuild a RooUnfoldResponse from the truncated TH2 (matched-only).
//   - recompute efficiency = Y-projection(h_response_trunc) / h_truth_total.
//   - rebuild purity = X-projection(h_response_trunc) / h_reco_total_trunc.
//   - data: drop the last reco bin too, then * purity_trunc, then Bayes-unfold.
//   - divide unfolded by efficiency_NEW, scale by 1/eta_acceptance, /bin width,
//     then /OOCrossSectionNorm.
//   - RAA = sigma_OO / sigma_pp (A^2 absorbed in OOCrossSectionNorm).
//   - RCP = ratio of cent_i / cent_{nCentBins-1} scaled by Ncoll.

#include <iostream>
#include <string>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"
#include "../../Headers/analysiscuts.h"

namespace
{
  const char* sel_suffix(const int isel)
  {
    return (isel == 0) ? "" : Form("_cent%d", isel - 1);
  }

  // Build a TH1D with the kept reco binning (drop the last reco bin).
  TH1D* make_truncated_reco_1d(const char* name, TH1D* src, const int n_keep)
  {
    // n_keep = number of reco bins we keep (drop the last).
    // Copy bin edges 0..n_keep from src binning.
    std::vector<double> edges;
    for (int i = 1; i <= n_keep + 1; ++i) {
      edges.push_back(src->GetBinLowEdge(i));
    }
    TH1D* h = new TH1D(name, src->GetTitle(), n_keep, edges.data());
    h->Sumw2();
    h->GetXaxis()->SetTitle(src->GetXaxis()->GetTitle());
    h->GetYaxis()->SetTitle(src->GetYaxis()->GetTitle());
    for (int i = 1; i <= n_keep; ++i) {
      h->SetBinContent(i, src->GetBinContent(i));
      h->SetBinError(i, src->GetBinError(i));
    }
    return h;
  }

  // Build a TH2D (reco × truth) with the kept reco binning, full truth binning.
  TH2D* make_truncated_response_2d(const char* name, TH2D* src, const int n_keep_reco)
  {
    const int nTruth = src->GetNbinsY();
    std::vector<double> xedges, yedges;
    for (int i = 1; i <= n_keep_reco + 1; ++i) xedges.push_back(src->GetXaxis()->GetBinLowEdge(i));
    for (int j = 1; j <= nTruth + 1; ++j) yedges.push_back(src->GetYaxis()->GetBinLowEdge(j));
    TH2D* h = new TH2D(name, src->GetTitle(),
                       n_keep_reco, xedges.data(),
                       nTruth, yedges.data());
    h->Sumw2();
    h->GetXaxis()->SetTitle(src->GetXaxis()->GetTitle());
    h->GetYaxis()->SetTitle(src->GetYaxis()->GetTitle());
    for (int i = 1; i <= n_keep_reco; ++i) {
      for (int j = 1; j <= nTruth; ++j) {
        h->SetBinContent(i, j, src->GetBinContent(i, j));
        h->SetBinError(i, j, src->GetBinError(i, j));
      }
    }
    return h;
  }

  TH1D* projection_x_full(const char* name, TH2D* h2)
  {
    // x = reco axis; integrate over all truth bins.
    return static_cast<TH1D*>(h2->ProjectionX(name));
  }

  TH1D* projection_y_full(const char* name, TH2D* h2)
  {
    return static_cast<TH1D*>(h2->ProjectionY(name));
  }
}

void get_rcp_raa_bintest_v2(int force_iter = -1)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  // v2: read the MC-refilled response built with the bintest-derived prior.
  const char* unfold_path = "unfolding_output_bintest_dijet0_ptrecoweight0.root";
  const char* itersel_path = "../itertotal_dijet0_ptrecoweight0_bin3to9.root";
  const char* pp_path = "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/ppAnalysis/FinalSpectra/final_spectrum_pp.root";

  TFile* funfold = TFile::Open(unfold_path, "READ");
  if (!funfold || funfold->IsZombie()) {
    std::cerr << "Failed to open " << unfold_path << std::endl;
    return;
  }

  // Selected iterations (per centrality) — from nominal total-metric file.
  const int nSelections = nCentBins + 1;
  int itersel[nSelections] = {1, 1, 1, 1, 1};  // safe fallback
  {
    TFile* fiter = TFile::Open(itersel_path, "READ");
    if (fiter && !fiter->IsZombie()) {
      for (int isel = 0; isel < nSelections; ++isel) {
        const char* slabel = (isel == 0) ? "all" : Form("cent%d", isel - 1);
        TParameter<int>* p = dynamic_cast<TParameter<int>*>(
            fiter->Get(Form("selected_iter_total_metric_%s", slabel)));
        if (p && p->GetVal() > 0) itersel[isel] = p->GetVal();
      }
      fiter->Close();
    } else {
      std::cerr << "Missing " << itersel_path << "; using fallback iter=1" << std::endl;
    }
  }
  if (force_iter > 0) {
    for (int isel = 0; isel < nSelections; ++isel) itersel[isel] = force_iter;
  }
  std::cout << "bintest iterations:";
  for (int isel = 0; isel < nSelections; ++isel) {
    std::cout << " " << ((isel==0) ? "all" : Form("cent%d", isel-1))
              << "=" << itersel[isel];
  }
  std::cout << std::endl;

  // For each centrality selection, run truncated unfolding.
  TH1D* hunfolded[nSelections] = {nullptr};
  TH1D* h_oo_yield_per_event[nSelections] = {nullptr};
  TH1D* hpurity_trunc[nSelections] = {nullptr};
  TH1D* heff_new[nSelections] = {nullptr};
  TH1D* hdata_trunc[nSelections] = {nullptr};

  int n_keep_reco = -1;

  for (int isel = 0; isel < nSelections; ++isel) {
    const std::string s = sel_suffix(isel);
    TH2D* h_response = dynamic_cast<TH2D*>(funfold->Get(Form("h_response%s_nominal", s.c_str())));
    TH1D* h_reco_total = dynamic_cast<TH1D*>(funfold->Get(Form("h_reco_total%s_nominal", s.c_str())));
    TH1D* h_truth_total = dynamic_cast<TH1D*>(funfold->Get(Form("h_truth_total%s_nominal", s.c_str())));
    TH1D* h_data = dynamic_cast<TH1D*>(funfold->Get(Form("h_data_reco%s", (isel==0) ? "_all" : s.c_str())));
    if (!h_response || !h_reco_total || !h_truth_total || !h_data) {
      std::cerr << "Missing inputs for selection " << isel << std::endl;
      return;
    }

    if (n_keep_reco < 0) {
      n_keep_reco = h_reco_total->GetNbinsX() - 1;
      std::cout << "Dropping reco bin " << (n_keep_reco + 1)
                << " [" << h_reco_total->GetBinLowEdge(n_keep_reco + 1)
                << ", " << h_reco_total->GetBinLowEdge(n_keep_reco + 2) << "]; keeping "
                << n_keep_reco << " reco bins" << std::endl;
    }

    // Truncate to drop last reco bin.
    TH2D* h_response_trunc = make_truncated_response_2d(
        Form("h_response%s_trunc", s.c_str()), h_response, n_keep_reco);
    TH1D* h_reco_total_trunc = make_truncated_reco_1d(
        Form("h_reco_total%s_trunc", s.c_str()), h_reco_total, n_keep_reco);
    TH1D* h_data_t = make_truncated_reco_1d(
        Form("h_data_reco%s_trunc", s.c_str()), h_data, n_keep_reco);

    // Projections of the truncated response (matched marginals on the truncated reco range).
    TH1D* h_reco_matched_trunc = projection_x_full(
        Form("h_reco_matched%s_trunc", s.c_str()), h_response_trunc);
    TH1D* h_truth_matched_trunc = projection_y_full(
        Form("h_truth_matched%s_trunc", s.c_str()), h_response_trunc);
    h_reco_matched_trunc->SetDirectory(nullptr);
    h_truth_matched_trunc->SetDirectory(nullptr);

    // Purity on the truncated reco range: matched / total (both truncated).
    TH1D* h_purity_t = static_cast<TH1D*>(h_reco_matched_trunc->Clone(
        Form("h_purity%s_trunc", s.c_str())));
    h_purity_t->SetDirectory(nullptr);
    h_purity_t->Divide(h_reco_total_trunc);

    // Efficiency = matched_truth (from truncated response) / total_truth (unchanged).
    TH1D* h_eff_t = static_cast<TH1D*>(h_truth_matched_trunc->Clone(
        Form("h_efficiency%s_trunc", s.c_str())));
    h_eff_t->SetDirectory(nullptr);
    h_eff_t->Divide(h_truth_total);

    // Build the matched-only RooUnfoldResponse with truncated reco.
    // (h_reco_matched_trunc and h_truth_matched_trunc are the X/Y projections of
    // h_response_trunc — so this is the "matched-only" RooUnfoldResponse used by
    // the nominal Pattern B (data × purity / ÷ efficiency) workflow.)
    RooUnfoldResponse response(h_reco_matched_trunc, h_truth_matched_trunc, h_response_trunc);
    response.SetName(Form("response%s_trunc", s.c_str()));

    // Data: multiply by purity (Pattern B), then unfold.
    TH1D* hpur_corr = static_cast<TH1D*>(h_data_t->Clone(Form("hpurity_corrected%s_trunc", s.c_str())));
    hpur_corr->SetDirectory(nullptr);
    hpur_corr->Multiply(h_purity_t);

    RooUnfoldBayes unfold(&response, hpur_corr, itersel[isel]);
    TH1D* h_unf = static_cast<TH1D*>(unfold.Hunfold());
    h_unf = static_cast<TH1D*>(h_unf->Clone(Form("hunfolded%s_trunc", s.c_str())));
    h_unf->SetDirectory(nullptr);
    h_unf->Divide(h_eff_t);                       // truth-level total
    h_unf->Scale(1.0 / kJetEtaAcceptance);
    TH1ScaleByWidth(h_unf);

    // Per-event yield, before normalising to cross section.
    TH1D* h_yield_per_event = static_cast<TH1D*>(h_unf->Clone(
        Form("h_oo_yield_per_event%s_trunc", s.c_str())));
    h_yield_per_event->SetDirectory(nullptr);
    h_yield_per_event->Scale(1.0 / OOSampledEventsForSelection(isel));

    // sigma_OO / A^2 (= what get_final_spectra.cc stores as h_cross_section)
    h_unf->Scale(1.0 / OOCrossSectionNormForSelection(isel));

    hunfolded[isel] = h_unf;
    h_oo_yield_per_event[isel] = h_yield_per_event;
    hpurity_trunc[isel] = h_purity_t;
    heff_new[isel] = h_eff_t;
    hdata_trunc[isel] = h_data_t;
  }

  // pp reference (sigma_pp [pb/GeV])
  TFile* fpp = TFile::Open(pp_path, "READ");
  TGraphAsymmErrors* gpp = nullptr;
  if (fpp && !fpp->IsZombie()) {
    TH1D* hpp = dynamic_cast<TH1D*>(fpp->Get("h_cross_section_pp"));
    if (hpp) {
      gpp = new TGraphAsymmErrors();
      gpp->SetName("g_pp_xs");
      int ip = 0;
      for (int b = 3; b <= 9; ++b) {
        const double x = hpp->GetBinCenter(b);
        const double y = hpp->GetBinContent(b);
        const double ye = hpp->GetBinError(b);
        gpp->SetPoint(ip, x, y);
        gpp->SetPointError(ip, 0.0, 0.0, ye, ye);
        ++ip;
      }
    }
  }
  if (!gpp) {
    std::cerr << "Failed to load pp reference; will skip RAA" << std::endl;
  }

  // Build RAA per centrality (incl. cent_all = isel 0).
  // Truth-binning indices used by the nominal: i in [2..8] inclusive (loop
  // condition `i<2 || i>=9` skips i<2 and i>=9; the kept range is 2..8).
  // We KEEP the full truth axis here — the truncation was in the reco
  // direction only. We continue to quote the same truth-bin range.
  TH1D* h_raa = static_cast<TH1D*>(hunfolded[0]->Clone("h_raa"));
  h_raa->Reset("ICES");
  h_raa->SetDirectory(nullptr);

  TGraphAsymmErrors* graa = new TGraphAsymmErrors();
  graa->SetName("graa");
  if (gpp) {
    int ip = 0;
    for (int i = 0; i < h_raa->GetNbinsX(); ++i) {
      if (i < 2 || i >= 9) continue;
      const int j = i - 2;
      const double xg = gpp->GetPointX(j);
      const double xc = h_raa->GetBinCenter(i + 1);
      if (xg != xc) std::cout << "RAA bin mismatch: " << xg << " vs " << xc << std::endl;
      const double yoo = hunfolded[0]->GetBinContent(i + 1);
      const double yooerr = hunfolded[0]->GetBinError(i + 1);
      const double bw = hunfolded[0]->GetBinWidth(i + 1);
      const double ypp = gpp->GetPointY(j);
      const double ypperrh = gpp->GetErrorYhigh(j);
      const double ypperrl = gpp->GetErrorYlow(j);
      if (!(ypp > 0.0)) continue;
      const double ratio = yoo / ypp;
      const double ratioerrh = DivideError(yoo, yooerr, ypp, ypperrl);
      const double ratioerrl = DivideError(yoo, yooerr, ypp, ypperrh);
      h_raa->SetBinContent(i + 1, ratio);
      h_raa->SetBinError(i + 1, 0.5 * (ratioerrh + ratioerrl));
      graa->SetPoint(ip, xg, ratio);
      graa->SetPointError(ip, bw / 2.0, bw / 2.0, ratioerrl, ratioerrh);
      ++ip;
    }
  }

  // RAA per centrality
  TGraphAsymmErrors* graa_cent[nCentBins] = {nullptr};
  TH1D* h_raa_cent[nCentBins] = {nullptr};
  if (gpp) {
    for (int ic = 0; ic < nCentBins; ++ic) {
      const int isel = ic + 1;
      const double taa_pb_inv = OOTaaPbInvForSelection(isel);
      graa_cent[ic] = new TGraphAsymmErrors();
      graa_cent[ic]->SetName(Form("graa_cent%d", ic));
      h_raa_cent[ic] = static_cast<TH1D*>(h_oo_yield_per_event[isel]->Clone(Form("h_raa_cent%d", ic)));
      h_raa_cent[ic]->Reset("ICES");
      h_raa_cent[ic]->SetDirectory(nullptr);

      int ip = 0;
      for (int ib = 0; ib < h_oo_yield_per_event[isel]->GetNbinsX(); ++ib) {
        if (ib < 2 || ib >= 9) continue;
        const int ipp = ib - 2;
        const double xg = gpp->GetPointX(ipp);
        const double xc = h_oo_yield_per_event[isel]->GetBinCenter(ib + 1);
        if (xg != xc) std::cout << "RAA_cent bin mismatch: " << xg << " vs " << xc << std::endl;
        const double yoo = h_oo_yield_per_event[isel]->GetBinContent(ib + 1);
        const double yooerr = h_oo_yield_per_event[isel]->GetBinError(ib + 1);
        const double bw = h_oo_yield_per_event[isel]->GetBinWidth(ib + 1);
        const double ypp = gpp->GetPointY(ipp);
        const double ypperrh = gpp->GetErrorYhigh(ipp);
        const double ypperrl = gpp->GetErrorYlow(ipp);
        const double denom = taa_pb_inv * ypp;
        if (denom <= 0.0) continue;
        const double ratio = yoo / denom;
        const double ratioerrh = DivideError(yoo, yooerr, ypp, ypperrl) / taa_pb_inv;
        const double ratioerrl = DivideError(yoo, yooerr, ypp, ypperrh) / taa_pb_inv;
        h_raa_cent[ic]->SetBinContent(ib + 1, ratio);
        h_raa_cent[ic]->SetBinError(ib + 1, 0.5 * (ratioerrh + ratioerrl));
        graa_cent[ic]->SetPoint(ip, xg, ratio);
        graa_cent[ic]->SetPointError(ip, bw / 2.0, bw / 2.0, ratioerrl, ratioerrh);
        ++ip;
      }
    }
  }

  // RCP: (cent_i / cent_{most-peripheral}) * Ncoll[peripheral]/Ncoll[i]
  // hunfolded indices 1..nCentBins correspond to cent0..cent_{nCentBins-1}.
  TH1D* h_rcp[nCentBins - 1] = {nullptr};
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    h_rcp[ic] = static_cast<TH1D*>(hunfolded[ic + 1]->Clone(Form("h_rcp_%d", ic)));
    h_rcp[ic]->SetDirectory(nullptr);
    h_rcp[ic]->Divide(hunfolded[nCentBins]);
    h_rcp[ic]->Scale(Ncoll[nCentBins - 1] / Ncoll[ic]);
  }
  // RCP_lowcent: cent0, cent1 with cent2 (40-60%) as the peripheral reference.
  TH1D* h_rcp_lowcent[nCentBins - 2] = {nullptr};
  for (int ic = 0; ic < nCentBins - 2; ++ic) {
    h_rcp_lowcent[ic] = static_cast<TH1D*>(hunfolded[ic + 1]->Clone(Form("h_rcp_lowcent_%d", ic)));
    h_rcp_lowcent[ic]->SetDirectory(nullptr);
    h_rcp_lowcent[ic]->Divide(hunfolded[nCentBins - 1]);
    h_rcp_lowcent[ic]->Scale(Ncoll[nCentBins - 2] / Ncoll[ic]);
  }

  // Write everything out
  TFile* fout = TFile::Open("final_spectra_OO_bintest_v2_dijet0_ptrecoweight0.root", "RECREATE");
  if (fout && !fout->IsZombie()) {
    for (int isel = 0; isel < nSelections; ++isel) {
      const std::string s = sel_suffix(isel);
      TParameter<int>(Form("selected_iter%s", s.c_str()), itersel[isel]).Write();
      hunfolded[isel]->Write(Form("h_cross_section%s", s.c_str()));
      h_oo_yield_per_event[isel]->Write(Form("h_oo_yield_per_event%s", s.c_str()));
      hpurity_trunc[isel]->Write(Form("h_purity%s_trunc", s.c_str()));
      heff_new[isel]->Write(Form("h_efficiency%s_trunc", s.c_str()));
      hdata_trunc[isel]->Write(Form("h_data_reco%s_trunc", s.c_str()));
    }
    if (h_raa) h_raa->Write("h_raa");
    if (graa) graa->Write("graa");
    for (int ic = 0; ic < nCentBins; ++ic) {
      if (h_raa_cent[ic]) h_raa_cent[ic]->Write(Form("h_raa_cent%d", ic));
      if (graa_cent[ic]) graa_cent[ic]->Write(Form("graa_cent%d", ic));
    }
    for (int ic = 0; ic < nCentBins - 1; ++ic) {
      h_rcp[ic]->Write(Form("h_rcp_%d", ic));
    }
    for (int ic = 0; ic < nCentBins - 2; ++ic) {
      h_rcp_lowcent[ic]->Write(Form("h_rcp_lowcent_%d", ic));
    }
    fout->Close();
  }

  // Print summary table to stdout
  std::cout << "\n=== bintest unfolded cross section sigma_OO/A^2 [pb/GeV] ===\n";
  for (int isel = 0; isel < nSelections; ++isel) {
    const char* lab = (isel == 0) ? "all" : Form("cent%d", isel - 1);
    std::cout << "  " << lab << ":";
    for (int b = 1; b <= hunfolded[isel]->GetNbinsX(); ++b) {
      const double y = hunfolded[isel]->GetBinContent(b);
      const double ye = hunfolded[isel]->GetBinError(b);
      if (y == 0 && ye == 0) continue;
      std::cout << "  [" << hunfolded[isel]->GetBinLowEdge(b) << ","
                << hunfolded[isel]->GetBinLowEdge(b + 1) << "]="
                << y << "+/-" << ye;
    }
    std::cout << "\n";
  }

  std::cout << "\n=== bintest RAA (cent_all) ===\n";
  for (int i = 0; i < graa->GetN(); ++i) {
    std::cout << "  pT=" << graa->GetPointX(i) << "  RAA="
              << graa->GetPointY(i) << " +" << graa->GetErrorYhigh(i)
              << " -" << graa->GetErrorYlow(i) << "\n";
  }

  std::cout << "\n=== bintest RAA per centrality ===\n";
  for (int ic = 0; ic < nCentBins; ++ic) {
    std::cout << "  cent" << ic << ":";
    for (int i = 0; i < graa_cent[ic]->GetN(); ++i) {
      std::cout << "  pT=" << graa_cent[ic]->GetPointX(i)
                << " RAA=" << graa_cent[ic]->GetPointY(i)
                << "+/-" << 0.5 * (graa_cent[ic]->GetErrorYhigh(i) + graa_cent[ic]->GetErrorYlow(i));
    }
    std::cout << "\n";
  }

  std::cout << "\n=== bintest RCP (cent_i / cent_" << nCentBins - 1
            << " * Ncoll[" << nCentBins - 1 << "]/Ncoll[i]) ===\n";
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    std::cout << "  cent" << ic << "/cent" << nCentBins - 1 << ":";
    for (int b = 1; b <= h_rcp[ic]->GetNbinsX(); ++b) {
      if (b < 3 || b > 9) continue;
      const double y = h_rcp[ic]->GetBinContent(b);
      const double ye = h_rcp[ic]->GetBinError(b);
      std::cout << "  [" << h_rcp[ic]->GetBinLowEdge(b) << ","
                << h_rcp[ic]->GetBinLowEdge(b + 1) << "]="
                << y << "+/-" << ye;
    }
    std::cout << "\n";
  }

  funfold->Close();
  if (fpp) fpp->Close();
  std::cout << "\nWrote final_spectra_OO_bintest_v2_dijet0_ptrecoweight0.root\n";
}
