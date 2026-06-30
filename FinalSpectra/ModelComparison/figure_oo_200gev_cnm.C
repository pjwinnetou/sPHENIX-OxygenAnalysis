// figure_oo_200gev_cnm.C
// Jet nuclear modification factor R_OO in O+O collisions at sqrt(s_NN) = 200 GeV
// MadGraph5_aMC@NLO + Pythia8 with EPPS21, TUJU21, eNNPDF30 nPDF uncertainty bands
// anti-kT jets, R = 0.4, |eta_jet| < 0.6
// Band boundaries digitized from reference figure (cnmpoints.txt).

#include "TCanvas.h"
#include "TH1F.h"
#include "TGraph.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"

// Build a smooth closed polygon from digitized upper/lower curve points.
// Both arrays assumed left-to-right in x; lower edge is reversed inside.
TGraph* MakeBandSmooth(int nUp, const double* xUp, const double* yUp,
                        int nDn, const double* xDn, const double* yDn) {
    const int kMax = 200;
    double px[kMax], py[kMax];
    int k = 0;
    for (int i = 0; i < nUp; i++) { px[k] = xUp[i]; py[k++] = yUp[i]; }
    for (int i = nDn - 1; i >= 0; i--) { px[k] = xDn[i]; py[k++] = yDn[i]; }
    px[k] = px[0]; py[k++] = py[0];
    return new TGraph(k, px, py);
}

void figure_oo_200gev_cnm() {
    gROOT->ProcessLine(".x /Users/jamesnagle/Documents/NagleArea/PlotStyle.C");
    gROOT->SetBatch(kTRUE);

    // ---- nNNPDF3.0 upper (27 points: 25 digitized + extrapolated endpoints) ---
    // Left: slope from pts 0-1 → y(10)=1.1523; Right: slope=0 → y(50)=1.1216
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
        50.0
    };
    double epps21_yup[nEP_up] = {
        1.1523,
        1.1659050966608087, 1.199121265377856,  1.2323374340949034, 1.2372583479789105,
        1.2298769771529,    1.2212653778558877, 1.213884007029877,  1.213884007029877,
        1.2163444639718806, 1.218804920913884,  1.218804920913884,  1.2384885764499123,
        1.2507908611599299, 1.259402460456942,  1.2606326889279438, 1.2409490333919158,
        1.2409490333919158, 1.2458699472759227, 1.2458699472759227, 1.239718804920914,
        1.2360281195079088, 1.1363796133567663, 1.1363796133567663, 1.1216168717047452,
        1.1216168717047452,
        1.1216
    };

    // ---- nNNPDF3.0 lower (30 points: 28 digitized + extrapolated endpoints) --
    // Left: slope=0 → y(10)=0.9764; Right: linear → y(50)=0.7405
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
        50.0
    };
    double epps21_ydn[nEP_dn] = {
        0.9764,
        0.9764499121265379, 0.9764499121265379, 0.9702987697715291, 0.9641476274165203,
        0.9629173989455186, 0.9506151142355009, 0.9493848857644992, 0.9481546572934975,
        0.9395430579964852, 0.9321616871704745, 0.9309314586994728, 0.9137082601054483,
        0.9124780316344465, 0.9161687170474517, 0.9014059753954307, 0.8977152899824254,
        0.8891036906854131, 0.8780316344463973, 0.8780316344463973, 0.8595782073813709,
        0.8608084358523727, 0.8374340949033393, 0.8325131810193321, 0.8202108963093147,
        0.788224956063269,  0.7869947275922672, 0.7463971880492092, 0.7427065026362039,
        0.7405
    };

    // ---- EPPS21 upper (28 points: 26 digitized + extrapolated endpoints) ----
    // Left: linear → y(10)=1.1417; Right: linear → y(50)=1.0693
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
        50.0
    };
    double tuju21_yup[nTU_up] = {
        1.1417,
        1.1302284710017576, 1.1043936731107207, 1.11792618629174,   1.11792618629174,
        1.1043936731107207, 1.0871704745166961, 1.0859402460456944, 1.0859402460456944,
        1.0785588752196837, 1.0797891036906855, 1.0502636203866433, 1.0490333919156416,
        1.0478031634446399, 1.0342706502636205, 1.036731107205624,  1.0355008787346223,
        1.0342706502636205, 1.0305799648506153, 1.0293497363796134, 0.9936731107205625,
        0.9949033391915643, 0.9702987697715291, 0.9998242530755712, 0.9998242530755712,
        1.071177504393673,  1.0699472759226714,
        1.0693
    };

    // ---- EPPS21 lower (29 points: 27 digitized + extrapolated endpoints) ----
    // Left: linear → y(10)=0.9637; Right: linear → y(50)=0.9151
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
        50.0
    };
    double tuju21_ydn[nTU_dn] = {
        0.9637,
        0.9592267135325132, 0.9481546572934975, 0.9469244288224956, 0.9469244288224956,
        0.9456942003514939, 0.9321616871704745, 0.9223198594024605, 0.9223198594024605,
        0.9186291739894552, 0.9124780316344465, 0.9137082601054483, 0.8866432337434096,
        0.8854130052724078, 0.8718804920913885, 0.869420035149385,  0.8632688927943761,
        0.8657293497363797, 0.8780316344463973, 0.8768014059753956, 0.8571177504393674,
        0.8558875219683657, 0.8349736379613357, 0.8362038664323375, 0.8718804920913885,
        0.8718804920913885, 0.9137082601054483, 0.91493848857645,
        0.9151
    };

    // ---- TUJU21 upper (29 points: 27 digitized + extrapolated endpoints) ----
    // Left: linear → y(10)=1.1012; Right: linear → y(50)=1.0201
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
        50.0
    };
    double ennpdf_yup[nEN_up] = {
        1.1012,
        1.0982425307557118, 1.0908611599297013, 1.0785588752196837, 1.0699472759226714,
        1.0699472759226714, 1.0453427065026364, 1.0391915641476275, 1.036731107205624,
        1.0084358523725836, 1.0084358523725836, 0.9985940246045695, 0.9973637961335677,
        0.9862917398945519, 0.9887521968365554, 0.960456942003515,  0.960456942003515,
        0.9592267135325132, 0.9284710017574693, 0.9272407732864676, 0.9247803163444641,
        0.9210896309314588, 0.9173989455184535, 0.9161687170474517, 0.9370826010544817,
        0.9370826010544817, 1.0182776801405975, 1.0195079086115995,
        1.0201
    };

    // ---- TUJU21 lower (30 points: 28 digitized + extrapolated endpoints) ----
    // Left: slope=0 → y(10)=1.0072; Right: linear → y(50)=0.5957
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
        50.0
    };
    double ennpdf_ydn[nEN_dn] = {
        1.0072,
        1.0072056239015819, 1.0072056239015819, 0.996133567662566,  0.9887521968365554,
        0.9887521968365554, 0.9838312829525484, 0.9789103690685415, 0.9629173989455186,
        0.9370826010544817, 0.9370826010544817, 0.9087873462214413, 0.9087873462214413,
        0.8891036906854131, 0.8878734622144113, 0.864499121265378,  0.8583479789103692,
        0.8325131810193321, 0.8300527240773288, 0.8300527240773288, 0.7783831282952549,
        0.7796133567662566, 0.7771528998242532, 0.747627416520211,  0.7439367311072057,
        0.7439367311072057, 0.6971880492091389, 0.6553602811950792, 0.6110720562390158,
        0.5957
    };

    // Canvas (800x800, square per global style)
    TCanvas* c = new TCanvas("c_roo", "", 800, 800);

    // Frame: y range covers all digitized points with margin
    TH1F* frame = new TH1F("frame", "", 1, 10.0, 50.0);
    frame->SetMinimum(0.50);
    frame->SetMaximum(1.30);
    frame->GetXaxis()->SetTitle("");
    frame->GetXaxis()->SetLabelSize(0);
    frame->GetYaxis()->SetTitle("R_{OO}");
    frame->GetYaxis()->SetNdivisions(8, 5, 0, kTRUE);  // 0.5-1.3 in 0.1 steps
    frame->Draw("AXIS");

    // Draw bands: TUJU21 first (back), EPPS21, nNNPDF3.0 last (front)
    // Groups 5&6 = TUJU21 (salmon), Groups 3&4 = EPPS21 (purple), Groups 1&2 = nNNPDF3.0 (cyan)
    TGraph* gE = MakeBandSmooth(nEN_up, ennpdf_xup, ennpdf_yup, nEN_dn, ennpdf_xdn, ennpdf_ydn);
    gE->SetFillColorAlpha(kOrange - 3, 0.3);
    gE->SetLineColor(kOrange + 1);
    gE->SetLineWidth(1);
    gE->Draw("F same");
    gE->Draw("L same");

    TGraph* gT = MakeBandSmooth(nTU_up, tuju21_xup, tuju21_yup, nTU_dn, tuju21_xdn, tuju21_ydn);
    gT->SetFillColorAlpha(kViolet - 4, 0.3);
    gT->SetLineColor(kViolet + 2);
    gT->SetLineWidth(1);
    gT->Draw("F same");
    gT->Draw("L same");

    TGraph* gP = MakeBandSmooth(nEP_up, epps21_xup, epps21_yup, nEP_dn, epps21_xdn, epps21_ydn);
    gP->SetFillColorAlpha(kCyan + 1, 0.3);
    gP->SetLineColor(kCyan + 2);
    gP->SetLineWidth(1);
    gP->Draw("F same");
    gP->Draw("L same");

    // R_OO = 1 reference line (dashed)
    TLine* unity = new TLine(10, 1.0, 50, 1.0);
    unity->SetLineStyle(2);
    unity->SetLineColor(kBlack);
    unity->SetLineWidth(1);
    unity->Draw();

    // Redraw axis frame on top of bands so ticks are visible
    frame->Draw("AXIS same");

    // Legend (lower-left, inside plot area)
    TLegend* leg = new TLegend(0.16, 0.15, 0.64, 0.43);
    leg->SetTextFont(42);
    leg->SetTextSize(0.033);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->AddEntry((TObject*)0, "MadGraph5_{aMC}@NLO + Pythia8", "");
    leg->AddEntry(gP, "nNNPDF3.0 (90% CL) LO", "f");
    leg->AddEntry(gT, "EPPS21 (90% CL) NLO",   "f");
    leg->AddEntry(gE, "TUJU21 (90% CL) NLO",   "f");
    leg->Draw();

    // Manual x-axis labels at actual bin edges
    const double kLM = 0.14, kRM = 0.05, kBM = 0.12;
    const double kPlotW = 1.0 - kLM - kRM;
    const double kXmin = 10.0, kXmax = 50.0;

    double binEdgesAll[] = {10,12,14,16,18,20,22,24,26,28,30,32,40,45,50};
    int nEdges = 15;

    TLatex xlat;
    xlat.SetNDC();
    xlat.SetTextFont(62);
    xlat.SetTextSize(0.030);
    xlat.SetTextAlign(23);
    xlat.SetTextColor(kBlack);
    for (int i = 0; i < nEdges; i++) {
        double xNDC = kLM + (binEdgesAll[i] - kXmin) / (kXmax - kXmin) * kPlotW;
        xlat.DrawLatex(xNDC, kBM - 0.045, Form("%.0f", binEdgesAll[i]));
    }

    // x-axis title (NDC, centred on plot area)
    TLatex xtitle;
    xtitle.SetNDC();
    xtitle.SetTextFont(62);
    xtitle.SetTextSize(0.042);
    xtitle.SetTextAlign(23);
    xtitle.SetTextColor(kBlack);
    xtitle.DrawLatex(kLM + 0.5 * kPlotW, 0.038, "p_{T} [GeV]");

    // Annotations
    TLatex lat;
    lat.SetNDC();
    lat.SetTextColor(kBlack);

    lat.SetTextFont(62);
    lat.SetTextSize(0.042);
    lat.DrawLatex(0.17, 0.89, "OO");

    lat.SetTextFont(42);
    lat.SetTextSize(0.034);
    lat.DrawLatex(0.29, 0.89,
        "#sqrt{s_{NN}} = 200 GeV   anti-k_{T}   R = 0.4   |#eta_{jet}| < 0.6");

    // Save outputs
    c->SaveAs("figure_oo_200gev_cnm_reproduced.png");
    c->SaveAs("figure_oo_200gev_cnm_reproduced.pdf");

    printf("Saved figure_oo_200gev_cnm_reproduced.png and .pdf\n");
}
