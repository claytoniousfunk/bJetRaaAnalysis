// Manually clustered calo-tower jets vs the forest's akPu4Calo jets, from one
// PbPb_caloTowerAnalyzer.C output (useCaloJetsOverride, so the scan's reco-jet
// histograms ARE the forest akPu4Calo jets).
//
// Three collections per coarse centrality class, per event, |eta| < 1.6:
//   forest      h_inclRawJetPt / h_inclRecoJetPt -- akPu4Calo, JEC_Calo
//   towerPUSub  h_fastJetPt_towerPUSub{,_JEC}    -- towers, forest-style
//               tower-level PU subtraction (doTowerPUSub)
//   RC-sub      h_fastJetPt_PF_bkgSub_RC / h_fastJetPt_PF_JEC_bkgSub_RC --
//               towers clustered unsubtracted, mixed-event random-cone mean
//               subtracted per jet
// Two figures per class: raw pT above rawMin, corrected pT above corrMin.
//
// WHERE EACH COMPARISON IS COMPLETE -- read before interpreting the low edges.
//   * The forest tree stores only jets with rawpt above ~10 GeV, and every
//     forest and RC-sub fill also requires CORRECTED pT > 20 GeV. JEC_Calo
//     scales calo jets up, so a jet above 20 GeV raw passes both; below that
//     the populations are cut differently. Raw spectra are compared from
//     rawMin = 20.
//   * The corrected spectra: towerPUSub_JEC is filled for every jet above
//     1 GeV raw, the forest only for jets above ~10 GeV raw. Low corrected pT
//     is where a raw-10 cut bites, so the corrected comparison starts at
//     corrMin = 40, above the corrected pT of a 10 GeV raw jet.
//   * The forest jets pass doJetTrkMaxFilter (a charged-track fraction cut on
//     forest jets); the tower jets cannot -- towers carry no tracks. Any
//     difference of order the filter's rejection is expected from that alone.
//
// Usage: root -l -b -q 'plotTowerJetsVsForestCaloJets.C("/path/to/output.root")'
// Run from: src/plots/jetPt/jetCollection/

#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLatex.h"
#include "TSystem.h"
#include "TNamed.h"
#include "../../../../headers/plotting/plotStyle.h"
#include "../../../../headers/plotting/coarseCent.h"
#include "../../../../headers/plotting/ratioPanel.h"

namespace {

// per-event, per-GeV spectrum above xMin, rebinned onto edges
TH1D* spectrum(TFile *f, const char *base, int ci, double nEvt,
               int nEdge, const double *edge, const char *name)
{
  TH1D *s = coarseSum1(f, base, ci, name);
  if(!s){ printf("  ERROR: %s missing in class %s\n", base, coarseLabel[ci]); return nullptr; }
  TH1D *r = rebinTo(s, nEdge, edge, Form("%s_rb", name));
  delete s;
  r->Scale(1./nEvt);
  r->Scale(1., "width");
  return r;
}

double countAbove(TFile *f, const char *base, int ci, double x)
{
  TH1D *s = coarseSum1(f, base, ci, Form("cnt_%s_%d_%.0f", base, ci, x));
  if(!s) return -1.;
  const double n = s->Integral(s->FindBin(x + 1e-6), s->GetNbinsX() + 1);
  delete s;
  return n;
}

void drawClass(TH1D *hF, TH1D *hP, TH1D *hR, const char *xTitle, double xLo, double xHi,
               const char *cls, const char *line2, const char *out)
{
  TCanvas *c = new TCanvas(Form("c_%s", out), "", 700, 800);
  TPad *top, *bot;
  splitPads(top, bot);

  top->cd(); top->SetLogy();   // spectra fall ~3 decades over the range; all bins positive
  styleH(hF, hexData, markFilledCircle, 1.0);
  styleH(hP, hexSame, markOpenSquare, 1.0);
  styleH(hR, hexMixed, markOpenDiamond, 1.2);
  hF->SetTitle("");
  hF->GetXaxis()->SetRangeUser(xLo, xHi);
  hF->GetXaxis()->SetLabelSize(0.);
  hF->GetYaxis()->SetTitle("1/N_{evt} dN/d#it{p}_{T} [GeV^{-1}]");
  hF->GetYaxis()->SetTitleSize(0.055); hF->GetYaxis()->SetLabelSize(0.045);
  hF->GetYaxis()->SetTitleOffset(1.35);
  double mx = TMath::Max(hF->GetMaximum(), TMath::Max(hP->GetMaximum(), hR->GetMaximum()));
  double mn = 1e30;
  for(TH1D *h : {hF, hP, hR}){
    for(int b = 1; b <= h->GetNbinsX(); b++){
      const double v = h->GetBinContent(b);
      if(v > 0. && h->GetBinCenter(b) > xLo && h->GetBinCenter(b) < xHi) mn = TMath::Min(mn, v);
    }
  }
  hF->SetMaximum(mx * 30.); hF->SetMinimum(mn * 0.3);
  hF->Draw("E"); hP->Draw("E SAME"); hR->Draw("E SAME");

  TLegend *lg = makeLegend(0.45, 0.50, 0.92, 0.70, 0.045);
  lg->AddEntry(hF, "forest akPu4Calo", "pl");
  lg->AddEntry(hP, "towers, tower-level PU sub", "pl");
  lg->AddEntry(hR, "towers, random-cone sub", "pl");
  lg->Draw();
  TLatex l; l.SetNDC(); l.SetTextSize(0.047);
  l.DrawLatex(0.21, 0.86, Form("PbPb MinBias %s, |#it{#eta}| < 1.6", cls));
  l.SetTextSize(0.040);
  if(line2 && line2[0]) l.DrawLatex(0.21, 0.80, line2);

  bot->cd();
  TH1D *rP = makeRatio(hP, hF, Form("%s_rP", out), RatioErr::kBoth);
  TH1D *rR = makeRatio(hR, hF, Form("%s_rR", out), RatioErr::kBoth);
  styleH(rP, hexSame, markOpenSquare, 1.0);
  styleH(rR, hexMixed, markOpenDiamond, 1.2);
  styleRatioAxes(rP, xTitle, "tower / forest");
  rP->GetXaxis()->SetRangeUser(xLo, xHi);
  // scale from the data, no ceiling (see ratioPanel.h): the random-cone ratio
  // reaches ~4.5 in central collisions and a fixed 0-2 panel hid it.
  // minDenFrac = 0: ratioMax's default skips bins below 2% of the denominator's
  // peak, which on a spectrum falling 3 decades is every bin past the first
  // few, all of them well populated here.
  rP->SetMinimum(0.0);
  rP->SetMaximum(1.1 * TMath::Max(ratioMax(rP, hF, xLo, xHi, 1.2, 0.),
                                  ratioMax(rR, hF, xLo, xHi, 1.2, 0.)));
  rP->Draw("E"); rR->Draw("E SAME");
  unityLine(xLo, xHi)->Draw();

  savePdfTight(c, Form("../../../../figures/jetKinematics/towerVsForest/%s.pdf", out));
}

} // namespace

void plotTowerJetsVsForestCaloJets(const char *path = "/home/clayton/Downloads/PbPb_caloTowerAnalyzer_output_1.root",
                                   double rawMin = 20., double corrMin = 40.)
{
  initPlotStyle();
  gSystem->mkdir("../../../../figures/jetKinematics/towerVsForest", kTRUE);

  TFile *f = TFile::Open(path);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", path); return; }
  TNamed *prov = nullptr; f->GetObject("provenance", prov);
  if(!prov || !TString(prov->GetTitle()).Contains("akPu4CaloJetAnalyzer")){
    printf("ERROR: this file's reco jets are not akPu4Calo (useCaloJetsOverride off?)\n"); return;
  }
  if(!TString(prov->GetTitle()).Contains("doTowerPUSub               : 1")){
    printf("ERROR: doTowerPUSub was not on for this scan -- h_fastJetPt_towerPUSub is empty\n"); return;
  }

  // MinBias: essentially no jets above ~80 GeV raw / ~150 GeV corrected
  const double eRaw[]  = {20, 25, 30, 35, 40, 50, 60, 80};
  const double eCorr[] = {40, 50, 60, 70, 80, 100, 120, 150};
  const int nRaw  = sizeof(eRaw)/sizeof(double)  - 1;
  const int nCorr = sizeof(eCorr)/sizeof(double) - 1;

  printf("\n  jet counts (|eta| < 1.6), per class\n");
  printf("  %-8s %7s | %-24s | %-24s\n", "", "", Form("raw > %.0f GeV", rawMin), Form("corrected > %.0f GeV", corrMin));
  printf("  %-8s %7s | %7s %7s %7s | %7s %7s %7s\n", "class", "events",
         "forest", "PUsub", "RCsub", "forest", "PUsub", "RCsub");
  for(int ci = 0; ci < NCoarse; ci++){
    const double nEvt = coarseEvents(f, ci);
    if(nEvt <= 0.){ printf("  %s: no events\n", coarseLabel[ci]); continue; }
    const double rF = countAbove(f, "h_inclRawJetPt", ci, rawMin);
    const double rP = countAbove(f, "h_fastJetPt_towerPUSub", ci, rawMin);
    const double rR = countAbove(f, "h_fastJetPt_PF_bkgSub_RC", ci, rawMin);
    const double cF = countAbove(f, "h_inclRecoJetPt", ci, corrMin);
    const double cP = countAbove(f, "h_fastJetPt_towerPUSub_JEC", ci, corrMin);
    const double cR = countAbove(f, "h_fastJetPt_PF_JEC_bkgSub_RC", ci, corrMin);
    printf("  %-8s %7.0f | %7.0f %7.0f %7.0f | %7.0f %7.0f %7.0f\n", coarseLabel[ci], nEvt,
           rF, rP, rR, cF, cP, cR);

    TH1D *hF = spectrum(f, "h_inclRawJetPt",           ci, nEvt, nRaw, eRaw, Form("rawF_%d", ci));
    TH1D *hP = spectrum(f, "h_fastJetPt_towerPUSub",   ci, nEvt, nRaw, eRaw, Form("rawP_%d", ci));
    TH1D *hR = spectrum(f, "h_fastJetPt_PF_bkgSub_RC", ci, nEvt, nRaw, eRaw, Form("rawR_%d", ci));
    if(hF && hP && hR)
      drawClass(hF, hP, hR, "raw #it{p}_{T} [GeV]", eRaw[0], eRaw[nRaw], coarseLabel[ci],
                "raw (background-subtracted, no JEC)", Form("towerVsForest_raw_%s", coarseTag[ci]));

    TH1D *gF = spectrum(f, "h_inclRecoJetPt",              ci, nEvt, nCorr, eCorr, Form("corF_%d", ci));
    TH1D *gP = spectrum(f, "h_fastJetPt_towerPUSub_JEC",   ci, nEvt, nCorr, eCorr, Form("corP_%d", ci));
    TH1D *gR = spectrum(f, "h_fastJetPt_PF_JEC_bkgSub_RC", ci, nEvt, nCorr, eCorr, Form("corR_%d", ci));
    if(gF && gP && gR)
      drawClass(gF, gP, gR, "corrected #it{p}_{T} [GeV]", eCorr[0], eCorr[nCorr], coarseLabel[ci],
                "", Form("towerVsForest_JEC_%s", coarseTag[ci]));
  }
  printf("\n  figures in figures/jetKinematics/towerVsForest/\n");
}
