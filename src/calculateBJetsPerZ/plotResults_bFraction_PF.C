// plotResults_bFraction_PF.C  (2026-12-07)
//
// b-jet fraction of the inclusive jet yield (b jets per Z / inclusive jets per Z, unfolded), in %,
// vs jet pT, pp and the four PbPb classes peripheral to central in one 1x5 shared-border row, in the
// style of the results figures (plotResults_RZandDoubleRatio_PF.C: black points with statistical
// bars, gray boxes = total systematic, CMS Internal with the luminosities, the same results file).
// User: "remake figure 66 to results-style standards" (AN fig:bFraction; replaces the 3x2 figure
// bJetFraction_PF_withSys_<tag>.pdf that bJetsPerZSys_PF_PbPb.C draws from its raw file).
// The normalization (h_normRel_total_bOverIncl: tagging-muon efficiency; N_Z cancels) is not in the
// boxes and is printed in each panel; 4th arg showNorm = false leaves it out (outputs _noNorm,
// the HIN-23-008 paper figure, 2026-12-08, user).
//
// Input:  rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr<fileTag>.root
//         h_nom_bOverIncl_<sys>, h_statRel_bOverIncl_<sys>, h_sysRel_total_bOverIncl_<sys>, h_normRel_total_bOverIncl_<sys>
// Output: figures/fullChain_PF_MBcaloMatched/14_fileTag/results_bFraction_PF_MBcaloMatched_JEUppCorr<fileTag>.pdf
// Run from src/calculateBJetsPerZ/:  root -l -b -q plotResults_bFraction_PF.C

#include "TBox.h"
#include "TLine.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotResults_bFraction_PF(TString fileTag = "_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch",
                              double ptMin = 80., double ptMax = 300., double yMax = 8., bool showNorm = true)
{
  initPlotStyle();
  TFile *fb = TFile::Open("../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root");
  if(!fb || fb->IsZombie()){ printf("ERROR: input did not open\n"); return; }
  const int nP = 5;
  const char *sys[nP] = {"pp", "C4", "C3", "C2", "C1"};
  const char *lab[nP] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const int colBox = TColor::GetColor("#808080"); const double aBox = 0.45;   // as the results figures

  TCanvas *cv = new TCanvas("cvBF", "", 2300, 800);
  const double lm = 0.065, rm = 0.012, bm = 0.15, tm = 0.085;
  GridPads g = makeGridPads(cv, nP, 1, lm, rm, bm, tm);
  const double ts = 0.068, ts2 = 0.054, lab0 = 0.060;

  for(int i = 0; i < nP; i++){
    TH1D *h = nullptr, *st = nullptr, *sy = nullptr, *nr = nullptr;
    fb->GetObject(Form("h_nom_bOverIncl_%s", sys[i]), h);        fb->GetObject(Form("h_statRel_bOverIncl_%s", sys[i]), st);
    fb->GetObject(Form("h_sysRel_total_bOverIncl_%s", sys[i]), sy); fb->GetObject(Form("h_normRel_total_bOverIncl_%s", sys[i]), nr);
    if(!h || !st || !sy){ printf("ERROR: %s histograms missing\n", sys[i]); return; }
    h = (TH1D*) h->Clone(Form("bf_%s", sys[i])); h->SetDirectory(nullptr);
    g.at(i, 0)->cd();
    TH1F *fr = gPad->DrawFrame(ptMin, 0., ptMax, yMax); g.styleFrame(fr, i, 0, lab0);
    double norm = 0.;
    printf("%-12s b fraction (%%):", lab[i]);
    for(int b = 1; b <= h->GetNbinsX(); b++){
      const double lo = h->GetBinLowEdge(b), hi = lo + h->GetBinWidth(b), y = 100.*h->GetBinContent(b), rs = sy->GetBinContent(b);
      if(y <= 0. || lo < ptMin - 1e-6 || hi > ptMax + 1e-6){ h->SetBinContent(b, -999.); h->SetBinError(b, 0.); continue; }
      h->SetBinContent(b, y); h->SetBinError(b, y*st->GetBinContent(b));
      TBox *bx = new TBox(lo, y*(1. - rs), hi, y*(1. + rs)); bx->SetFillColorAlpha(colBox, aBox); bx->SetLineColor(colBox); bx->Draw();
      if(nr) norm = TMath::Max(norm, nr->GetBinContent(b));
      printf("  %3.0f-%3.0f %.2f +- %.2f (stat) +- %.2f (syst)", lo, hi, y, y*st->GetBinContent(b), y*rs);
    }
    printf("   norm. %.1f%%\n", 100.*norm);
    styleH(h, hexData, markFilledCircle, 1.3); h->Draw("E1 X0 same");
    g.text(i, 0, 0.10, lab[i], ts);
    if(showNorm && norm > 0.) g.text(i, 0, 0.19, Form("norm. #pm%.1f%%", 100.*norm), ts2);
  }
  // jet definition at the data-free bottom of the 50-80% panel; no stat. / syst. legend (bars and boxes are implied, as in the results figures)
  g.at(1, 0)->cd();
  g.text(1, 0, 0.60, "anti-#it{k}_{T} #it{R} = 0.4 PF jets", ts2);
  g.text(1, 0, 0.69, "|#it{#eta}^{jet}| < 1.6", ts2);

  cv->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.058);
  t.SetTextAlign(21); t.DrawLatex(lm + (1. - lm - rm)/2., 0.025, "#it{p}_{T}^{jet} (GeV)");
  t.SetTextAngle(90); t.SetTextSize(0.064); t.DrawLatex(0.022, bm + (1. - bm - tm)/2., "#it{b}-jet fraction (%)");
  g.cmsLabel(cv, "Internal", "PbPb 1.72 nb^{-1}, pp 302.7 pb^{-1} (5.02 TeV)", 1.6);
  const TString oDir = "../../figures/fullChain_PF_MBcaloMatched/14_fileTag/";
  gSystem->mkdir(oDir, true);
  savePdfTight(cv, oDir + "results_bFraction_PF_MBcaloMatched_JEUppCorr" + fileTag + (showNorm ? "" : "_noNorm") + ".pdf");
}
