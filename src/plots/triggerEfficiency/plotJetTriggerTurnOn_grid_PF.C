// PF jet-trigger turn-on curves, pp and the four PbPb classes in one 1 x 5 row
// of shared-border panels, peripheral to central (pp, 50-80, 30-50, 10-30,
// 0-10%), with the inclusive chain's stitch switch points marked (AN figure,
// 2026-11-04; same layout as plotMuonTriggerEfficiency_grid_PF.C).
//
// The curves are those of deriveTriggerThresholds_PFJets.C (included; its
// makeCurve -- variable rebinning, plateau normalization, the flatness
// threshold and the floor + erf diagnostic -- is used unchanged, on the same
// inputs):
//   pp    RELATIVE   Jet80 | Jet60, Jet100 | Jet80 (no ungated pp reference)
//   PbPb  ABSOLUTE   Jet80, Jet100 against the calo-matched MinBias Part1 scan
// each divided by its own plateau, so the prescaled PbPb Jet80 (plateau ~0.45)
// and Jet100 share one axis.
//
// The switch points are the nominal stitch edges. Since 2026-11-17 (prescale stitch
// nominal) these are cntJ80Lo / cntJ100Lo of inclusiveJetsPerZSys_PF.C: where the
// event-count ratios of studyStitchByEventCount_PF.C are flat (2 sigma + 1%), at least
// the trigger turn-on edge, and in 0-10% at least 170 / 180 GeV. They are at or above
// the flatness thresholds of these curves (the spectrum-matched stitch used those:
// tsJ80Lo / tsJ100Lo, 115 140 145 115 120 / 140 155 155 140 140). The macro prints
// the threshold each curve gives beside the edge.
//
// Usage, from src/plots/triggerEfficiency/:
//   root -l -b -q 'plotJetTriggerTurnOn_grid_PF.C'
// Writes figures/triggerEfficiency/jetTriggerTurnOn_grid_PF.pdf
//   root -l -b -q 'plotJetTriggerTurnOn_grid_PF.C(true)'
// STUDY (2026-12-04, user): switch points at the 95%-of-plateau flatness
// threshold of each curve (thr[1], same test as the 98% one), the nominal edges
// drawn thin and dotted; a curve without a 95% threshold keeps its nominal edge.
// The flatness test lets abstaining (imprecise) bins and one point up to 4 sigma
// low through, which put 50-80% Jet100 at 80 GeV, inside its turn-on; so the
// switch is moved up until its own bin has precision and is within 2 sigma of
// 0.95 (sw95Edge).
// Writes ..._grid_PF_sw95.pdf. The chain does not read this.

#include "../../newFractionCalculation/deriveTriggerThresholds_PFJets.C"
#include "../../../headers/plotting/gridPads.h"
#include "TGraphErrors.h"

// nominal stitch edges, index pp, 0-10, 10-30, 30-50, 50-80%
const double swJ80[5]  = {115., 170., 145., 130., 120.};
const double swJ100[5] = {145., 180., 155., 150., 140.};

// first bin edge >= thr whose bin has precision (rel. error <= relErr) and is
// not more than nSigmaBelow under the target
static double sw95Edge(TH1D *h, double thr, double relErr)
{
  for(int b = h->FindBin(thr + 1e-6); b <= h->GetNbinsX(); b++){
    const double y = h->GetBinContent(b), e = h->GetBinError(b);
    if(y <= 0. || e <= 0. || e/y > relErr) continue;
    if((targets[1] - y)/e > nSigmaBelow) continue;
    return h->GetBinLowEdge(b);
  }
  return -1.;
}

static TGraphErrors* curveGraph(TH1D *h, double xLo, double xHi)
{
  TGraphErrors *g = new TGraphErrors();
  for(int b = 1; b <= h->GetNbinsX(); b++){
    const double x = h->GetBinCenter(b), y = h->GetBinContent(b), e = h->GetBinError(b);
    if(x < xLo || x > xHi || (y <= 0. && e <= 0.)) continue;
    const int n = g->GetN();
    g->SetPoint(n, x, y); g->SetPointError(n, 0.5*h->GetBinWidth(b), e);
  }
  return g;
}

void plotJetTriggerTurnOn_grid_PF(bool sw95 = false)
{
  initPlotStyle();
  const TString outDir = Form("%s/figures/triggerEfficiency/", repo);
  gSystem->mkdir(outDir, kTRUE);

  // ---- curves, exactly as deriveTriggerThresholds_PFJets.C builds them ----
  TFile *fpp60 = openOrFail(Form("%s/rootFiles/scanningOuput/pp/pp_HighEGJet_Jet60HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-6-16.root", repo));
  TFile *fpp80 = openOrFail(Form("%s/rootFiles/scanningOuput/pp/pp_HighEGJet_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-7-27.root", repo));
  TFile *f_MB  = openOrFail(Form("%s/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root", repo));
  if(!ok) return;

  // cv[k][0] = Jet80, [1] = Jet100; k = 0 pp, 1..4 = C1..C4
  Curve cv[5][2];
  cv[0][0] = makeCurve(getOrFail(fpp60, "h_leadJetPt_jet80", "a"), getOrFail(fpp60, "h_leadJetPt_jet60", "b"), trigs[1], true, "g_pp_J80");
  cv[0][1] = makeCurve(getOrFail(fpp80, "h_leadJetPt_jet100", "c"), getOrFail(fpp80, "h_leadJetPt_jet80", "d"), trigs[2], true, "g_pp_J100");
  for(int c = 1; c <= 4; c++){
    TH1D *all  = coarseSum1(f_MB, "h_leadJetPt_all",    c-1, Form("all%d", c));
    TH1D *j80  = coarseSum1(f_MB, "h_leadJetPt_jet80",  c-1, Form("j80%d", c));
    TH1D *j100 = coarseSum1(f_MB, "h_leadJetPt_jet100", c-1, Form("j100%d", c));
    if(!all || !j80 || !j100){ printf("ERROR: turn-on slices missing for %s\n", clsLabel[c]); return; }
    maxRelErrForFlat = jet80AbsRelErr;   // as the threshold macro does for the prescaled Jet80
    cv[c][0] = makeCurve(j80, all, trigs[1], true, Form("g_C%d_J80", c));
    maxRelErrForFlat = 0.05;
    cv[c][1] = makeCurve(j100, all, trigs[2], true, Form("g_C%d_J100", c));
  }
  if(!ok) return;

  // ---- check the drawn edges against the thresholds the curves give ----
  const char *sysName[5] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};
  printf("\n  %-7s  MinBias->Jet80 edge (flat / erf)   Jet80->Jet100 edge (flat / erf)   plateaus Jet80, Jet100\n", "");
  for(int k = 0; k < 5; k++)
    printf("  %-7s  %5.0f  (%5.0f / %5.0f)%s          %5.0f  (%5.0f / %5.0f)              %.3f, %.3f\n", sysName[k],
           swJ80[k], cv[k][0].weakTest ? -1. : cv[k][0].thr[0], cv[k][0].thrErf[0], cv[k][0].weakTest ? " weak" : "     ",
           swJ100[k], cv[k][1].weakTest ? -1. : cv[k][1].thr[0], cv[k][1].thrErf[0], cv[k][0].plateau, cv[k][1].plateau);

  // switch points drawn: nominal, or the 95%-of-plateau thresholds
  double sw80[5], sw100[5];
  for(int k = 0; k < 5; k++){
    sw80[k] = swJ80[k]; sw100[k] = swJ100[k];
    if(!sw95) continue;
    for(int t = 0; t < 2; t++){
      const double relErr = (k > 0 && t == 0) ? jet80AbsRelErr : 0.05;   // as makeCurve was run
      double e = (!cv[k][t].weakTest && cv[k][t].thr[1] > 0.) ? sw95Edge(cv[k][t].eff, cv[k][t].thr[1], relErr) : -1.;
      if(e > 0. && e != cv[k][t].thr[1])
        printf("  NOTE %s %s: flatness test gives %.0f, its bin is below 95%% -> %.0f GeV\n", sysName[k], t ? "Jet100" : "Jet80", cv[k][t].thr[1], e);
      if(e > 0.) (t ? sw100[k] : sw80[k]) = e;
      else printf("  NOTE %s %s: no 95%% threshold, nominal edge kept\n", sysName[k], t ? "Jet100" : "Jet80");
    }
  }
  if(sw95){
    printf("\n  95%% of plateau switch points (nominal), GeV\n  %-7s  MinBias->Jet80   Jet80->Jet100\n", "");
    for(int k = 0; k < 5; k++)
      printf("  %-7s  %5.0f (%3.0f)      %5.0f (%3.0f)\n", sysName[k], sw80[k], swJ80[k], sw100[k], swJ100[k]);
  }

  // ---- figure ----
  struct Col { int k; const char *label; };
  const std::vector<Col> cols = {{0, "pp"}, {4, "PbPb 50-80%"}, {3, "PbPb 30-50%"}, {2, "PbPb 10-30%"}, {1, "PbPb 0-10%"}};
  const int col[2] = {TColor::GetColor(okabeHex[5]), TColor::GetColor(okabeHex[1])};
  const int mk[2]  = {markFilledCircle, markFilledSquare};
  const double xLo = 40., xHi = 300., yMax = 1.45;

  TCanvas *c = new TCanvas("c_jetTurnOn", "", 2000, 720);
  GridPads g = makeGridPads(c, 5, 1, 0.065, 0.012, 0.17, 0.10);
  TGraphErrors *gLeg[2] = {}; TLine *swLeg = nullptr, *tgLeg = nullptr, *nomLeg = nullptr;
  for(int ix = 0; ix < (int)cols.size(); ix++){
    const int k = cols[ix].k;
    g.at(ix, 0)->cd();
    TH1F *fr = gPad->DrawFrame(xLo, 0., xHi, yMax);
    g.styleFrame(fr, ix, 0, 0.075);
    fr->GetXaxis()->SetLabelSize(0.075*g.padW(0)/g.padW(ix));   // same printed size in the narrow inner pads
    fr->GetXaxis()->SetNdivisions(503);

    TLine *one = new TLine(xLo, 1., xHi, 1.);
    one->SetLineStyle(3); one->SetLineWidth(2); one->SetLineColor(kGray + 1); one->Draw();
    const double tgt = sw95 ? targets[1] : targets[0];
    TLine *tg = new TLine(xLo, tgt, xHi, tgt);
    tg->SetLineStyle(2); tg->SetLineWidth(2); tg->SetLineColor(kGray + 1); tg->Draw();
    const double sw[2] = {sw80[k], sw100[k]};
    const double swNom[2] = {swJ80[k], swJ100[k]};
    for(int t = 0; t < 2 && sw95; t++){
      if(swNom[t] == sw[t]) continue;
      TLine *l = new TLine(swNom[t], 0., swNom[t], 1.08);
      l->SetLineStyle(3); l->SetLineWidth(2); l->SetLineColor(col[t]); l->Draw();
      if(!nomLeg) nomLeg = l;
    }
    for(int t = 0; t < 2; t++){
      TLine *l = new TLine(sw[t], 0., sw[t], 1.08);
      l->SetLineStyle(7); l->SetLineWidth(3); l->SetLineColor(col[t]); l->Draw();
      if(ix == 0 && t == 0) swLeg = l;
    }
    for(int t = 0; t < 2; t++){
      if(!cv[k][t].eff){ printf("ERROR: no curve for %s, trigger %d\n", cols[ix].label, t); return; }
      TGraphErrors *gr = curveGraph(cv[k][t].eff, xLo, xHi);
      gr->SetMarkerStyle(mk[t]); gr->SetMarkerSize(1.5);
      gr->SetMarkerColor(col[t]); gr->SetLineColor(col[t]); gr->SetLineWidth(2);
      gr->Draw("P same");
      if(ix == 0) gLeg[t] = gr;
    }
    if(ix == 0) tgLeg = tg;
    g.text(ix, 0, 0.10, cols[ix].label, 0.075);
    gPad->RedrawAxis();
  }

  // legends where the panels are empty: triggers in pp, lines in 0-10%, both
  // right of the turn-on and below the plateau
  g.at(0, 0)->cd();
  TLegend *leg = makeLegend(g.frameLeft(0) + 0.42, g.frameBottom(0) + 0.08, 0.98, g.frameBottom(0) + 0.32, 0.050*g.sizeScale());
  leg->AddEntry(gLeg[0], "Jet80", "pe");
  leg->AddEntry(gLeg[1], "Jet100", "pe");
  leg->Draw();
  g.at(4, 0)->cd();
  TLegend *leg2 = makeLegend(0.43, g.frameBottom(0) + 0.08, 0.93, g.frameBottom(0) + 0.30, 0.040*g.sizeScale());
  leg2->AddEntry(swLeg, sw95 ? "Switch point (95%)" : "Switch point", "l");
  if(sw95 && nomLeg) leg2->AddEntry(nomLeg, "Nominal switch point", "l");
  leg2->AddEntry(tgLeg, sw95 ? "95% of plateau" : "98% of plateau", "l");
  leg2->Draw();

  g.titles(c, "Leading jet #it{p}_{T} (GeV)", "Jet-trigger efficiency / plateau", 0.062, 0.018, 0.030);
  g.cmsLabel(c, "Internal", "PF jets,  |#it{#eta}^{jet}| < 1.6     #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.4);

  savePdfTight(c, outDir + (sw95 ? "jetTriggerTurnOn_grid_PF_sw95.pdf" : "jetTriggerTurnOn_grid_PF.pdf"));
}
