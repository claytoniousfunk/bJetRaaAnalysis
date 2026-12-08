// Per-event pT spectrum comparison: manually clustered, tower-background-
// subtracted calo jets vs the in-forest akPu4Calo jets, same scan.
//
// INPUT. h_fastJetPt_PF_JEC_bkgSub_RC -- real anti-kT R=0.4 clustering on calo
// towers (em->nTower/towEt/towEta/towPhi in PbPb_caloTowerAnalyzer.C, NOT PF
// candidates -- despite the "PF" left in the histogram name from the shared
// pfCandAnalyzer code this was copied from), random-cone background subtracted
// via the bkgMapOverride tower map, then JEC'd -- against h_inclRecoJetPt (the
// forest's own akPu4Calo jets, already carrying the forest's built-in JEC, see
// plotCaloVsPF_RCP.C and the "Forest calo jets get the PF JEC" note).
//
// h_fastJetPt_PFCs_JEC in this same file is NOT the tower jets: it is a
// retained PF-candidate side comparison, kept unchanged from the original
// pfCandAnalyzer code so the two clustering inputs can be run side by side
// (see the source comment above the PFCs block in PbPb_caloTowerAnalyzer.C).
//
// h_fastJetPt_PF_JEC_bkgSub_RC was entirely empty (0 entries, every centrality
// slice) before commit aa709a7b: doJetTrkMaxFilter was applied against a
// trackMaxPt that is structurally always 0 for towers (they carry no
// charged-track info), so it rejected every tower jet. Fixed 2026-09-29 --
// confirm the input file's provenance postdates that fix before trusting this
// macro's output.
//
// Both histograms are ungated (not in the trigger-gated list in CLAUDE.md), so
// the per-event denominator is h_vz, not h_vz_triggerOn (see coarseCent.h).
// Both jet collections are read from the SAME events in this file, so h_vz is
// the same for numerator and denominator -- the ratio panel is therefore just
// h_manual / h_forest, unaffected by the per-event normalisation itself; what
// it buys is a physically meaningful y-axis instead of two curves each pinned
// to its own window integral.
//
// The two floors differ (manual clustering reaches 20 GeV, forest starts at
// 30-35 in this scan generation); the visible window here starts at 50 GeV,
// above both floors, and variable bins widen with pT to keep the 50-80% class
// populated in the tail.
//
// STATISTICS. A single condor job segment has far fewer events than a merged
// scan -- expect large error bars and possibly empty bins in the peripheral
// classes. Rerun against the merged output once the full rescan lands.
//
// Usage: root -l -b -q 'plotCaloJetPt_manualVsForest.C("/path/to/file.root")'
// Run from: src/plots/jetPt/jetCollection/

#include "../../../../headers/plotting/coarseCent.h"
#include "../../../../headers/plotting/plotStyle.h"
#include "../../../../headers/plotting/ratioPanel.h"
#include "../../../../headers/functions/divideByBinwidth.h"

const char *manualBase = "h_fastJetPt_PF_JEC_bkgSub_RC";   // real tower clustering, RC bkg sub, JEC
const char *forestBase = "h_inclRecoJetPt";                // forest akPu4Calo, built-in JEC
const char *outDir     = "../../../../figures/jetCollection/";

const double edgePt[] = {50, 65, 85, 110, 150, 200};
const int    nEdgePt  = (int)(sizeof(edgePt)/sizeof(double)) - 1;

// class labels: inclusive (this scan's own C0) + the four coarse classes
const int    NClass = 5;
const char  *classLabel[NClass] = {"0-80% (incl.)", "0-10%", "10-30%", "30-50%", "50-80%"};
const char  *classTag[NClass]   = {"incl", "0to10pct", "10to30pct", "30to50pct", "50to80pct"};

// rebinned, per-event, bin-width-normalised spectrum
TH1D* perEventSpectrum(TFile *f, const char *base, int classIdx, const char *tag)
{
  TH1D *s = nullptr;
  double nEvt = 0.;
  if(classIdx == 0){
    TH1D *h0 = nullptr;
    f->GetObject(Form("%s_C0", base), h0);
    if(!h0) return nullptr;
    s = (TH1D*) h0->Clone(Form("raw_%s_%s", tag, base));
    s->SetDirectory(nullptr);
    TH1D *hvz = nullptr;
    f->GetObject("h_vz_C0", hvz);
    if(!hvz){ delete s; return nullptr; }
    nEvt = hvz->Integral();
  } else {
    s = coarseSum1(f, base, classIdx - 1, Form("%s_%s", tag, base));
    if(!s) return nullptr;
    nEvt = coarseEvents(f, classIdx - 1, "h_vz");
  }
  if(nEvt <= 0.){ delete s; return nullptr; }
  TH1D *r = rebinTo(s, nEdgePt, edgePt, Form("sh_%s_%s", tag, base));
  delete s;
  r->Scale(1./nEvt);
  divideByBinwidth(r);
  return r;
}

void plotOneClass(TFile *f, int classIdx)
{
  const char *tag = classTag[classIdx];

  TH1D *hManual = perEventSpectrum(f, manualBase, classIdx, "man");
  TH1D *hForest = perEventSpectrum(f, forestBase, classIdx, "for");
  if(!hManual || !hForest){
    printf("  %-14s: missing histograms, skipped\n", classLabel[classIdx]);
    return;
  }

  styleH(hForest, hexData,      markFilledCircle);
  styleH(hManual, hexCorrected, markFilledSquare);

  TH1D *ratio = makeRatio(hManual, hForest, Form("ratio_%s", tag), RatioErr::kBoth);
  styleH(ratio, okabeHex[0], markFilledCircle);

  // Computed here, before hForest->SetMaximum() below for the log-scale top
  // panel: TH1::GetMaximum() returns that explicit value on every later call,
  // not the real bin-content peak, and ratioMax() needs the real peak to
  // gauge which bins have a statistically meaningful denominator. Reading it
  // after the top panel's SetMaximum silently starved the ratio panel's
  // range -- every bin whose forest content sat below (inflated peak) *
  // minDenFrac got excluded from setting the scale, even when its own ratio
  // was large and well-measured, so points above the resulting range never
  // showed at all.
  double rmax = ratioMax(ratio, hForest, edgePt[0], edgePt[nEdgePt], 2.0);

  TCanvas *c = new TCanvas(Form("c_%s", tag), "", 800, 800);
  TPad *top, *bot;
  splitPads(top, bot, 0.34, 0.18);

  top->cd();
  top->SetLogy();
  double ymax = TMath::Max(hForest->GetMaximum(), hManual->GetMaximum());
  hForest->SetTitle("");
  hForest->GetXaxis()->SetRangeUser(edgePt[0], edgePt[nEdgePt]);
  hForest->GetXaxis()->SetLabelSize(0);
  hForest->GetYaxis()->SetTitle("(1/N_{evt}) dN/dp_{T} [GeV^{-1}]");
  hForest->GetYaxis()->SetTitleSize(0.055); hForest->GetYaxis()->SetLabelSize(0.048);
  hForest->GetYaxis()->SetTitleOffset(1.45);
  hForest->SetMinimum(ymax*3e-5); hForest->SetMaximum(ymax*3.);
  hForest->Draw("E");
  hManual->Draw("E same");

  TLegend *leg = makeLegend(0.42, 0.68, 0.88, 0.88, 0.040);
  leg->AddEntry(hForest, "forest akPu4Calo", "lp");
  leg->AddEntry(hManual, "manual anti-k_{T} R=0.4 on towers, RC bkg sub", "lp");
  leg->Draw();

  TLatex lat; lat.SetNDC(); lat.SetTextFont(42); lat.SetTextSize(0.045);
  lat.DrawLatex(0.22, 0.90, Form("PbPb MinBias, |#eta^{jet}| < 1.6, %s", classLabel[classIdx]));

  bot->cd();
  styleRatioAxes(ratio, "Jet p_{T} [GeV]", "manual / forest");
  ratio->GetXaxis()->SetRangeUser(edgePt[0], edgePt[nEdgePt]);
  ratio->SetMinimum(0.); ratio->SetMaximum(rmax*1.15);
  ratio->Draw("E");
  TLine *l = unityLine(edgePt[0], edgePt[nEdgePt]);
  l->Draw();
  ratio->Draw("E same");

  TString outFile = TString(outDir) + Form("caloJetPt_manualVsForest_%s.pdf", tag);
  savePdfTight(c, outFile);
  printf("  %-14s: saved %s\n", classLabel[classIdx], outFile.Data());

  delete c;
  delete hManual; delete hForest; delete ratio;
}

void plotCaloJetPt_manualVsForest(const char *path =
    "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/"
    "PbPb_MinBias_Part1_caloJets_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_"
    "sameEventPFClustering_pseudoJetCandPtMin-0.0_towers_etMin-0.30_etaCluster-3.0_"
    "bkgMapOverride_2026-9-29_ultraFineCentBins_partial.root")
{
  initPlotStyle();
  gSystem->mkdir(outDir, kTRUE);

  TFile *f = TFile::Open(path);
  if(!f || f->IsZombie()){ printf("ERROR: cannot open %s\n", path); return; }

  if(TNamed *p = (TNamed*) f->Get("provenance"))
    printf("provenance: %.200s...\n", p->GetTitle());
  else
    printf("no provenance TNamed in this file (pre-2026-09-09 scan)\n");

  for(int ci = 0; ci < NClass; ci++) plotOneClass(f, ci);

  printf("\nfigures in %s\n", outDir);
}
