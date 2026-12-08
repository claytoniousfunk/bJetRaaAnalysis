// PbPb/pp inclusive jet pT SHAPE comparison, latest MinBias scans (both
// 2026-9-29, calo jets + manual JEC -- the newest matched pair of pp/PbPb
// MinBias files on disk as of this writing). PbPb broken out into the four
// coarse centrality classes (0-10/10-30/30-50/50-80%) via coarseCent.h,
// rather than a single 0-100% inclusive curve.
//
// SHAPE comparison: each curve (4 PbPb classes + pp) is independently scaled
// so its own integral above ptNormMin is 1. This asks purely about spectral
// shape, not relative yield -- there is no physical "PbPb/pp = 1" baseline
// for a per-event or per-binary-collision normalization here, so shape is
// the well-posed question.
//
// Top: shape-normalized dN/dp_{T} (density, log-y), one curve per class plus
// pp. Bottom: each PbPb class shape / pp shape, via ratioPanel.h.
//
// Usage: root -l -b -q 'plotJetPt_PbPbOverPP_latestMinBias.C'
// Run from: src/plots/jetPt/

#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/plotting/coarseCent.h"
#include "../../../headers/functions/divideByBinwidth.h"

const char *pbpbFile =
  "../../../rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_caloJets_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-29_ultraFineCentBins.root";
const char *ppFile =
  "../../../rootFiles/scanningOuput/pp/pp_MinBias_caloJets_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-29.root";

const char *jetHistBase = "h_inclRecoJetPt";
const char *ppJetHist   = "h_inclRecoJetPt";

const char *outDir  = "../../../figures/jetPt/";
const char *outName = "jetPt_PbPbOverPP_latestMinBias_coarseCent.pdf";

// Starts well above jetPtCut (20 GeV): the pp calo-jet raw spectrum in this
// scan is essentially empty below ~40 GeV (0 counts 30-35, 2531 in 35-40)
// while PbPb is fully turned on by 30 GeV, so anything below here is a
// threshold-mismatch artifact between the two scans, not physics.
const double plotPtMin = 50., plotPtMax = 300.;

// Above 100 GeV every coarse class (including 50-80%, the thinnest: 988 raw
// jets) and pp (2564 raw jets) have enough counts that the normalization
// isn't dominated by a handful of entries.
const double ptNormMin = 100.;

const int    NEdge = 15;
double       ptEdge[NEdge] = {
  20,30,40,50,60,70,80,90,100,120,140,160,200,250,300
};

static TH1D* buildShape(TH1D *raw, const char *name)
{
  TH1D *h = rebinTo(raw, NEdge-1, ptEdge, name);
  int b0 = h->FindBin(ptNormMin);
  double norm = h->Integral(b0, h->GetNbinsX()+1);
  if(norm <= 0.) return nullptr;
  h->Scale(1./norm);
  divideByBinwidth(h);
  return h;
}

void plotJetPt_PbPbOverPP_latestMinBias()
{
  initPlotStyle();
  gSystem->mkdir(outDir, kTRUE);

  TFile *fP = TFile::Open(pbpbFile);
  TFile *fp = TFile::Open(ppFile);
  if(!fP || fP->IsZombie()){ printf("ERROR: cannot open %s\n", pbpbFile); return; }
  if(!fp || fp->IsZombie()){ printf("ERROR: cannot open %s\n", ppFile);   return; }

  // ---- pp reference shape ----
  TH1D *hpp0 = nullptr;
  fp->GetObject(ppJetHist, hpp0);
  if(!hpp0){ printf("ERROR: %s not found in pp file\n", ppJetHist); return; }
  TH1D *hpp = buildShape(hpp0, "hpp");
  if(!hpp){ printf("ERROR: pp has zero integral above %.0f GeV\n", ptNormMin); return; }
  styleH(hpp, hexData, markFilledCircle, 1.0);

  // ---- PbPb coarse-class shapes ----
  const char *okabeCoarse[NCoarse] = { okabeHex[1], okabeHex[2], okabeHex[3], okabeHex[6] };
  const int   markCoarse[NCoarse]  = { markFilledSquare, markFilledDiamond,
                                        markOpenSquare, markCross };

  TH1D *hShape[NCoarse], *hRatio[NCoarse];
  for(int ci = 0; ci < NCoarse; ci++){
    TH1D *raw = coarseSum1(fP, jetHistBase, ci, "shape");
    if(!raw){ printf("WARNING: %s missing a slice for %s, skipping\n", jetHistBase, coarseLabel[ci]); hShape[ci]=nullptr; continue; }
    hShape[ci] = buildShape(raw, Form("hPbPb_%s", coarseTag[ci]));
    delete raw;
    if(!hShape[ci]){ printf("WARNING: %s has zero integral above %.0f GeV\n", coarseLabel[ci], ptNormMin); continue; }
    styleH(hShape[ci], okabeCoarse[ci], markCoarse[ci], 1.0);
    hRatio[ci] = makeRatio(hShape[ci], hpp, Form("hRatio_%s", coarseTag[ci]), RatioErr::kBoth);
    styleH(hRatio[ci], okabeCoarse[ci], markCoarse[ci], 1.0);
  }

  const double lm = 0.17;
  TCanvas *c = new TCanvas("cJetPtPbPbOverPP", "", 700, 800);
  TPad *pTop, *pBot;
  splitPads(pTop, pBot, 0.34, lm);

  pTop->SetLogy();
  pTop->cd();
  hpp->GetXaxis()->SetRangeUser(plotPtMin, plotPtMax);
  hpp->SetTitle("");
  hpp->GetYaxis()->SetTitle("shape-normalized  dN/dp_{T}  [GeV^{-1}]");
  hpp->GetYaxis()->SetTitleSize(0.050); hpp->GetYaxis()->SetTitleOffset(1.35);
  hpp->GetYaxis()->SetLabelSize(0.042);
  hpp->GetXaxis()->SetLabelSize(0.);

  double ymax = hpp->GetMaximum();
  for(int ci = 0; ci < NCoarse; ci++) if(hShape[ci]) ymax = TMath::Max(ymax, hShape[ci]->GetMaximum());
  hpp->SetMaximum(ymax * 3.);

  hpp->Draw("ep");
  for(int ci = 0; ci < NCoarse; ci++){
    if(!hShape[ci]) continue;
    hShape[ci]->GetXaxis()->SetRangeUser(plotPtMin, plotPtMax);
    hShape[ci]->Draw("ep same");
  }

  TLegend *leg = makeLegend(0.53, 0.60, 0.90, 0.88);
  leg->AddEntry(hpp, "pp MinBias", "lp");
  for(int ci = 0; ci < NCoarse; ci++)
    if(hShape[ci]) leg->AddEntry(hShape[ci], Form("PbPb %s", coarseLabel[ci]), "lp");
  leg->Draw();

  TLatex lat; lat.SetNDC(); lat.SetTextSize(0.038);
  lat.DrawLatex(0.20, 0.92, "5.02 TeV  anti-k_{T} R=0.4  (calo jets, manual JEC)");

  pBot->cd();
  // Fixed, tight range rather than ratioMax()'s auto-scale: the 50-60 GeV
  // bin for 0-10% (7.3) and 10-30% (2.3-3.1) are real -- the raw-yield rise
  // toward the jet threshold in central events -- but letting them set the
  // scale compresses the 0.8-1.4 band every other point sits in, which is
  // the region this panel is actually for. Those bins are still drawn,
  // clipped at the frame edge, per the convention in ratioPanel.h.
  const double ratioYMin = 0.5, ratioYMax = 2.2;
  hRatio[0]->SetMinimum(ratioYMin);
  hRatio[0]->SetMaximum(ratioYMax);
  hRatio[0]->GetXaxis()->SetRangeUser(plotPtMin, plotPtMax);
  styleRatioAxes(hRatio[0], "p_{T}^{jet} [GeV]  (JEC-corrected)", "PbPb / pp  (shape)");
  hRatio[0]->Draw("ep");
  for(int ci = 1; ci < NCoarse; ci++){
    if(!hRatio[ci]) continue;
    hRatio[ci]->GetXaxis()->SetRangeUser(plotPtMin, plotPtMax);
    hRatio[ci]->Draw("ep same");
  }
  TLine *one = unityLine(plotPtMin, plotPtMax);
  one->Draw();

  TString out = TString(outDir) + outName;
  savePdfTight(c, out);
  printf("Saved %s\n", out.Data());
}
