// Muon-tagged PF jet and tagging-muon kinematics, data vs MC, pp and the four
// PbPb classes side by side (2026-10-28, figures for the analysis note).
//
// PF version of plotMuTaggedJetKinematics_pp_caloJets_dataVsMC.C and
// plotTagMuonKinematics_pp_caloJets_dataVsMC.C (pp calo only), in one macro
// because the jet and muon figures share the five-panel layout. Every input is
// a trigger-gated (evtTriggerDecision) muon-tagged 2D map against the jet pT,
// booked identically by the four scans:
//
//   quantity        data (pp; PbPb + "_C<s>")                              MC (PYTHIA; P+H)
//   jet pT, eta     h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn   same name; P+H + "_C<s>"
//   jet phi         h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn   same name; P+H + "_C<s>"
//   muon pT         h_mupt_recoJetPt_inclRecoMuonTag_triggerOn     + "_allJets_T0"; P+H "_allJets_C<s>T0"
//   muon eta        h_mueta_recoJetPt_inclRecoMuonTag_triggerOn    (same suffixes)
//   ptRel           h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn  (same suffixes)
//   dR(mu, jet)     h_muJetDr_recoJetPt                            (same suffixes)
//
// allJets = every tagged jet whatever its flavor (it equals the sum of the
// eight flavor maps), T0 = nominal jet pT (T1-T3 are the JER / JEU variants).
// The jet maps carry no flavor index in MC. PbPb classes are sums of the
// ultraFine 5% slices (coarseCent.h: 0-10 = 1-2, 10-30 = 3-6, 30-50 = 7-10,
// 50-80 = 11-16), in data and P+H alike.
//
// SHAPES ONLY: the MC carries pThat cross-section weights with no counterpart in
// the data counts, so each distribution is normalized to unit area over its
// drawn range:
//   jet pT   over [ptMin, 500] GeV (P+H is pThat > 30, PYTHIA pThat > 15;
//            starting at 80 GeV keeps the pThat sculpting out)
//   others   for tagged jets with pT >= ptMin (overflow included), and in the
//            jet-pT windows 80-100 and 120-150 GeV for the muon quantities.
// Means are taken from the unrebinned projection within the drawn range.
//
// Layout: five panels in a row (pp, 50-80, 30-50, 10-30, 0-10%), shared y axis,
// data / MC below on a linear axis with the MC statistical band around 1. Log y
// only for the jet-pT spectrum.
//
// Usage: root -l -b -q 'plotMuTaggedKinematics_PF_dataVsMC.C'
// Run from: src/plots/jetPt/

#include <cmath>
#include <vector>
#include "TMath.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TH2D.h"
#include "TFile.h"
#include "TPad.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TSystem.h"
#include "../../../headers/functions/divideByBinwidth.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/plotting/coarseCent.h"

const char *ppDataFile = "../../../rootFiles/scanningOuput/pp/"
  "pp_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-27.root";
const char *ppMCFile = "../../../rootFiles/scanningOuput/PYTHIA/"
  "PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-27.root";
const char *pbDataFile = "../../../rootFiles/scanningOuput/PbPb/"
  "PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-27_ultraFineCentBins.root";
const char *pbMCFile = "../../../rootFiles/scanningOuput/PYTHIAHYDJET/"
  "PYTHIAHYDJET_manualJEC_DiJet_pThat-30_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-10-26_ultraFineCentBins.root";

const char *outDir = "../../../figures/kinematics/PF_dataVsMC/";

const double ptMin = 80., ptMax = 500.;
const double winLo[] = {ptMin, 80., 120.};
const double winHi[] = {-1.,  100., 150.};   // -1: no upper limit, overflow included
const int    NWin    = 3;

// ---- systems, in figure order: peripheral to central ----------------------
const int NSys = 5;
struct Sys { const char *label, *dataLabel, *mcLabel; bool pbpb; int ci; };
const Sys sysDef[NSys] = {
  {"pp",          "pp data",   "PYTHIA",        false, -1},
  {"PbPb 50-80%", "PbPb data", "PYTHIA+HYDJET", true,   3},
  {"PbPb 30-50%", "PbPb data", "PYTHIA+HYDJET", true,   2},
  {"PbPb 10-30%", "PbPb data", "PYTHIA+HYDJET", true,   1},
  {"PbPb 0-10%",  "PbPb data", "PYTHIA+HYDJET", true,   0},
};

// ---- binnings (every edge on the scans' grid) -----------------------------
const double edgeJetPt[] = {80, 90, 100, 110, 120, 135, 150, 175, 200, 250, 300, 400, 500};  // 5 GeV grid
const double edgeMuPt[]  = {15, 17, 19, 21, 23, 25, 28, 31, 35, 40, 45, 50, 60, 80, 100};    // 1 GeV grid

struct Obs {
  const char *tag;
  const char *base;      // data map name (pp); suffixes added per file
  bool  ptOnX;           // jet pT on the map's x axis (jet maps) or y axis (muon maps)
  bool  muonMap;         // MC suffix _allJets_T0 / _allJets_C<s>T0
  bool  isJetPt;         // project onto the jet-pT axis itself
  const char *xTitle, *yTitle;
  double xMin, xMax;
  int    rebin;          // fixed factor; 0 = edges below
  const double *edges; int nEdges;
  bool   logY, windows, hideLastX, hideFirstX;   // hide x labels that fall on a seam
  double rLo, rHi;
};

const Obs obsDef[] = {
  {"jetPt",  "h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn", true, false, true,
   "#it{p}_{T}^{jet} [GeV]", "1/#it{N} d#it{N}/d#it{p}_{T}^{jet} [GeV^{-1}]", 80., 500., 0,
   edgeJetPt, sizeof(edgeJetPt)/sizeof(double) - 1, true, false, true, false, 0.0, 2.0},
  {"jetEta", "h_inclRecoJetPt_inclRecoJetEta_inclRecoMuonTag_triggerOn", true, false, false,
   "#it{#eta}^{jet}", "1/#it{N} d#it{N}/d#it{#eta}^{jet}", -1.6, 1.6, 10, nullptr, 0, false, false, false, false, 0.5, 1.5},  // 0.02 -> 0.2
  {"jetPhi", "h_inclRecoJetPt_inclRecoJetPhi_inclRecoMuonTag_triggerOn", true, false, false,
   "#it{#phi}^{jet}", "1/#it{N} d#it{N}/d#it{#phi}^{jet}", -TMath::Pi(), TMath::Pi(), 5, nullptr, 0, false, false, false, false, 0.5, 1.5}, // 20 bins
  {"tagMuonPt", "h_mupt_recoJetPt_inclRecoMuonTag_triggerOn", false, true, false,
   "#it{p}_{T}^{#mu} [GeV]", "1/#it{N} d#it{N}/d#it{p}_{T}^{#mu} [GeV^{-1}]", 15., 100., 0,
   edgeMuPt, sizeof(edgeMuPt)/sizeof(double) - 1, false, true, true, false, 0.0, 2.0},
  {"tagMuonEta", "h_mueta_recoJetPt_inclRecoMuonTag_triggerOn", false, true, false,
   "#it{#eta}^{#mu}", "1/#it{N} d#it{N}/d#it{#eta}^{#mu}", -1.8, 1.8, 10, nullptr, 0, false, true, false, false, 0.5, 1.5},  // 0.02 -> 0.2; |eta| > 1.8 is empty
  {"tagMuonJetDr", "h_muJetDr_recoJetPt", false, true, false,
   "#Delta#it{R}(#mu, jet)", "1/#it{N} d#it{N}/d#Delta#it{R}", 0., 0.4, 8, nullptr, 0, false, true, true, true, 0.5, 1.5},  // 0.0025 -> 0.02
  {"tagMuonPtRel", "h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn", false, true, false,
   "#it{p}_{T}^{rel} [GeV]", "1/#it{N} d#it{N}/d#it{p}_{T}^{rel} [GeV^{-1}]", 0., 5., 0,
   edge_ptRel_0to5, nEdge_ptRel_0to5, false, true, true, true, 0.5, 1.5},
};
const int NObs = sizeof(obsDef)/sizeof(Obs);

// ---- input -----------------------------------------------------------------
TFile *fIn[2][2];   // [pp, PbPb][data, MC]

static TString histName(const Obs &o, bool mc, bool pbpb, int slice)
{
  TString n = o.base;
  if(!mc)  return pbpb ? TString(Form("%s_C%d", o.base, slice)) : n;
  if(o.muonMap) return pbpb ? TString(Form("%s_allJets_C%dT0", o.base, slice)) : TString(Form("%s_allJets_T0", o.base));
  return pbpb ? TString(Form("%s_C%d", o.base, slice)) : n;
}

// the map for one system, PbPb summed over the class's slices; nullptr if any is missing
static TH2D* getMap(const Obs &o, int is, bool mc)
{
  const Sys &s = sysDef[is];
  TFile *f = fIn[s.pbpb][mc];
  int lo = s.pbpb ? coarseSliceLo[s.ci] : 0, hi = s.pbpb ? coarseSliceHi[s.ci] : 0;
  TH2D *sum = nullptr;
  for(int sl = lo; sl <= hi; sl++){
    TString n = histName(o, mc, s.pbpb, sl);
    TH2D *h = nullptr; f->GetObject(n, h);
    if(!h){ printf("ERROR: %s missing in %s\n", n.Data(), f->GetName()); delete sum; return nullptr; }
    if(!sum){ sum = (TH2D*) h->Clone(Form("map_%s_%d_%d", o.tag, is, (int)mc)); sum->SetDirectory(nullptr); }
    else sum->Add(h);
  }
  return sum;
}

struct Summary { double mean = 0., n = 0., nEff = 0.; };

// Projection for jets with ptLo <= pT < ptHi (ptHi < 0: overflow included),
// normalized to unit area over [xMin, xMax] and divided by the bin width.
static TH1D* project(const Obs &o, int is, bool mc, double ptLo, double ptHi, Summary &s)
{
  TH2D *H = getMap(o, is, mc);
  if(!H) return nullptr;
  TString nm = Form("p_%s_%d_%d_%.0f_%.0f", o.tag, is, (int)mc, ptLo, ptHi);
  TH1D *p = nullptr;
  if(o.isJetPt) p = H->ProjectionX(nm, 0, -1);
  else{
    TAxis *a = o.ptOnX ? H->GetXaxis() : H->GetYaxis();
    int b1 = a->FindBin(ptLo + 1e-6);
    int b2 = ptHi > 0. ? a->FindBin(ptHi - 1e-6) : a->GetNbins() + 1;
    if(fabs(a->GetBinLowEdge(b1) - ptLo) > 1e-6 || (ptHi > 0. && fabs(a->GetBinUpEdge(b2) - ptHi) > 1e-6)){
      printf("ERROR: %s jet pT %.0f-%.0f not on bin edges\n", o.tag, ptLo, ptHi); delete H; return nullptr;
    }
    p = o.ptOnX ? H->ProjectionY(nm, b1, b2) : H->ProjectionX(nm, b1, b2);
  }
  p->SetDirectory(nullptr);
  delete H;

  p->GetXaxis()->SetRangeUser(o.xMin + 1e-6, o.xMax - 1e-6);
  s.mean = p->GetMean();
  p->GetXaxis()->SetRange(0, 0);

  TH1D *r = p;
  if(o.rebin > 0) p->Rebin(o.rebin);
  else{ r = rebinTo(p, o.nEdges, o.edges, Form("%s_r", nm.Data())); delete p; }

  int b1 = r->FindBin(o.xMin + 1e-6), b2 = r->FindBin(o.xMax - 1e-6);
  double e2 = 0.;
  for(int b = b1; b <= b2; b++) e2 += r->GetBinError(b)*r->GetBinError(b);
  s.n = r->Integral(b1, b2);
  s.nEff = e2 > 0. ? s.n*s.n/e2 : 0.;
  if(s.n <= 0.){ printf("ERROR: %s empty for system %d (%s)\n", o.tag, is, mc ? "MC" : "data"); delete r; return nullptr; }
  r->Scale(1./s.n);
  divideByBinwidth(r);
  return r;
}

// ---- five-panel figure -----------------------------------------------------
const double cW = 2000., cH = 860.;
const double LM = 0.075, RM = 0.012, TM = 0.085, BM = 0.135, topFrac = 0.66;
const int    fLab = 32, fText = 34;   // font-43 pixel sizes
const double tickPx = 14.;

static void styleFrameAxes(TH1F *fr, int ix, bool bottomRow, bool hideLastX, bool hideFirstX,
                           double padWpx, double padHpx, bool logY = false)
{
  for(TAxis *a : {fr->GetXaxis(), fr->GetYaxis()}){
    a->SetTitle(""); a->SetLabelFont(43); a->SetLabelSize(fLab); a->SetLabelOffset(0.012);
  }
  fr->GetXaxis()->SetNdivisions(505);
  fr->GetYaxis()->SetNdivisions(bottomRow ? 504 : 505);
  fr->GetXaxis()->SetTickLength(tickPx/padHpx);
  fr->GetYaxis()->SetTickLength(tickPx/padWpx);
  if(!bottomRow) fr->GetXaxis()->SetLabelSize(0);
  if(ix > 0)     fr->GetYaxis()->SetLabelSize(0);
  // labels sitting on a seam would be clipped by the pad edge: hide both
  if(bottomRow && ix < NSys - 1 && hideLastX) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);
  if(bottomRow && ix > 0 && hideFirstX)       fr->GetXaxis()->ChangeLabel(1, -1, 0.);
  // the pads meet with no margin, so a label on the seam is clipped: drop the
  // ratio's top label and, on a linear axis, the top row's bottom one
  if(bottomRow && ix == 0) fr->GetYaxis()->ChangeLabel(-1, -1, 0.);
  if(!bottomRow && ix == 0 && !logY) fr->GetYaxis()->ChangeLabel(1, -1, 0.);
}

struct PanelResult { double chi2 = 0.; int ndf = 0; };

static void drawFive(const Obs &o, TH1D *hD[NSys], TH1D *hM[NSys], const TString &selText,
                     const TString &outPath, PanelResult res[NSys])
{
  TCanvas *cv = new TCanvas(Form("cv_%s", hD[0]->GetName()), "", cW, cH);
  const double iw = (1. - LM - RM)/NSys, ih = 1. - TM - BM, yS = BM + ih*(1. - topFrac);

  // shared y range of the top row
  double ymax = 0., ymin = 1e30;
  for(int is = 0; is < NSys; is++){
    if(!hD[is] || !hM[is]) continue;
    for(int b = 1; b <= hD[is]->GetNbinsX(); b++){
      double x = hD[is]->GetBinCenter(b);
      if(x < o.xMin || x > o.xMax) continue;
      for(TH1D *h : {hD[is], hM[is]}){
        double v = h->GetBinContent(b);
        ymax = TMath::Max(ymax, v + h->GetBinError(b));
        if(v > 0.) ymin = TMath::Min(ymin, v);
      }
    }
  }
  double yLo = o.logY ? ymin*0.3 : 0., yHi = o.logY ? ymax*60. : ymax*1.85;

  const int cD = TColor::GetColor(hexData), cM = TColor::GetColor(hexMC);
  for(int is = 0; is < NSys; is++){
    double x1 = is == 0 ? 0. : LM + is*iw, x2 = is == NSys - 1 ? 1. : LM + (is + 1)*iw;
    double w = x2 - x1, lmP = is == 0 ? LM/w : 0., rmP = is == NSys - 1 ? RM/w : 0.;

    // ---- top ----
    cv->cd();
    TPad *pt = new TPad(Form("pt_%d", is), "", x1, yS, x2, 1.);
    pt->SetLeftMargin(lmP); pt->SetRightMargin(rmP); pt->SetTopMargin(TM/(1. - yS)); pt->SetBottomMargin(0.);
    pt->SetTicks(1, 1); if(o.logY) pt->SetLogy();
    pt->Draw(); pt->cd();
    TH1F *fr = pt->DrawFrame(o.xMin, yLo, o.xMax, yHi);
    styleFrameAxes(fr, is, false, o.hideLastX, o.hideFirstX, w*cW, (1. - yS)*cH, o.logY);
    fr->Draw("AXIS");

    TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(fText); la.SetTextAlign(33);
    const double fx = 1. - rmP - 0.05*(1. - lmP - rmP), fyTop = 1. - TM/(1. - yS) - 0.05;
    la.DrawLatex(fx, fyTop, sysDef[is].label);

    if(hD[is] && hM[is]){
      TH1D *band = (TH1D*) hM[is]->Clone(Form("%s_band", hM[is]->GetName()));
      band->SetDirectory(nullptr);
      styleLine(band, hexMC, 3);
      band->SetFillColorAlpha(cM, 0.30); band->SetFillStyle(1001);
      styleLine(hM[is], hexMC, 3);
      styleH(hD[is], hexData, markFilledCircle, 1.5);
      hD[is]->SetLineWidth(2);
      band->Draw("E2 same");
      hM[is]->Draw("HIST same ][");
      hD[is]->Draw("E1 X0 same");

      if(is <= 1){
        TLegend *leg = new TLegend(1. - rmP - 0.97*(1. - lmP - rmP), 0.60, fx, fyTop - 0.09);
        leg->SetMargin(0.20);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(fLab);
        leg->AddEntry(hD[is], sysDef[is].dataLabel, "pe");
        leg->AddEntry(band, sysDef[is].mcLabel, "lf");
        leg->Draw();
      }
    }
    pt->RedrawAxis();

    // ---- ratio ----
    cv->cd();
    TPad *pb = new TPad(Form("pb_%d", is), "", x1, 0., x2, yS);
    pb->SetLeftMargin(lmP); pb->SetRightMargin(rmP); pb->SetTopMargin(0.); pb->SetBottomMargin(BM/yS);
    pb->SetTicks(1, 1);
    pb->Draw(); pb->cd();
    TH1F *fb = pb->DrawFrame(o.xMin, o.rLo, o.xMax, o.rHi);
    styleFrameAxes(fb, is, true, o.hideLastX, o.hideFirstX, w*cW, yS*cH);
    fb->Draw("AXIS");
    if(hD[is] && hM[is]){
      TH1D *mBand = (TH1D*) hM[is]->Clone(Form("%s_rband", hM[is]->GetName()));
      mBand->SetDirectory(nullptr);
      for(int b = 0; b <= mBand->GetNbinsX() + 1; b++){
        double m = hM[is]->GetBinContent(b);
        mBand->SetBinContent(b, m > 0. ? 1. : kAbsent);
        mBand->SetBinError(b, m > 0. ? hM[is]->GetBinError(b)/m : 0.);
      }
      mBand->SetFillColorAlpha(cM, 0.30); mBand->SetFillStyle(1001); mBand->SetLineWidth(0); mBand->SetMarkerSize(0);
      mBand->Draw("E2 same");
      unityLine(o.xMin, o.xMax)->Draw();
      TH1D *r = makeRatio(hD[is], hM[is], Form("%s_ratio", hD[is]->GetName()), RatioErr::kNumerator);
      styleH(r, hexData, markFilledCircle, 1.5);
      r->Draw("E1 X0 same");

      for(int b = 1; b <= r->GetNbinsX(); b++){
        double x = r->GetBinCenter(b);
        if(x < o.xMin || x > o.xMax || r->GetBinContent(b) == kAbsent) continue;
        double e = hypot(r->GetBinError(b), mBand->GetBinError(b)*r->GetBinContent(b));
        if(e <= 0.) continue;
        res[is].chi2 += pow((r->GetBinContent(b) - 1.)/e, 2); res[is].ndf++;
      }
    }
    pb->RedrawAxis();
  }

  // titles and header
  cv->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(43);
  t.SetTextSize(fText + 2); t.SetTextAlign(31); t.DrawLatex(1. - RM, 0.018, o.xTitle);
  t.SetTextAngle(90); t.SetTextAlign(33);
  t.DrawLatex(0.004, 1. - TM, o.yTitle);
  t.SetTextAlign(23); t.DrawLatex(0.004, yS - 0.5*(yS - BM), "Data / MC");
  t.SetTextAngle(0); t.SetTextAlign(11);
  t.SetTextFont(63); t.SetTextSize(fText + 4); t.DrawLatex(LM, 1. - TM + 0.022, "CMS Internal");
  t.SetTextFont(43); t.SetTextSize(fText); t.SetTextAlign(31);
  t.DrawLatex(1. - RM, 1. - TM + 0.022, selText);

  savePdfTight(cv, outPath);
  delete cv;
}

void plotMuTaggedKinematics_PF_dataVsMC()
{
  initPlotStyle();
  gSystem->mkdir(outDir, kTRUE);
  const char *fn[2][2] = {{ppDataFile, ppMCFile}, {pbDataFile, pbMCFile}};
  for(int a = 0; a < 2; a++) for(int b = 0; b < 2; b++){
    fIn[a][b] = TFile::Open(fn[a][b]);
    if(!fIn[a][b] || fIn[a][b]->IsZombie()){ printf("ERROR: cannot open %s\n", fn[a][b]); return; }
  }

  const TString common = "5.02 TeV,  #mu-tagged PF jets #it{R} = 0.4,  #it{p}_{T}^{#mu} > 15 GeV";

  for(int io = 0; io < NObs; io++){
    const Obs &o = obsDef[io];
    for(int iw = 0; iw < (o.windows ? NWin : 1); iw++){
      double lo = winLo[iw], hi = winHi[iw];
      TH1D *hD[NSys] = {nullptr}, *hM[NSys] = {nullptr};
      Summary sD[NSys], sM[NSys];
      for(int is = 0; is < NSys; is++){
        hD[is] = project(o, is, false, lo, hi, sD[is]);
        hM[is] = project(o, is, true,  lo, hi, sM[is]);
      }
      if(!hD[0]){ printf("ERROR: %s: no pp data, skipped\n", o.tag); continue; }

      TString sel = o.isJetPt ? TString(Form("unit area over %.0f < #it{p}_{T}^{jet} < %.0f GeV", ptMin, ptMax))
                  : hi < 0. ? TString(Form("#it{p}_{T}^{jet} > %.0f GeV", lo))
                            : TString(Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", lo, hi));
      TString wTag = o.isJetPt || hi < 0. ? TString(Form("_jetPt%.0f", lo)) + (o.isJetPt ? "-500" : "plus")
                                          : TString(Form("_jetPt%.0f-%.0f", lo, hi));
      TString out = Form("%s%s%s_PF_dataVsMC.pdf", outDir, o.tag, wTag.Data());
      PanelResult res[NSys];
      drawFive(o, hD, hM, o.isJetPt ? common : common + ",  " + sel, out, res);   // jet pT: no range in the header (2026-11-23)

      // ---- summary ----
      printf("\n==== %s, %s\n", o.tag, sel.Data());
      printf("  %-12s %10s %10s %8s %9s %9s %9s\n", "system", "mean data", "mean MC", "D/M", "Neff data", "Neff MC", "chi2/ndf");
      for(int is = 0; is < NSys; is++){
        if(!hD[is] || !hM[is]) continue;
        printf("  %-12s %10.4f %10.4f %8.3f %9.0f %9.0f %6.1f/%d\n", sysDef[is].label, sD[is].mean, sM[is].mean,
               sM[is].mean != 0. ? sD[is].mean/sM[is].mean : -1., sD[is].nEff, sM[is].nEff, res[is].chi2, res[is].ndf);
      }
      printf("  data/MC per bin (x low edge: pp | 50-80 | 30-50 | 10-30 | 0-10)\n");
      for(int b = 1; b <= hD[0]->GetNbinsX(); b++){
        double x = hD[0]->GetBinCenter(b);
        if(x < o.xMin || x > o.xMax) continue;
        printf("  %7.3f", hD[0]->GetXaxis()->GetBinLowEdge(b));
        for(int is = 0; is < NSys; is++){
          if(!hD[is] || !hM[is] || hM[is]->GetBinContent(b) <= 0.){ printf("  %12s", "-"); continue; }
          double v = hD[is]->GetBinContent(b)/hM[is]->GetBinContent(b);
          double e = v*hypot(hD[is]->GetBinContent(b) > 0. ? hD[is]->GetBinError(b)/hD[is]->GetBinContent(b) : 0.,
                             hM[is]->GetBinError(b)/hM[is]->GetBinContent(b));
          printf("  %5.2f+-%-5.2f", v, e);
        }
        printf("\n");
      }
    }
  }
  printf("\nfigures in %s\n", outDir);
}
