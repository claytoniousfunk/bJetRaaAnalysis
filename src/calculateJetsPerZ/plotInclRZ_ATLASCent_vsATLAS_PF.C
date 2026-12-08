// Inclusive R_Z (PbPb / pp jets per N_Z, PF MBcaloMatched) against the ATLAS
// inclusive-jet R_AA of PLB 790 (2019) 108 (HEPData ins1673184, anti-kt R = 0.4,
// |y| < 2.8), one panel per centrality class, this / ATLAS below each. Created
// 2026-10-09 from plotBJetRZ_vsATLAS_PF.C's inclusive mode.
//
// mode "ATLAS" (default): 0-20 / 20-50 / 50-80%, the classes of the ATLAS b-jet
//        paper (arXiv:2204.13530). ATLAS = PLB 790 MERGED from its 10% classes,
//        headers/publishedData/ATLAS_inclJetRAA_PLB790_mergedCent.h
//        (tools/mergeATLAS_PLB790_RAA.py): <T_AA>-weighted class average -- a derived
//        quantity, ATLAS did not publish it. (Until 2026-10-09 the R = 0.2 points read
//        off that paper's Fig. 10; it has no HEPData record.)
// mode "10pct": the eight 10% classes, ATLAS = PLB 790 as published
//        (ATLAS_inclJetRAA_PLB790_10pct.h), the check without any merging.
//
// ours   rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_<cent>Cent_<trig>.root,
//        inclusiveJetsPerZSys_PF.C(true,"MBcaloMatched","","","<cent>","<trig>"),
//        cent = ATLAS, or 10pctA (0-40%) and 10pctB (40-80%): h_nom_PbPbOverPP_C<n>_atlas
//        (stat. bars) with h_sysRel_total_..._atlas (filled boxes), every source of
//        that macro, on the ATLAS edges moved to the 5 GeV grid (<= 3 GeV);
//        60-80 GeV drawn too (below the reported 80 GeV, reco floor 70; no
//        ratio there).
// ATLAS  stat. bars, sys. open boxes; T_AA (+) luminosity as the box at unity on the right.
// Ratio  per ATLAS bin. Where it spans several of our bins, ours is re-formed there
//        as sum PbPb / sum pp of the per-Z spectra (h_nom_C<n>_atlas, h_nom_pp_atlas;
//        stat. in quadrature) and its relative syst. is the content-weighted mean of
//        the bins' (fully correlated). Bars = our stat., filled boxes = our syst.,
//        blue band at unity = ATLAS syst. (their normalization not included).
//
// Not like for like beyond the classes: |eta| < 1.6 vs |y| < 2.8, N_Z vs <T_AA>.
// Layout in pixels (fonts of precision 3), so both modes share the text sizes.
//
// Usage, from src/calculateJetsPerZ/:
//   root -l -b -q 'plotInclRZ_ATLASCent_vsATLAS_PF.C("caloMatched")'
//   root -l -b -q 'plotInclRZ_ATLASCent_vsATLAS_PF.C("caloMatched","10pct")'
//   root -l -b -q 'plotInclRZ_ATLASCent_vsATLAS_PF.C("caloMatched","10pct","_normSep")'   our normalization as a box
//   root -l -b -q 'plotInclRZ_ATLASCent_vsATLAS_PF.C("caloMatched","10pct","_noFlatJEU_MBonly_noRecoFloor_normSep",true)'   coarse bins
// Output: figures/fullChain_PF_MBcaloMatched/08_PbPbBChain/inclRZ_{ATLASCent,10pct}_vsATLAS_inclRAA_<trig>.pdf

#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TBox.h"
#include "TLatex.h"
#include "TGraphAsymmErrors.h"
#include "TColor.h"
#include "TMath.h"
#include <vector>
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/publishedData/ATLAS_inclJetRAA_PLB790_mergedCent.h"
#include "../../headers/publishedData/ATLAS_inclJetRAA_PLB790_10pct.h"

struct AtlasPt { double lo, hi, raa, stat, sysHi, sysLo, norm; };
struct AtlasCls { TString label; std::vector<AtlasPt> pts; };

// the header arrays of one namespace -> per-class point lists
#define LOAD_ATLAS(NS, out) \
  for(int a = 0; a < NS::nCls; a++){ AtlasCls C; C.label = NS::clsLabel[a]; \
    for(int k = 0; k < NS::nPt[a]; k++) C.pts.push_back({NS::ptEdges[a][k], NS::ptEdges[a][k+1], NS::raa[a][k], NS::stat[a][k], \
      NS::sysHi[a][k], NS::sysLo[a][k], sqrt(pow(NS::normTAA[a][k], 2) + pow(NS::normLumi[a][k], 2))}); \
    out.push_back(C); }

// fileTag: suffix of the systematics files and the output (2026-10-20, user), e.g.
// "_normSep" (tools/dropSysSources.C asNorm: N_Z stat. and muon efficiency out of our
// boxes, drawn as our own normalization box at unity, left of the ATLAS one)
// coarse (2026-10-20, user: "rebin to reign in the stat fluctuations", for the _MBonly
// files): our bins merged to coarseEdges (on both grids, ours and ATLAS's within edgeTol)
// as sum PbPb / sum pp of the per-Z spectra, stat. in quadrature, syst. the PbPb-content-
// weighted mean (fully correlated, as in the ratio pad). The ATLAS points are merged
// into the same bins, weighted by our pp per-Z yield in each ATLAS bin (a stand-in for
// sigma_pp, which is the weight of a merged R_AA): R_AA, syst. and normalization as
// weighted means, stat. in quadrature; a coarse bin ATLAS does not cover fully gets no
// ATLAS point. _coarse in the output name.
const int nCoarse = 9;
const double coarseEdges[nCoarse + 1] = {60., 70., 80., 100., 125., 160., 200., 250., 400., 500.};
void plotInclRZ_ATLASCent_vsATLAS_PF(const char *trig = "caloMatched", TString mode = "ATLAS", TString fileTag = "", bool coarse = false){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const bool ten = mode == "10pct";
  if(!ten && mode != "ATLAS"){ printf("ERROR: mode is ATLAS or 10pct\n"); return; }
  const double xMin = 50., xMax = 650., yMax = 1.7, repMin = 80., rLo = 0.4, rHi = 1.3, edgeTol = 3.5;

  std::vector<AtlasCls> atlas;
  if(ten) { LOAD_ATLAS(atlasInclPLB790_10pct, atlas) } else { LOAD_ATLAS(atlasInclPLB790, atlas) }
  const int nCls = atlas.size();
  // our file and slot per class
  std::vector<TFile*> fOf; std::vector<int> slot;
  auto openSys = [&](const char *cent){
    TFile *f = TFile::Open(Form("%s/rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_%sCent_%s%s.root", repo, cent, trig, fileTag.Data()));
    if(!f || f->IsZombie()) printf("ERROR: run inclusiveJetsPerZSys_PF.C(true,\"MBcaloMatched\",\"\",\"\",\"%s\",\"%s\") first\n", cent, trig);
    return (f && !f->IsZombie()) ? f : nullptr;
  };
  if(ten){ TFile *A = openSys("10pctA"), *B = openSys("10pctB"); if(!A || !B) return;
           for(int a = 0; a < 8; a++){ fOf.push_back(a < 4 ? A : B); slot.push_back(a % 4 + 1); } }
  else   { TFile *F = openSys("ATLAS"); if(!F) return; for(int a = 0; a < 3; a++){ fOf.push_back(F); slot.push_back(a + 1); } }

  // ---- layout, pixels: columns of frames, each class a top pad and a ratio pad;
  //      rows share a border, only the bottom row carries the x labels (labP)
  const int nx = ten ? 4 : 3, ny = ten ? 2 : 1;
  const int lmP = 95, rmP = 22, tmP = 50, bmP = 45, frW = 430, topH = 380, ratH = 150, labP = 38;
  const int W = lmP + nx*frW + rmP, H = tmP + ny*(topH + ratH) + labP + bmP;
  auto rowTop = [&](int iy){ return tmP + iy*(topH + ratH); };
  initPlotStyle();
  const int colM = TColor::GetColor(hexCorrected), colA = TColor::GetColor(hexMC);
  const int fs = 22;   // axis label size, px
  TCanvas *cv = new TCanvas("cvAC", "", W, H);
  auto mkPad = [&](const char *name, int x0, int x1, int y0, int y1, int l, int r, int b, int t){   // px, from the top-left
    TPad *p = new TPad(name, "", double(x0)/W, 1. - double(y1)/H, double(x1)/W, 1. - double(y0)/H);
    p->SetLeftMargin(double(l)/(x1 - x0)); p->SetRightMargin(double(r)/(x1 - x0));
    p->SetBottomMargin(double(b)/(y1 - y0)); p->SetTopMargin(double(t)/(y1 - y0));
    p->SetTicks(1, 1); cv->cd(); p->Draw(); return p;
  };
  auto styleAx = [&](TH1F *fr, bool xLab, bool yLab, int nYdiv){
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(43); ax->SetLabelSize(fs); }
    fr->GetXaxis()->SetNdivisions(506); fr->GetYaxis()->SetNdivisions(nYdiv);
    fr->GetXaxis()->SetLabelOffset(0.03); fr->GetYaxis()->SetLabelOffset(0.012);
    if(!xLab) fr->GetXaxis()->SetLabelSize(0.);
    if(!yLab) fr->GetYaxis()->SetLabelSize(0.);
  };

  TH1D *legM = nullptr; TGraphAsymmErrors *legA = nullptr;
  for(int a = 0; a < nCls; a++){
    const int ix = a % nx, iy = a / nx, c = slot[a];
    TFile *f = fOf[a];
    TH1D *h = nullptr, *sy = nullptr, *aaS = nullptr, *ppS = nullptr;
    f->GetObject(Form("h_nom_PbPbOverPP_C%d_atlas", c), h); f->GetObject(Form("h_sysRel_total_PbPbOverPP_C%d_atlas", c), sy);
    f->GetObject(Form("h_nom_C%d_atlas", c), aaS); f->GetObject("h_nom_pp_atlas", ppS);
    if(!h || !sy || !aaS || !ppS){ printf("ERROR: %s missing\n", atlas[a].label.Data()); return; }
    if(coarse){
      TH1D *aaC = new TH1D(Form("aaC_%d", a), "", nCoarse, coarseEdges), *ppC = new TH1D(Form("ppC_%d", a), "", nCoarse, coarseEdges);
      TH1D *syC = new TH1D(Form("syC_%d", a), "", nCoarse, coarseEdges), *hC = new TH1D(Form("hC_%d", a), "", nCoarse, coarseEdges);
      std::vector<double> ws(nCoarse + 2, 0.);
      for(TH1D *x : {aaC, ppC, syC, hC}){ x->SetDirectory(nullptr); x->Sumw2(); }
      for(int i = 1; i <= aaS->GetNbinsX(); i++){
        const int j = aaC->FindBin(aaS->GetBinCenter(i)); if(j < 1 || j > nCoarse) continue;
        aaC->SetBinContent(j, aaC->GetBinContent(j) + aaS->GetBinContent(i)); aaC->SetBinError(j, hypot(aaC->GetBinError(j), aaS->GetBinError(i)));
        ppC->SetBinContent(j, ppC->GetBinContent(j) + ppS->GetBinContent(i)); ppC->SetBinError(j, hypot(ppC->GetBinError(j), ppS->GetBinError(i)));
        ws[j] += aaS->GetBinContent(i)*sy->GetBinContent(i);
      }
      for(int j = 1; j <= nCoarse; j++){
        const double nA = aaC->GetBinContent(j), nP = ppC->GetBinContent(j);
        if(nA <= 0. || nP <= 0.) continue;
        const double v = nA/nP;
        hC->SetBinContent(j, v); hC->SetBinError(j, v*sqrt(pow(aaC->GetBinError(j)/nA, 2) + pow(ppC->GetBinError(j)/nP, 2)));
        syC->SetBinContent(j, ws[j]/nA);
      }
      // ATLAS into the same bins, weighted by our pp per-Z yield over each ATLAS bin
      std::vector<AtlasPt> merged;
      for(int j = 1; j <= nCoarse; j++){
        const double lo = coarseEdges[j-1], hi = coarseEdges[j];
        double w = 0., r = 0., st2 = 0., sh = 0., sl = 0., nr = 0., cov = 0.;
        for(const AtlasPt &p : atlas[a].pts){
          if(p.lo < lo - edgeTol || p.hi > hi + edgeTol) continue;
          const double wk = ppS->Integral(ppS->FindBin(p.lo + edgeTol), ppS->FindBin(p.hi - edgeTol));
          if(wk <= 0.) continue;
          w += wk; r += wk*p.raa; st2 += pow(wk*p.stat, 2); sh += wk*p.sysHi; sl += wk*p.sysLo; nr += wk*p.norm; cov += p.hi - p.lo;
        }
        if(w <= 0. || fabs(cov - (hi - lo)) > 2.*edgeTol) continue;
        merged.push_back({lo, hi, r/w, sqrt(st2)/w, sh/w, sl/w, nr/w});
      }
      atlas[a].pts = merged;
      h = hC; sy = syC; aaS = aaC; ppS = ppC;   // the ratio pad re-forms from these
    }
    h = (TH1D*) h->Clone(Form("ours_%d", a)); h->SetDirectory(nullptr);
    styleH(h, hexCorrected, markFilledCircle, 1.3);
    // empty bins, and bins without statistics (rel. stat. > 50%: the high-pT end of the
    // MinBias-only files, _MBonly), are not drawn
    for(int i = 1; i <= h->GetNbinsX(); i++)
      if(h->GetBinContent(i) <= 0. || h->GetBinError(i) > 0.5*h->GetBinContent(i)){ h->SetBinContent(i, -999.); h->SetBinError(i, 0.); }

    const int x0 = lmP + ix*frW - (ix == 0 ? lmP : 0), x1 = lmP + (ix + 1)*frW + (ix == nx - 1 ? rmP : 0);
    const int yTop = rowTop(iy), lab = iy == ny - 1 ? labP : 0;
    const int l = ix == 0 ? lmP : 0, r = ix == nx - 1 ? rmP : 0;
    TPad *pt = mkPad(Form("pt_%d", a), x0, x1, yTop - (iy == 0 ? tmP : 0), yTop + topH, l, r, 0, iy == 0 ? tmP : 0);
    TPad *pr = mkPad(Form("pr_%d", a), x0, x1, yTop + topH, yTop + topH + ratH + lab, l, r, lab, 0);

    // ---- R_Z and R_AA
    pt->cd();
    TH1F *fr = gPad->DrawFrame(xMin, 0., xMax, yMax); styleAx(fr, false, ix == 0, 505);
    if(ix == 0) fr->GetYaxis()->ChangeLabel(1, -1, 0.);   // the "0" sits on the seam with the ratio pad
    TLine *one = new TLine(xMin, 1., xMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
    TGraphAsymmErrors *ga = new TGraphAsymmErrors();
    double nrm = 0.;
    for(const AtlasPt &p : atlas[a].pts){
      if(p.hi > xMax + 1e-6) continue;
      TBox *bx = new TBox(p.lo, p.raa - p.sysLo, p.hi, p.raa + p.sysHi);
      bx->SetFillStyle(0); bx->SetLineColor(colA); bx->SetLineWidth(2); bx->Draw();
      const int n = ga->GetN();
      ga->SetPoint(n, 0.5*(p.lo + p.hi), p.raa); ga->SetPointError(n, 0., 0., p.stat, p.stat);
      nrm += p.norm/p.raa;
    }
    nrm /= ga->GetN();   // relative, constant in pT to < 0.3%
    TBox *nb = new TBox(xMax - 18., 1. - nrm, xMax - 6., 1. + nrm);
    nb->SetFillColorAlpha(colA, 0.5); nb->SetLineColor(colA); nb->Draw();
    // ours: N_Z stat. (+) muon efficiency, flat in pT, when the file keeps it apart
    TH1D *hn = nullptr; f->GetObject(Form("h_normRel_total_PbPbOverPP_C%d_atlas", c), hn);
    if(hn){
      double nr = 0.; for(int i = 1; i <= hn->GetNbinsX() && nr <= 0.; i++) nr = hn->GetBinContent(i);
      TBox *mb = new TBox(xMax - 32., 1. - nr, xMax - 20., 1. + nr);
      mb->SetFillColorAlpha(colM, 0.5); mb->SetLineColor(colM); mb->Draw();
    }
    ga->SetMarkerStyle(markOpenSquare); ga->SetMarkerColor(colA); ga->SetLineColor(colA); ga->SetMarkerSize(1.3); ga->SetLineWidth(2);
    for(int i = 1; i <= h->GetNbinsX(); i++){
      const double y = h->GetBinContent(i), e = y*sy->GetBinContent(i); if(y <= 0.) continue;
      TBox *bx = new TBox(h->GetBinLowEdge(i), TMath::Max(0., y - e), h->GetBinLowEdge(i+1), TMath::Min(yMax, y + e));   // clipped to the frame
      bx->SetFillColorAlpha(colM, 0.30); bx->SetLineColor(colM); bx->Draw();
    }
    ga->Draw("P same");
    h->Draw("E1 X0 same");
    TLatex lb; lb.SetNDC(); lb.SetTextFont(43); lb.SetTextSize(30); lb.SetTextAlign(13);
    lb.DrawLatex(pt->GetLeftMargin() + 0.05, 1. - pt->GetTopMargin() - 0.05, atlas[a].label);
    if(a == 0){ legM = h; legA = ga; }

    // ---- this / ATLAS
    pr->cd();
    TH1F *fr2 = gPad->DrawFrame(xMin, rLo, xMax, rHi); styleAx(fr2, iy == ny - 1, ix == 0, 505);
    fr2->GetXaxis()->SetTickLength(0.03*topH/ratH);
    if(ix == 0 && iy < ny - 1) fr2->GetYaxis()->ChangeLabel(1, -1, 0.);   // the "0.4" sits on the seam with the row below
    TLine *one2 = new TLine(xMin, 1., xMax, 1.); one2->SetLineStyle(7); one2->SetLineColor(kGray+2); one2->Draw();
    TGraphAsymmErrors *gr = new TGraphAsymmErrors();
    for(const AtlasPt &p : atlas[a].pts){
      // our bins spanning [lo, hi] (edges within edgeTol); none -> no ratio
      int b1 = -1, b2 = -1;
      for(int i = 1; i <= h->GetNbinsX(); i++){
        if(fabs(h->GetBinLowEdge(i) - p.lo) < edgeTol) b1 = i;
        if(fabs(h->GetBinLowEdge(i+1) - p.hi) < edgeTol) b2 = i;
      }
      if(b1 < 0 || b2 < b1 || p.lo < repMin - edgeTol) continue;
      double nA = 0., nP = 0., eA2 = 0., eP2 = 0., ws = 0.;
      for(int i = b1; i <= b2; i++){
        nA += aaS->GetBinContent(i); eA2 += pow(aaS->GetBinError(i), 2);
        nP += ppS->GetBinContent(i); eP2 += pow(ppS->GetBinError(i), 2);
        ws += aaS->GetBinContent(i)*sy->GetBinContent(i);
      }
      if(nA <= 0. || nP <= 0. || h->GetBinContent(b1) < 0.) continue;
      const double v = nA/nP, ev = v*sqrt(eA2/(nA*nA) + eP2/(nP*nP)), es = ws/nA, y = p.raa, q = v/y;
      TBox *ba = new TBox(p.lo, y/(y + p.sysHi), p.hi, y/(y - p.sysLo));
      ba->SetFillColorAlpha(colA, 0.25); ba->SetLineWidth(0); ba->Draw();
      TBox *bm = new TBox(p.lo, TMath::Max(rLo, q*(1. - es)), p.hi, TMath::Min(rHi, q*(1. + es)));
      bm->SetFillColorAlpha(colM, 0.30); bm->SetLineColor(colM); bm->Draw();
      const int n = gr->GetN();
      gr->SetPoint(n, 0.5*(p.lo + p.hi), q); gr->SetPointError(n, 0., 0., ev/y, ev/y);
      printf("%-7s %3.0f-%3.0f GeV (ours %3.0f-%3.0f)  R_Z %.3f +- %.3f (stat) +- %.3f (syst)  ATLAS %.3f +- %.3f  ratio %.3f +- %.3f (syst)\n",
             atlas[a].label.Data(), p.lo, p.hi, h->GetBinLowEdge(b1), h->GetBinLowEdge(b2+1), v, ev, v*es, y, p.sysHi, q, q*es);
    }
    gr->SetMarkerStyle(markFilledCircle); gr->SetMarkerColor(colM); gr->SetLineColor(colM); gr->SetMarkerSize(1.3); gr->SetLineWidth(2);
    gr->Draw("P same");
  }

  // legend: first panel, right of its class label, above its data (< 0.75)
  cv->cd();
  const double lgX0 = double(lmP + 0.25*frW)/W, lgX1 = double(lmP + frW)/W, lgY1 = 1. - double(tmP + 20)/H, lgY0 = lgY1 - 75./H;
  TLegend *lg = new TLegend(lgX0, lgY0, lgX1, lgY1); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(19);
  // one entry per measurement: marker, stat. bar and syst. box together
  TH1D *lgM = (TH1D*) legM->Clone("lgM"); lgM->SetFillColorAlpha(colM, 0.30); lgM->SetFillStyle(1001);
  TGraphAsymmErrors *lgA = (TGraphAsymmErrors*) legA->Clone("lgA"); lgA->SetFillStyle(0); lgA->SetFillColor(0);
  lg->AddEntry(lgM, "Incl. #it{R}_{Z}, PF #it{R} = 0.4", "pef");
  lg->AddEntry(lgA, ten ? (coarse ? "ATLAS #it{R}_{AA}, #it{R} = 0.4, rebinned" : "ATLAS #it{R}_{AA}, #it{R} = 0.4") : "ATLAS #it{R}_{AA}, #it{R} = 0.4, merged", "pef");
  lg->Draw();

  TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(28);
  t.SetTextAlign(21); t.DrawLatex(double(lmP + nx*frW/2.)/W, 8./H, "#it{p}_{T}^{jet} [GeV]");
  t.SetTextAngle(90); t.SetTextAlign(21);
  for(int iy = 0; iy < ny; iy++){
    const int yTop = rowTop(iy);
    t.DrawLatex(30./W, 1. - (yTop + topH/2.)/H, "#it{R}_{Z} / #it{R}_{AA}");
    t.SetTextSize(22); t.DrawLatex(30./W, 1. - (yTop + topH + ratH/2.)/H, "this / ATLAS"); t.SetTextSize(28);
  }
  t.SetTextAngle(0); t.SetTextAlign(11);
  const double yL = 1. - (tmP - 12.)/H;
  t.SetTextFont(63); t.SetTextSize(28); t.DrawLatex(double(lmP)/W, yL, "CMS Internal");
  t.SetTextFont(43); t.SetTextSize(25); t.SetTextAlign(31); t.DrawLatex(1. - double(rmP)/W, yL, "#sqrt{#it{s}_{NN}} = 5.02 TeV");

  savePdfTight(cv, Form("%s/figures/fullChain_PF_MBcaloMatched/08_PbPbBChain/inclRZ_%s_vsATLAS_inclRAA_%s%s%s.pdf", repo, ten ? "10pct" : "ATLASCent", trig, fileTag.Data(), coarse ? "_coarse" : ""));
}
