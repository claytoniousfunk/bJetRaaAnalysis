// Extraction of the N_Z systematics of the jets per Z (2026-10-21): the three
// sources that come from the dimuon mass spectrum, per system (pp and the four
// coarse PbPb classes), computed exactly as inclusiveJetsPerZSys_PF.C does:
//
//   NZstat      1/sqrt(N_OS), N_OS = raw opposite-sign pairs in 60-120 GeV
//   zBkg        fraction of the window removed by OS - SS, bin by bin, UNSCALED
//               same sign, a bin with OS < SS removes only its own OS content
//               (sameSignFrac); PbPb bins summed over the class's 5% slices first
//   massWindow  N_Z(60-120) / N_Z(70-110) - 1 per system (the efficiency is one
//               number per class, so it cancels); correlated, ratios only:
//               (1 + d_PbPb)/(1 + d_pp) - 1
//
// The macro checks every value against the nominal systematics file and prints
// the difference. The muon efficiency (fourth N_Z source) has its own figure,
// src/muonReconstructionEfficiencyCalculator/plotMuonRecoEff_MC_vsCent.C.
//
// Drawing based on src/plots/dimuonMass/plotDimuonMass_sameSignSubtraction_coarseCent.C,
// which shows the k-scaled same-sign subtraction; here the same sign is unscaled,
// as in the systematic. Shared-border grid (gridPads.h), log y, 3 GeV bins, each
// system normalized to its own N_OS so the panels share one y axis.
//
// Inputs: the Z-count files of inclusiveJetsPerZSys_PF.C; the nominal (deck-chain)
//   inclusive systematics file for the check.
// Outputs: figures/systematics/NZ/NZSys_dimuonMass_PF.pdf (3x2 shared-border grid, CMS Internal)
//          figures/systematics/NZ/NZSys_values_PF.pdf     (the four sources per system and in PbPb/pp, CMS Internal)
// Usage: root -l -b -q plotNZSys_PF.C      (from src/systematics/)
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

namespace nzs {
const char *fPP   = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/pp/latest/pp_SingleMuon_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-5-4.root";
const char *fPbPb = "../../rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
const char *fSys  = "../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch.root";
const double zLo = 60., zHi = 120., altLo = 70., altHi = 110.;
const int    rebinBy = 3;
// inclusiveJetsPerZSys_PF.C muEff / muEffErr (pp, 0-10, 10-30, 30-50, 50-80)
const double muEff[5]    = {0.9708, 0.8627, 0.9069, 0.9856, 0.9778};
const double muEffErr[5] = {0.0077, 0.0350, 0.0347, 0.0151, 0.0105};   // studyMuonEffSF_binned.C (2026-10-21)

// the systematics macro's integral: FindBin(lo) .. FindBin(hi - 1e-6)
double cnt(TH1D *h, double lo, double hi){ return h->Integral(h->FindBin(lo), h->FindBin(hi - 1e-6)); }

double ssFrac(TH1D *os, TH1D *ss){
  const int bLo = os->FindBin(zLo + 1e-6), bHi = os->FindBin(zHi - 1e-6);
  double n = 0., removed = 0.;
  for(int b = bLo; b <= bHi; b++){
    const double o = os->GetBinContent(b), s = ss->GetBinContent(b);
    n += o; removed += TMath::Max(0., TMath::Min(s, o));
  }
  return n > 0. ? removed/n : 0.;
}

double fileVal(TFile *f, const char *src, const char *sys){
  // normalization first (h_normRel_*, tools/dropSysSources.C asNorm), then the band
  TH1D *h = (TH1D*) f->Get(Form("h_normRel_%s_%s_incl", src, sys));
  if(!h) h = (TH1D*) f->Get(Form("h_sysRel_%s_%s_incl", src, sys));
  return h ? h->GetBinContent(h->GetNbinsX()/2 + 1) : -1.;
}
} // namespace nzs

void plotNZSys_PF(){
  using namespace nzs;
  TFile *fp = TFile::Open(fPP), *fa = TFile::Open(fPbPb), *fs = TFile::Open(fSys);
  if(!fp || !fa || !fs || fp->IsZombie() || fa->IsZombie() || fs->IsZombie()){ printf("ERROR: input missing\n"); return; }

  TH1D *os[5], *ss[5];
  fp->GetObject("h_dimuonMass", os[0]); fp->GetObject("h_dimuonMass_sameSign", ss[0]);
  for(int ci = 0; ci < NCoarse; ci++){
    os[ci+1] = coarseSum1(fa, "h_dimuonMass", ci, "os");
    ss[ci+1] = coarseSum1(fa, "h_dimuonMass_sameSign", ci, "ss");
  }
  const char *lab[5] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  const char *sysT[5] = {"pp", "C1", "C2", "C3", "C4"};
  for(int i = 0; i < 5; i++) if(!os[i] || !ss[i]){ printf("ERROR: dimuon histograms missing for %s\n", lab[i]); return; }

  double nRaw[5], nzStat[5], zBkg[5], dWin[5], muRel[5];
  printf("\n%-12s %9s %8s | %7s %7s | %7s %7s | %8s | %7s %7s\n", "system", "N_OS", "N_SS", "NZstat", "(file)", "zBkg", "(file)", "dWindow", "muEff", "(file)");
  for(int i = 0; i < 5; i++){
    nRaw[i]   = cnt(os[i], zLo, zHi);
    nzStat[i] = 1./sqrt(nRaw[i]);
    zBkg[i]   = ssFrac(os[i], ss[i]);
    dWin[i]   = nRaw[i]/cnt(os[i], altLo, altHi) - 1.;
    muRel[i]  = 2.*muEffErr[i]/muEff[i];
    printf("%-12s %9.0f %8.0f | %6.2f%% %6.2f%% | %6.2f%% %6.2f%% | %7.2f%% | %6.2f%% %6.2f%%\n", lab[i], nRaw[i], cnt(ss[i], zLo, zHi),
           100.*nzStat[i], 100.*fileVal(fs, "NZstat", sysT[i]), 100.*zBkg[i], 100.*fileVal(fs, "zBkg", sysT[i]),
           100.*dWin[i], 100.*muRel[i], 100.*fileVal(fs, "muonEff", sysT[i]));
  }
  double rWin[5] = {0.};
  printf("\nmassWindow in PbPb/pp (correlated):");
  for(int i = 1; i < 5; i++){
    rWin[i] = fabs((1. + dWin[i])/(1. + dWin[0]) - 1.);
    printf("  %s %.2f%% (file %.2f%%)", lab[i], 100.*rWin[i], 100.*fileVal(fs, "massWindow", Form("PbPbOverPP_%s", sysT[i])));
  }
  printf("\n");

  initPlotStyle();
  gSystem->mkdir("../../figures/systematics/NZ", true);

  // ---- dimuon mass grid: shared borders, log y, each system per its own N_OS ------
  // (2026-10-21, user: log y for the SS points, panels merged, CMS Internal)
  TCanvas *c = new TCanvas("cNZ", "", 1500, 1000);
  GridPads g = makeGridPads(c, 3, 2, 0.085, 0.015, 0.095, 0.06);
  const double yLo = 3e-6, yHi = 1500.;
  const int colSS = TColor::GetColor(okabeHex[5]);
  TBox *box = new TBox(); box->SetFillColorAlpha(kGray, 0.35); box->SetLineWidth(0);
  TH1D *legO = nullptr, *legS = nullptr;
  const int order[5] = {0, 4, 3, 2, 1};   // pp, 50-80, 30-50, 10-30, 0-10 (user, 2026-10-21)
  for(int p = 0; p < 6; p++){
    const int ix = p % 3, iy = p / 3, i = p < 5 ? order[p] : 5;
    g.at(ix, iy)->cd(); gPad->SetLogy();
    TH1F *fr = gPad->DrawFrame(zLo, yLo, zHi, yHi); g.styleFrame(fr, ix, iy, 0.060);
    fr->GetXaxis()->SetNdivisions(506); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
    if(ix > 0 && g.bottom(iy)) fr->GetXaxis()->ChangeLabel(1, -1, 0.);   // "60" at the seam
    if(i == 5){   // legend panel, same frame so the bottom row keeps its axis
      TLegend *leg = makeLegend(g.frameLeft(ix) + 0.05, 0.56, 0.97, 0.86, 0.060*g.sizeScale());
      leg->AddEntry(legO, "opposite sign (OS)", "pe");
      leg->AddEntry(legS, "same sign (SS)", "pe");
      leg->AddEntry(box, "outside 70-110 GeV", "f");
      leg->Draw();
      g.text(ix, iy, 0.62, "tight #mu, #it{p}_{T}^{#mu} > 15 GeV, |#it{#eta}^{#mu}| < 2.4", 0.050);
      g.text(ix, iy, 0.71, "#it{N}_{Z}: OS pairs in 60-120 GeV", 0.050);
      gPad->RedrawAxis();
      continue;
    }
    TH1D *o = (TH1D*) os[i]->Rebin(rebinBy, Form("o_%d", i)); o->SetDirectory(nullptr);
    TH1D *s = (TH1D*) ss[i]->Rebin(rebinBy, Form("s_%d", i)); s->SetDirectory(nullptr);
    o->Scale(1./(rebinBy*nRaw[i])); s->Scale(1./(rebinBy*nRaw[i]));
    styleH(o, hexData, markFilledCircle, 1.3);
    styleH(s, okabeHex[5], markOpenSquare, 1.2);
    box->DrawBox(zLo, yLo, altLo, yHi);
    box->DrawBox(altHi, yLo, zHi, yHi);
    s->Draw("pe1 same"); o->Draw("pe1 same");
    gPad->RedrawAxis();
    if(i == 0){ legO = o; legS = s; }
    g.text(ix, iy, 0.10, lab[i], 0.066);
    // values, right-aligned at the frame's right edge
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextAlign(31); t.SetTextSize(0.050*g.sizeScale());
    const double xr = 1. - gPad->GetRightMargin() - 0.04, y0 = g.frameTop(iy);
    t.DrawLatex(xr, y0 - 0.09, Form("#it{N}_{OS} = %.0f", nRaw[i]));
    t.DrawLatex(xr, y0 - 0.16, Form("1/#sqrt{#it{N}_{OS}} = %.1f%%", 100.*nzStat[i]));
    t.DrawLatex(xr, y0 - 0.23, Form("SS / OS = %.1f%%", 100.*zBkg[i]));
    t.DrawLatex(xr, y0 - 0.30, Form("#it{N}_{60-120} / #it{N}_{70-110} = %.3f", 1. + dWin[i]));
  }
  g.titles(c, "#it{m}_{#mu#mu} (GeV)", "1/#it{N}_{OS} d#it{N}/d#it{m}_{#mu#mu} (GeV^{-1})", 0.036, 0.022, 0.025);
  g.cmsLabel(c, "Internal", "PbPb and pp, #sqrt{#it{s}_{NN}} = 5.02 TeV");
  savePdfTight(c, "../../figures/systematics/NZ/NZSys_dimuonMass_PF.pdf");

  // ---- the four sources, per system and in PbPb/pp -----------------------------
  // (2026-10-21, user: publication quality) two panels sharing the y axis and a
  // border, widths proportional to their categories: jets per N_Z (pp, 50-80 ..
  // 0-10) | PbPb/pp (50-80 .. 0-10). All four sources are the normalization box
  // since 2026-10-21 (user); the open circle is their quadrature sum, the box
  // drawn at unity on the results.
  const int NXL = 5, NXR = 4;
  const char *xlL[NXL] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  const char *xsL[NXL] = {"pp", "C4", "C3", "C2", "C1"};
  const char *xlR[NXR] = {"50-80%", "30-50%", "10-30%", "0-10%"};
  const char *xsR[NXR] = {"PbPbOverPP_C4", "PbPbOverPP_C3", "PbPbOverPP_C2", "PbPbOverPP_C1"};
  const char *src[4]  = {"NZstat", "muonEff", "zBkg", "massWindow"};
  const char *srcL[4] = {"#it{N}_{Z} statistics", "Muon efficiency", "Same-sign background", "Mass window"};
  const int   colI[4] = {1, 5, 3, 6};
  const int   mk[4]   = {markFilledCircle, markFilledSquare, markFilledDiamond, markCross};
  const double msz[4] = {1.6, 1.5, 2.1, 2.0};
  const double yMaxV = 15.;

  TCanvas *c2 = new TCanvas("cNZv", "", 1200, 750);
  const double lm = 0.085, rm = 0.015, bm = 0.13, tm = 0.075;
  const double xSplit = lm + (1. - lm - rm)*NXL/double(NXL + NXR);
  TPad *pL = new TPad("pNZL", "", 0., 0., xSplit, 1.), *pR = new TPad("pNZR", "", xSplit, 0., 1., 1.);
  pL->SetMargin(lm/xSplit, 0., bm, tm); pR->SetMargin(0., rm/(1. - xSplit), bm, tm);
  pL->Draw(); pR->Draw();
  TGraph *legG[4] = {nullptr}, *legN = nullptr;
  for(int side = 0; side < 2; side++){
    TPad *pd = side ? pR : pL; pd->cd(); pd->SetTicks(0, 1);
    const int nx = side ? NXR : NXL;
    const char **xl = side ? xlR : xlL, **xs = side ? xsR : xsL;
    TH1D *fr = new TH1D(Form("frNZ%d", side), "", nx, 0., nx); fr->SetDirectory(nullptr); fr->SetStats(0);
    for(int i = 0; i < nx; i++) fr->GetXaxis()->SetBinLabel(i+1, xl[i]);
    // text sizes as fractions of the canvas height, rescaled to each pad
    const double sc = 1./TMath::Min(1., pd->GetAbsWNDC()*c2->GetWw()/double(c2->GetWh()));
    fr->GetXaxis()->SetLabelSize(0.058*sc); fr->GetXaxis()->SetLabelOffset(0.012); fr->GetXaxis()->SetTickLength(0.);
    fr->GetYaxis()->SetLabelSize(side ? 0. : 0.045*sc); fr->GetYaxis()->SetNdivisions(506); fr->GetYaxis()->SetTickLength(0.012);
    fr->GetYaxis()->SetRangeUser(0., yMaxV); fr->SetMinimum(0.); fr->SetMaximum(yMaxV);
    fr->Draw("axis");
    TLatex hd; hd.SetNDC(); hd.SetTextFont(42); hd.SetTextSize(0.050*sc); hd.SetTextAlign(13);
    hd.DrawLatex(pd->GetLeftMargin() + 0.04, 1. - tm - 0.035, side ? "PbPb / pp" : "Jets per #it{N}_{Z}");
    for(int k = 0; k < 4; k++){
      TGraph *g = new TGraph();
      for(int i = 0; i < nx; i++){ const double v = fileVal(fs, src[k], xs[i]); if(v > 0.) g->SetPoint(g->GetN(), i + 0.5, 100.*v); }
      const int col = TColor::GetColor(okabeHex[colI[k]]);
      g->SetMarkerStyle(mk[k]); g->SetMarkerSize(msz[k]); g->SetMarkerColor(col); g->SetLineColor(col); g->SetLineWidth(3);
      if(g->GetN() > 0) g->Draw("p same");   // mass window: ratios only, empty on the left
      legG[k] = g;
    }
    TGraph *gn = new TGraph();
    for(int i = 0; i < nx; i++){
      double q = 0.; for(int k = 0; k < 4; k++){ const double v = fileVal(fs, src[k], xs[i]); if(v > 0.) q += v*v; }
      gn->SetPoint(i, i + 0.5, 100.*sqrt(q));
    }
    gn->SetMarkerStyle(markOpenCircle); gn->SetMarkerSize(2.6); gn->SetMarkerColor(kBlack); gn->SetLineColor(kBlack); gn->SetLineWidth(2);
    gn->Draw("p same");
    legN = gn;
    pd->RedrawAxis();
  }
  // legends split by panel so neither crosses the shared border: the normalization
  // group in the left panel, the systematic-band group in the right one
  // same text size in pixels in both pads (ROOT scales by the pad's smaller side), same row height
  auto padSize = [&](TPad *pd, double px){ return px/TMath::Min(pd->GetAbsWNDC()*c2->GetWw(), pd->GetAbsHNDC()*c2->GetWh()); };
  const double textPx = 24., yTop = 0.83, row = 0.058;
  pL->cd();
  TLegend *lN = makeLegend(pL->GetLeftMargin() + 0.04, yTop - 3*row, 0.80, yTop, padSize(pL, textPx));
  lN->AddEntry(legG[0], srcL[0], "p");
  lN->AddEntry(legG[1], srcL[1], "p");
  lN->AddEntry(legN, "Quadrature sum (normalization)", "p");
  lN->Draw();
  pR->cd();
  TLegend *lB = makeLegend(0.06, yTop - 2*row, 0.95, yTop, padSize(pR, textPx));
  lB->AddEntry(legG[2], srcL[2], "p");
  lB->AddEntry(legG[3], Form("%s (ratios only)", srcL[3]), "p");
  lB->Draw();
  c2->cd();
  TLatex ty; ty.SetNDC(); ty.SetTextFont(42); ty.SetTextSize(0.045); ty.SetTextAngle(90); ty.SetTextAlign(21);
  ty.DrawLatex(0.022, bm + 0.5*(1. - bm - tm), "Relative uncertainty (%)");
  TLatex tl; tl.SetNDC(); tl.SetTextAlign(11);
  tl.SetTextFont(61); tl.SetTextSize(0.055); tl.DrawLatex(lm, 1. - tm + 0.018, "CMS");
  tl.SetTextFont(52); tl.SetTextSize(0.042); tl.DrawLatex(lm + 0.075, 1. - tm + 0.018, "Internal");
  tl.SetTextFont(42); tl.SetTextAlign(31); tl.DrawLatex(1. - rm, 1. - tm + 0.018, "#sqrt{#it{s}_{NN}} = 5.02 TeV");
  savePdfTight(c2, "../../figures/systematics/NZ/NZSys_values_PF.pdf");
}
