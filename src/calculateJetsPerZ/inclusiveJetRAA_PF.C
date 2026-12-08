// Inclusive-jet R_AA in the ordinary T_AA normalization, as a cross-check of the
// jets-per-Z R_Z against the published ATLAS and CMS jet R_AA (2026-11-09).
//
//   R_AA = [ N_jet^PbPb / (N_MB <T_AA>) ] / [ N_jet^pp / L_pp ]
//
// Built from the nominal deck R_Z file (inclusiveJetsPerZSys_PF.C, MBcaloMatched,
// published N_Z), so the jet spectra, unfolding and every jet systematic are the
// nominal ones. Only the normalization changes. Since the published N_Z is
// itself N_Z = Y x <T_AA> x N_MB (PbPb) and sigma_Z f_y L_pp (pp),
//   R_AA = R_Z x K,   K = [N_Z^PbPb / (N_MB <T_AA>)] / [N_Z^pp / L_pp]
//                        = <Y>_class / (sigma_Z f_y)
// i.e. the published Z "R_AA" in our acceptance (0.85-0.93). The Z-yield sources of
// R_Z (pubZYield, pubZAcc) drop out. The normalization becomes
//   T_AA       Glauber <Ncoll> of the 5% slices / 67.6 mb (sigma_NN of the CMS 2018
//              Glauber, the one the Z paper's Table A.1 uses); uncertainty from the
//              Glauber <Ncoll> per class (plotNcollFromNZ_withSys.C): 1.8 / 2.2 / 3.3 / 5.0%
//   N_MB       1.3% (the Z paper's MinBias-count uncertainty)
//   L_pp       1.9% (2017 pp 5.02 TeV, 13 / 669 of the Z cross section)
// Two PbPb normalizations, both per class and flat in pT:
//   lumi (nominal, boxes)  N_MB = MinBias events of the analysed luminosity
//          (pubZ::nMB100(), 1.689 nb^-1): the deck's own normalization
//   MinBias-anchored       N_MB = k_MB of the nominal trigger stitch, the MinBias
//          events the Jet100 sample is worth when the MinBias spectrum per event is
//          matched to the triggered ones (checkNMBFromStitch_PF.C, run first;
//          skipped with a note if its file is missing). Drawn without boxes.
// Published, drawn with stat. (+) syst. (normalization not included):
//   ATLAS PLB 790 (2019) 108, R = 0.4, |y| < 2.8, its 10% classes MERGED into ours
//         (T_AA-weighted, tools/mergeATLAS_PLB790_RAA.py ... ours ->
//         headers/publishedData/ATLAS_inclJetRAA_PLB790_ourCent.h)
//   CMS   JHEP 05 (2021) 284, R = 0.4, |eta| < 2, 0-10 / 10-30 / 30-50 / 50-90%, HEPData
//         ins1848440 Figure 7-3 (sibling repo, read only): pT > 200-400 GeV only
// The printout compares ours with each published point at the published bin's centre
// (our bin containing it), with the uncertainties in quadrature, normalization apart.
//
// Usage (from src/calculateJetsPerZ/):
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");' checkNMBFromStitch_PF.C+
//   root -l -b -q 'inclusiveJetRAA_PF.C("_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch")'
// Output: rootFiles/systematics/inclJetRAA_PF_MBcaloMatched_JEUppCorr<tag>.root
//           h_nom_RAA_C<n> (stat. errors), h_sysRel_total_RAA_C<n>, h_normRel_{TAA,NMB,lumiPP,total}_RAA_C<n>,
//           h_nom_RAA_MBanchored_C<n>
//         figures/systematics/inclJetRAA_PF<tag>_vsPublished_grid.pdf
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/publishedData/CMS_ZYield_5p02TeV.h"
#include "../../headers/publishedData/ATLAS_inclJetRAA_PLB790_ourCent.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TBox.h"
#include "TLine.h"
#include "TLegend.h"
#include "TVectorD.h"
#include "TNamed.h"
#include "TMath.h"
#include "TColor.h"

namespace raaNorm {
const double sigmaNN  = 67.6;                        // mb
const double taaRel[4] = {28./1558., 17.4/783.9, 8.9/267.0, 2.52/50.37};   // Glauber <Ncoll> per class
const double nmbRel   = 0.013;
const double lumiPPRel = 13./669.;
}

static double meanNcoll(int ci){
  double s = 0.; int n = 0;
  for(int sl = coarseSliceLo[ci]; sl <= coarseSliceHi[ci]; sl++){ s += pubZ::ncollSlice[sl-1]; n++; }
  return s/n;
}

void inclusiveJetRAA_PF(TString fileTag = "_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch"){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const char *hep  = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/HEPData";
  if(!pubZ::enabled()){ printf("ERROR: BJET_NZ_SOURCE=own -- this macro converts the PUBLISHED-N_Z R_Z\n"); return; }
  TFile *fz = TFile::Open(Form("%s/rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr%s.root", repo, fileTag.Data()));
  TFile *fc = TFile::Open(Form("%s/HEPData-ins1848440-v1-Figure_7-3.root", hep));
  if(!fz || !fc){ printf("ERROR: an input did not open\n"); return; }
  TDirectory *dc = (TDirectory*) fc->Get("Figure 7-3");
  TFile *fn = TFile::Open(Form("%s/rootFiles/systematics/nMBFromStitch_PF.root", repo));
  TVectorD *nS = nullptr, *nL = nullptr;
  if(fn){ nS = (TVectorD*) fn->Get("nMBspectrum"); nL = (TVectorD*) fn->Get("nMBlumi"); }
  if(!nS || !nL) printf("NOTE: no nMBFromStitch_PF.root (run checkNMBFromStitch_PF.C): MinBias-anchored R_AA skipped\n");

  const double sigZpp = pubZ::nzPP()/pubZ::lumiPP;      // pb, sigma_Z f_y
  TH1D *rAA[5] = {nullptr}, *raaMB[5] = {nullptr}, *sysR[5] = {nullptr};
  double K[5], normTot[5], kMBfac[5];
  printf("\nR_AA = R_Z x K, K = Z yield per <T_AA> / sigma_Z(pp, |y| < 2.1)\n");
  printf("  class    <Ncoll>   <T_AA> (mb^-1)   K       norm: T_AA   N_MB   L_pp   total   lumi N_MB / stitch k_MB\n");
  for(int c = 1; c <= 4; c++){
    const int ci = c - 1;
    const double nc = meanNcoll(ci), taa = nc/raaNorm::sigmaNN;
    const int nSl = coarseSliceHi[ci] - coarseSliceLo[ci] + 1;
    const double nMB = pubZ::nMB100()*0.05*nSl;
    const double yZ = pubZ::nzSlices(coarseSliceLo[ci], coarseSliceHi[ci])/(nMB*taa)*1e9;   // mb -> pb
    K[c] = yZ/sigZpp;
    normTot[c] = sqrt(pow(raaNorm::taaRel[ci], 2) + pow(raaNorm::nmbRel, 2) + pow(raaNorm::lumiPPRel, 2));
    kMBfac[c] = (nS && nL) ? (*nL)[c]/(*nS)[c] : -1.;
    printf("  %-7s  %7.1f   %8.3f        %.4f   %.3f  %.3f  %.3f  %.3f   %s\n", coarseLabel[ci], nc, taa, K[c],
           raaNorm::taaRel[ci], raaNorm::nmbRel, raaNorm::lumiPPRel, normTot[c], kMBfac[c] > 0 ? Form("%.4f", kMBfac[c]) : "-");
    TH1D *rz = nullptr, *sy = nullptr;
    fz->GetObject(Form("h_nom_PbPbOverPP_C%d_incl", c), rz); fz->GetObject(Form("h_sysRel_total_PbPbOverPP_C%d_incl", c), sy);
    if(!rz || !sy){ printf("ERROR: C%d histograms missing\n", c); return; }
    rAA[c] = (TH1D*) rz->Clone(Form("h_nom_RAA_C%d", c)); rAA[c]->SetDirectory(nullptr); rAA[c]->Scale(K[c]);
    sysR[c] = (TH1D*) sy->Clone(Form("h_sysRel_total_RAA_C%d", c)); sysR[c]->SetDirectory(nullptr);
    if(kMBfac[c] > 0){ raaMB[c] = (TH1D*) rAA[c]->Clone(Form("h_nom_RAA_MBanchored_C%d", c)); raaMB[c]->SetDirectory(nullptr); raaMB[c]->Scale(kMBfac[c]); }
  }

  // ---- published, with ours evaluated in the bin holding each published bin centre
  namespace AT = atlasInclPLB790_ourCent;
  const double ptMin = 80., ptMax = 500.;
  auto ours = [&](TH1D *h, int c, double x, double &e){
    int b = h->FindBin(x); e = 0.;
    if(b < 1 || b > h->GetNbinsX() || h->GetBinLowEdge(b) < ptMin - 1e-6 || h->GetBinContent(b) <= 0.) return -1.;
    const double v = h->GetBinContent(b); e = sqrt(pow(h->GetBinError(b), 2) + pow(v*sysR[c]->GetBinContent(b), 2));
    return v;
  };
  printf("\nours / published at the published bin centre (ours: stat. (+) syst.; published: stat. (+) syst.; normalization not included)\n");
  TH1D *atl[5] = {nullptr}, *cms[5] = {nullptr};
  const char *cmsCls[4] = {"0-10%", "10-30%", "30-50%", "50-90%"};
  for(int c = 1; c <= 4; c++){
    const int k = c - 1;
    atl[c] = new TH1D(Form("atlas_%d", c), "", AT::nPt[k], AT::ptEdges[k]); atl[c]->SetDirectory(nullptr);
    printf("  PbPb %s vs ATLAS %s (T_AA-merged)\n     pT bin     ATLAS            ours (lumi)       ours/ATLAS   pull   | MinBias-anchored / ATLAS\n", coarseLabel[k], AT::clsLabel[k]);
    for(int i = 0; i < AT::nPt[k]; i++){
      const double lo = AT::ptEdges[k][i], hi = AT::ptEdges[k][i+1], x = 0.5*(lo + hi);
      const double ea = sqrt(AT::stat[k][i]*AT::stat[k][i] + 0.25*pow(AT::sysHi[k][i] + AT::sysLo[k][i], 2));
      const bool in = lo >= ptMin - 1. && hi <= ptMax + 2.;
      atl[c]->SetBinContent(i+1, in ? AT::raa[k][i] : -999.); atl[c]->SetBinError(i+1, in ? ea : 0.);
      if(!in) continue;
      double eo; const double o = ours(rAA[c], c, x, eo);
      if(o < 0.) continue;
      double eM; const double oM = raaMB[c] ? ours(raaMB[c], c, x, eM) : -1.;
      printf("    %4.0f-%4.0f   %.3f +- %.3f    %.3f +- %.3f     %.3f     %+5.1f  | %s\n", lo, hi, AT::raa[k][i], ea, o, eo, o/AT::raa[k][i],
             (o - AT::raa[k][i])/sqrt(eo*eo + ea*ea), oM > 0 ? Form("%.3f", oM/AT::raa[k][i]) : "-");
    }
    // CMS: e1 stat., e2 syst. (e3 T_AA, e4 lumi not included)
    TH1 *h = (TH1*) dc->Get(Form("Hist1D_y%d", c)), *e1 = (TH1*) dc->Get(Form("Hist1D_y%d_e1plus", c)), *e2 = (TH1*) dc->Get(Form("Hist1D_y%d_e2plus", c));
    if(!h || !e1 || !e2){ printf("ERROR: CMS C%d missing\n", c); return; }
    cms[c] = new TH1D(Form("cms_%d", c), "", h->GetNbinsX(), h->GetXaxis()->GetXbins()->GetArray()); cms[c]->SetDirectory(nullptr);
    printf("  PbPb %s vs CMS %s\n", coarseLabel[k], cmsCls[k]);
    for(int i = 1; i <= h->GetNbinsX(); i++){
      const double lo = h->GetBinLowEdge(i), hi = h->GetBinLowEdge(i+1), v = h->GetBinContent(i), e = hypot(e1->GetBinContent(i), e2->GetBinContent(i));
      const bool in = lo >= ptMin - 1e-6 && hi <= ptMax + 1e-6;
      cms[c]->SetBinContent(i, in ? v : -999.); cms[c]->SetBinError(i, in ? e : 0.);
      if(!in) continue;
      double eo; const double o = ours(rAA[c], c, 0.5*(lo + hi), eo);
      if(o < 0.) continue;
      double eM; const double oM = raaMB[c] ? ours(raaMB[c], c, 0.5*(lo + hi), eM) : -1.;
      printf("    %4.0f-%4.0f   %.3f +- %.3f    %.3f +- %.3f     %.3f     %+5.1f  | %s\n", lo, hi, v, e, o, eo, o/v, (o - v)/sqrt(eo*eo + e*e),
             oM > 0 ? Form("%.3f", oM/v) : "-");
    }
  }

  // ---- output file
  TString outF = Form("%s/rootFiles/systematics/inclJetRAA_PF_MBcaloMatched_JEUppCorr%s.root", repo, fileTag.Data());
  TFile fo(outF, "RECREATE");
  for(int c = 1; c <= 4; c++){
    rAA[c]->Write(); sysR[c]->Write(); if(raaMB[c]) raaMB[c]->Write();
    const char *nm[4] = {"TAA", "NMB", "lumiPP", "total"};
    const double v[4] = {raaNorm::taaRel[c-1], raaNorm::nmbRel, raaNorm::lumiPPRel, normTot[c]};
    for(int j = 0; j < 4; j++){
      TH1D *n = (TH1D*) rAA[c]->Clone(Form("h_normRel_%s_RAA_C%d", nm[j], c)); n->Reset();
      for(int b = 1; b <= n->GetNbinsX(); b++) n->SetBinContent(b, v[j]);
      n->Write();
    }
  }
  TNamed("info", Form("inclusive-jet R_AA = R_Z x K (inclusiveJetRAA_PF.C) from inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr%s.root; "
                      "K = published Z yield per T_AA / sigma_Z f_y; T_AA = Glauber Ncoll / 67.6 mb; MBanchored = x lumi N_MB / stitch k_MB", fileTag.Data())).Write();
  fo.Close();
  printf("\nwrote %s\n", outF.Data());

  // ---- figure: 2x2, 50-80% top left to 0-10% bottom right
  initPlotStyle();
  const int colBox = TColor::GetColor(hexCorrected), colNorm = TColor::GetColor("#7F7F7F");
  TCanvas *cv = new TCanvas("cvRAA", "", 1000, 900);
  GridPads g = makeGridPads(cv, 2, 2);
  const double yMax = 1.4;
  TH1D *lO = nullptr, *lM = nullptr, *lA = nullptr, *lC = nullptr;
  for(int c = 1; c <= 4; c++){
    const int ix = (4-c) % 2, iy = (4-c) / 2;
    g.at(ix, iy)->cd();
    TH1F *fr = gPad->DrawFrame(ptMin, 0., ptMax, yMax); g.styleFrame(fr, ix, iy); fr->GetYaxis()->SetNdivisions(506);
    TLine *one = new TLine(ptMin, 1., ptMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->SetLineWidth(2); one->Draw();
    // normalization of ours at unity, right edge
    TBox *nb = new TBox(ptMax - 22., 1. - normTot[c], ptMax, 1. + normTot[c]); nb->SetFillColor(colNorm); nb->SetLineColor(colNorm); nb->Draw();
    TH1D *v = (TH1D*) rAA[c]->Clone(Form("draw_%d", c)); v->SetDirectory(nullptr);
    for(int i = 1; i <= v->GetNbinsX(); i++){
      const double lo = v->GetBinLowEdge(i), hi = lo + v->GetBinWidth(i), y = v->GetBinContent(i), r = sysR[c]->GetBinContent(i);
      if(y <= 0. || lo < ptMin - 1e-6 || hi > ptMax + 1e-6){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); if(raaMB[c]){ raaMB[c]->SetBinContent(i, -999.); raaMB[c]->SetBinError(i, 0.); } continue; }
      TBox *bx = new TBox(lo, y*(1. - r), hi, y*(1. + r)); bx->SetFillColorAlpha(colBox, 0.30); bx->SetLineColor(colBox); bx->Draw();
    }
    styleH(atl[c], okabeHex[7], markOpenCircle, 1.8); atl[c]->SetLineWidth(2); atl[c]->Draw("E1 X0 same");
    styleH(cms[c], okabeHex[5], markOpenSquare, 1.8); cms[c]->SetLineWidth(2); cms[c]->Draw("E1 X0 same");
    if(raaMB[c]){ styleH(raaMB[c], okabeHex[3], markFilledDiamond, 2.2); raaMB[c]->SetLineWidth(2); raaMB[c]->Draw("E1 X0 same"); }
    styleH(v, hexData, markFilledCircle, 1.8); v->SetLineWidth(3); v->Draw("E1 X0 same");
    if(c == 1){ lO = v; lM = raaMB[c]; lA = atl[c]; lC = cms[c]; }
    g.text(ix, iy, 0.10, Form("PbPb %s / pp", coarseLabel[c-1]), 0.058);
    g.text(ix, iy, 0.17, Form("ATLAS merged to %s, CMS %s", coarseLabel[c-1], cmsCls[c-1]), 0.044);
  }
  // legends below the points of the two top panels: ours in 50-80%, published in 30-50%
  g.at(0, 0)->cd();
  TLegend *lg = makeLegend(g.frameLeft(0) + 0.03, 0.04, 0.97, lM ? 0.30 : 0.22, 0.044);
  TH1D *l = (TH1D*) lO->Clone("legO"); l->SetFillColorAlpha(colBox, 0.30); l->SetLineColor(colBox);
  lg->AddEntry(l, "this analysis, #it{N}_{MB} from luminosity", "pf");
  if(lM) lg->AddEntry(lM, "this analysis, #it{N}_{MB} from MinBias", "pe");
  TBox *nl = new TBox(); nl->SetFillColor(colNorm); nl->SetLineColor(colNorm);
  lg->AddEntry(nl, "normalization: #it{T}_{AA}, #it{N}_{MB}, #it{L}_{pp}", "f");
  lg->Draw();
  g.at(1, 0)->cd();
  TLegend *lp = makeLegend(0.05, 0.03, 0.97, 0.26, 0.044);
  lp->SetHeader("anti-#it{k}_{T} #it{R} = 0.4, ours |#it{#eta}| < 1.6");
  lp->AddEntry(lA, "ATLAS, PLB 790 (2019) 108", "pe");
  lp->AddEntry(lC, "CMS, JHEP 05 (2021) 284", "pe");
  lp->Draw();
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "#it{R}_{AA}");
  g.cmsLabel(cv, "Internal", "PbPb 1.69 nb^{-1}, pp 299 pb^{-1} (5.02 TeV)");
  savePdfTight(cv, Form("%s/figures/systematics/inclJetRAA_PF%s_vsPublished_grid.pdf", repo, fileTag.Data()));
  delete cv;
}
