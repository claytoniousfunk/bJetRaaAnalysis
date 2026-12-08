// Where does the central high-pT purity drop come from? Template-light comparison of the DATA across
// centrality (2026-11-09, user: "run it", after studyCSVv2CutToys_PF.C showed the 0-10% / 10-30% drop at
// 150-200 GeV is neither statistics nor b-c degeneracy: 2.6 / 1.9 sigma beyond MC's trend).
//
// Per system (pp, 50-80, 30-50, 10-30, 0-10%) and jet-pT window 80-300 GeV:
//   <ptRel> of the CSVv2-tagged jets (> wp), 0-5 GeV in the fit's 0.5 GeV bins, data (PbPb fake-subtracted,
//           as the nominal fit) against the MC mixture at its natural fractions (the fit's templates, i.e.
//           the Asimov of studyCSVv2CutToys_PF.C) and the MC b and c templates alone
//   <DeltaR> muon-jet, ALL muon-tagged jets (no CSVv2 map of DeltaR exists), DeltaR < 0.4, data vs MC
//           (PYTHIA+HYDJET / PYTHIA DiJet allJets, b and light alone for reference)
//   <pT mu> ALL muon-tagged jets, data vs MC DiJet allJets
// If the data soften with centrality where the MC does not, the cause is in data (UE, combinatorial
// pairs, axis smearing); DeltaR then separates axis smearing (core widens) from uncorrelated pairs (tail).
// Figures (figures/bPurity/PFJets_PbPb/csvV2/centralSoftening/):
//   means_wp<cut>.pdf          the three means vs jet pT, rows = observable, columns = system
//   tagPtRelRatio_wp<cut>.pdf  tagged ptRel shape data / MC mixture per window, systems overlaid
//   dRShape_wp<cut>.pdf        DeltaR shape data / MC per window, systems overlaid
// Usage, from src/plots/bPurity/:  root -l -b -q 'studyCentralSoftening_PF.C(0.54)'
#include "fitPtRelCSVv2Cut_PF_PbPb.C"

namespace csoft {
using namespace p2d;
const int NSYS = 5;   // 0 = pp, then 50-80, 30-50, 10-30, 0-10% (pbc class index 3, 2, 1, 0)
const char *sysName[NSYS] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
const int sysCls[NSYS] = {-1, 3, 2, 1, 0};
const double dRMax = 0.4;
const int NDR = 8;   // DeltaR shape bins of 0.05 over 0-0.4

struct M { double v = 0., e = 0.; };
// mean and its error of a binned distribution (centres x[j], counts n, variances e2)
M meanOf(const double *x, const double *n, const double *e2, int nb){
  double s = 0., sx = 0.; for(int j = 0; j < nb; j++){ s += n[j]; sx += n[j]*x[j]; }
  M m; if(s <= 0.) return m; m.v = sx/s;
  double v = 0.; for(int j = 0; j < nb; j++) v += e2[j]*pow((x[j] - m.v)/s, 2); m.e = sqrt(v); return m;
}
// DeltaR (x) projected over the jet-pT window (y), summed over histograms; NDR bins of 0.05 below dRMax
bool dRDist(TFile *f, const std::vector<TString> &nm, double lo, double hi, double *n, double *e2){
  for(int j = 0; j < NDR; j++){ n[j] = 0.; e2[j] = 0.; }
  for(const TString &s : nm){ TH2 *h = nullptr; f->GetObject(s, h); if(!h){ printf("ERROR: missing %s\n", s.Data()); return false; }
    const int y1 = h->GetYaxis()->FindBin(lo + 1e-6), y2 = h->GetYaxis()->FindBin(hi - 1e-6);
    for(int ix = 1; ix <= h->GetNbinsX(); ix++){ const double x = h->GetXaxis()->GetBinCenter(ix); if(x >= dRMax) continue;
      const int j = (int)(x/0.05); for(int iy = y1; iy <= y2; iy++){ n[j] += h->GetBinContent(ix, iy); e2[j] += pow(h->GetBinError(ix, iy), 2); } } }
  return true;
}
// muon pT (y) of the ptRel x muon pT x jet pT map over the window (z edges are 80/100/120/150/200/300)
bool muPtMean(TFile *f, const std::vector<TString> &nm, double lo, double hi, M &out){
  double s = 0., sx = 0., v1 = 0., v2 = 0., v0 = 0.;   // for the error: sum e2 x^2, e2 x, e2
  for(const TString &h3n : nm){ TH3 *h = nullptr; f->GetObject(h3n, h); if(!h){ printf("ERROR: missing %s\n", h3n.Data()); return false; }
    const int z1 = h->GetZaxis()->FindBin(lo + 1e-6), z2 = h->GetZaxis()->FindBin(hi - 1e-6);
    if(fabs(h->GetZaxis()->GetBinLowEdge(z1) - lo) > 1e-3 || fabs(h->GetZaxis()->GetBinUpEdge(z2) - hi) > 1e-3){ printf("ERROR: %s jet-pT edges do not match %g-%g\n", h3n.Data(), lo, hi); return false; }
    for(int iy = 1; iy <= h->GetNbinsY(); iy++){ const double x = h->GetYaxis()->GetBinCenter(iy); double c = 0., e = 0.;
      for(int ix = 1; ix <= h->GetNbinsX(); ix++) for(int iz = z1; iz <= z2; iz++){ c += h->GetBinContent(ix, iy, iz); e += pow(h->GetBinError(ix, iy, iz), 2); }
      s += c; sx += c*x; v2 += e*x*x; v1 += e*x; v0 += e; } }
  out = M(); if(s <= 0.) return true; out.v = sx/s;
  out.e = sqrt(TMath::Max(0., v2 - 2.*out.v*v1 + out.v*out.v*v0))/s; return true;
}
std::vector<TString> sl(const char *base, const std::vector<const char*> &fls, int c, const char *suffix = ""){
  std::vector<TString> v;
  if(c < 0){ for(const char *fl : fls) v.push_back(fl[0] ? Form("%s_%s%s", base, fl, suffix) : TString(base)); return v; }
  for(const char *fl : fls) for(int i = pbc::slc[c][0]; i <= pbc::slc[c][1]; i++) v.push_back(fl[0] ? Form("%s_%s_C%d%s", base, fl, i, suffix) : Form("%s_C%d", base, i));
  return v;
}
// per system and window
M mPtD[NSYS][NW], mPtMC[NSYS][NW], mPtB[NSYS][NW], mPtC[NSYS][NW], mDrD[NSYS][NW], mDrMC[NSYS][NW], mDrB[NSYS][NW], mDrL[NSYS][NW], mMuD[NSYS][NW], mMuMC[NSYS][NW];
double rPt[NSYS][NW][NPR], ePt[NSYS][NW][NPR], rDr[NSYS][NW][NDR], eDr[NSYS][NW][NDR];
} // namespace csoft

void studyCentralSoftening_PF(double wp = 0.54){
  using namespace pbc; using namespace pcut; using namespace csoft;
  nFit = nPR; setJetCollection("PFJets"); initPlotStyle();
  setCats(Form("cut%.2f", wp));
  TFile *fPP = TFile::Open(Form("%s/%s", repo, dataName)), *fPY = TFile::Open(Form("%s/%s", repo, mcName));
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fPP || !fPY || !fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  if(!buildWindows(fPP, fPY)) return;
  double xPt[NPR], xDr[NDR]; for(int j = 0; j < nPR; j++) xPt[j] = ptRelBW*(j + 0.5); for(int j = 0; j < NDR; j++) xDr[j] = 0.025 + 0.05*j;

  for(int s = 0; s < NSYS; s++){
    const int c = sysCls[s];
    TFile *fData = c < 0 ? fPP : fD, *fMC = c < 0 ? fPY : fS[0];
    for(int w = 0; w < NW; w++){
      Win X; double nEffB = 0.;
      if(c < 0) X = W[w]; else if(!buildCls(fD, c, w, X, nEffB)) return;
      // tagged ptRel: data, MC mixture at the natural fractions, b, c (category 1 = CSVv2 > wp)
      double d[NPR], dv[NPR], mx[NPR] = {}, mv[NPR] = {}, nb[NPR], vb[NPR], nc[NPR], vc[NPR];
      for(int j = 0; j < nPR; j++){ d[j] = X.d[1][j]; dv[j] = X.d[1][j]; nb[j] = X.t[0].n[1][j]; vb[j] = X.t[0].e2[1][j]; nc[j] = X.t[1].n[1][j]; vc[j] = X.t[1].e2[1][j];
        for(int F = 0; F < NF; F++){ mx[j] += X.t[F].n[1][j]; mv[j] += X.t[F].e2[1][j]; } }
      mPtD[s][w] = meanOf(xPt, d, dv, nPR); mPtMC[s][w] = meanOf(xPt, mx, mv, nPR); mPtB[s][w] = meanOf(xPt, nb, vb, nPR); mPtC[s][w] = meanOf(xPt, nc, vc, nPR);
      double sd = 0., sm = 0.; for(int j = 0; j < nPR; j++){ sd += d[j]; sm += mx[j]; }
      for(int j = 0; j < nPR; j++){ const double a = d[j]/sd, b = mx[j]/sm; rPt[s][w][j] = b > 0. ? a/b : 0.;
        ePt[s][w][j] = (a > 0. && b > 0.) ? a/b*sqrt(dv[j]/(d[j]*d[j]) + mv[j]/(mx[j]*mx[j])) : 0.; }
      // DeltaR, all muon-tagged jets
      double dd[NDR], de[NDR], md[NDR], me[NDR], bd[NDR], be[NDR], ld[NDR], le[NDR];
      if(!dRDist(fData, c < 0 ? std::vector<TString>{"h_muJetDr_recoJetPt"} : sl("h_muJetDr_recoJetPt", {""}, c), wLo[w], wHi[w], dd, de)) return;
      const char *T = "T0";
      auto mcDr = [&](const std::vector<const char*> &fl, double *n, double *e){ return dRDist(fMC, c < 0 ? sl("h_muJetDr_recoJetPt", fl, -1, "_T0") : sl("h_muJetDr_recoJetPt", fl, c, T), wLo[w], wHi[w], n, e); };
      if(!mcDr({"allJets"}, md, me) || !mcDr({"bJets", "bGSJets"}, bd, be) || !mcDr({"uJets", "dJets", "sJets", "gJets"}, ld, le)) return;
      mDrD[s][w] = meanOf(xDr, dd, de, NDR); mDrMC[s][w] = meanOf(xDr, md, me, NDR); mDrB[s][w] = meanOf(xDr, bd, be, NDR); mDrL[s][w] = meanOf(xDr, ld, le, NDR);
      double sdd = 0., smd = 0.; for(int j = 0; j < NDR; j++){ sdd += dd[j]; smd += md[j]; }
      for(int j = 0; j < NDR; j++){ const double a = dd[j]/sdd, b = md[j]/smd; rDr[s][w][j] = b > 0. ? a/b : 0.;
        eDr[s][w][j] = (dd[j] > 0. && md[j] > 0.) ? a/b*sqrt(de[j]/(dd[j]*dd[j]) + me[j]/(md[j]*md[j])) : 0.; }
      // muon pT, all muon-tagged jets
      const char *hm = "h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn";
      if(!muPtMean(fData, c < 0 ? std::vector<TString>{hm} : sl(hm, {""}, c), wLo[w], wHi[w], mMuD[s][w])) return;
      if(!muPtMean(fMC, sl(hm, {"allJets"}, c), wLo[w], wHi[w], mMuMC[s][w])) return;
    }
  }
  // ---- table
  printf("\nCSVv2 > %.2f tagged <ptRel> (0-5 GeV); <DeltaR> (< 0.4) and <pT mu> of ALL muon-tagged jets. MC = PYTHIA (pp) / PYTHIA+HYDJET DiJet\n", wp);
  for(int s = 0; s < NSYS; s++){
    printf("\n==== %s\n  window   | <ptRel> tagged: data   MC mix  (d-MC)    MC b   MC c  | <DeltaR> all: data    MC     (d/MC)  MC b   MC light | <pT mu> all: data   MC    (d/MC)\n", sysName[s]);
    for(int w = 0; w < NW; w++)
      printf("  %3.0f-%3.0f  | %.3f+-%.3f %.3f %+.3f    %.3f  %.3f | %.4f+-%.4f %.4f %.3f   %.4f %.4f   | %5.1f+-%.1f %5.1f  %.3f\n", wLo[w], wHi[w],
             mPtD[s][w].v, mPtD[s][w].e, mPtMC[s][w].v, mPtD[s][w].v - mPtMC[s][w].v, mPtB[s][w].v, mPtC[s][w].v,
             mDrD[s][w].v, mDrD[s][w].e, mDrMC[s][w].v, mDrD[s][w].v/mDrMC[s][w].v, mDrB[s][w].v, mDrL[s][w].v,
             mMuD[s][w].v, mMuD[s][w].e, mMuMC[s][w].v, mMuD[s][w].v/mMuMC[s][w].v);
  }
  printf("\ndata - MC tagged <ptRel> (GeV), rows = window, columns pp 50-80 30-50 10-30 0-10\n");
  for(int w = 0; w < NW; w++){ printf("  %3.0f-%3.0f ", wLo[w], wHi[w]); for(int s = 0; s < NSYS; s++) printf("  %+.3f+-%.3f", mPtD[s][w].v - mPtMC[s][w].v, hypot(mPtD[s][w].e, mPtMC[s][w].e)); printf("\n"); }
  printf("tagged ptRel shape data / MC per 0.5 GeV bin (0-5 GeV)\n");
  for(int s : {0, 3, 4}) for(int w : {2, 3, 4}){ printf("  %-6s %3.0f-%3.0f ", sysName[s], wLo[w], wHi[w]); for(int j = 0; j < nPR; j++) printf(" %.2f+-%.2f", rPt[s][w][j], ePt[s][w][j]); printf("\n"); }
  printf("DeltaR shape data / MC per 0.05 bin (0-0.4)\n");
  for(int s : {0, 3, 4}) for(int w : {2, 3, 4}){ printf("  %-6s %3.0f-%3.0f ", sysName[s], wLo[w], wHi[w]); for(int j = 0; j < NDR; j++) printf(" %.2f+-%.2f", rDr[s][w][j], eDr[s][w][j]); printf("\n"); }
  printf("data / MC <DeltaR>\n");
  for(int w = 0; w < NW; w++){ printf("  %3.0f-%3.0f ", wLo[w], wHi[w]); for(int s = 0; s < NSYS; s++) printf("  %.3f+-%.3f", mDrD[s][w].v/mDrMC[s][w].v, mDrD[s][w].v/mDrMC[s][w].v*hypot(mDrD[s][w].e/mDrD[s][w].v, mDrMC[s][w].e/mDrMC[s][w].v)); printf("\n"); }

  // ---- figures
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/centralSoftening/", repo); gSystem->mkdir(outDir, true);
  const TString wpTag = TString::Format("wp%s", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data());
  const double ptE[NW + 1] = {80., 100., 120., 150., 200., 300.};
  auto mk = [&](const char *n, M (*a)[NW], int s){ TH1D *h = new TH1D(Form("%s_%d", n, s), "", NW, ptE); h->SetDirectory(nullptr);
    for(int w = 0; w < NW; w++){ h->SetBinContent(w + 1, a[s][w].v); h->SetBinError(w + 1, a[s][w].e); } return h; };
  {   // means vs jet pT
    TCanvas *cv = new TCanvas("cvM", "", 2300, 1500);
    GridPads g = makeGridPads(cv, NSYS, 3, 0.07, 0.01, 0.08, 0.08);
    const char *yT[3] = {"tagged #LT#it{p}_{T}^{rel}#GT (GeV)", "#LT#Delta#it{R}(#mu, jet)#GT", "#LT#it{p}_{T}^{#mu}#GT (GeV)"};
    const double yLo[3] = {0.8, 0.035, 22.}, yHi[3] = {2.1, 0.085, 48.};
    TLegend *lgKeep = nullptr;
    for(int s = 0; s < NSYS; s++) for(int r = 0; r < 3; r++){
      g.at(s, r)->cd(); TH1F *fr = gPad->DrawFrame(80., yLo[r], 300., yHi[r]); g.styleFrame(fr, s, r, 0.055);
      TH1D *hD = mk(Form("d%d", r), r == 0 ? mPtD : r == 1 ? mDrD : mMuD, s), *hM = mk(Form("m%d", r), r == 0 ? mPtMC : r == 1 ? mDrMC : mMuMC, s);
      TH1D *h1 = r == 0 ? mk("b", mPtB, s) : r == 1 ? mk("bd", mDrB, s) : nullptr, *h2 = r == 0 ? mk("c", mPtC, s) : r == 1 ? mk("ld", mDrL, s) : nullptr;
      if(h1){ styleLine(h1, okabeHex[0], 3); h1->SetLineStyle(2); h1->Draw("HIST SAME"); }
      if(h2){ styleLine(h2, okabeHex[1], 3); h2->SetLineStyle(3); h2->Draw("HIST SAME"); }
      styleLine(hM, "#8C8C8C", 4); hM->Draw("HIST SAME");
      styleH(hD, hexData, markFilledCircle, 2.2); hD->SetLineWidth(3); hD->Draw("E1 X0 SAME");
      if(r == 0) g.text(s, r, 0.10, sysName[s], 0.075, 62);
      if(s == 0 && r == 0){ cv->cd(); TLegend *lg = makeLegend(0.10, 0.005, 0.98, 0.05, 0.028); lg->SetNColumns(4);
        lg->AddEntry(hD, "data", "pe"); lg->AddEntry(hM, "MC, natural flavor mix", "l");
        lg->AddEntry(h1, "MC b jets", "l"); lg->AddEntry(h2, "MC c (#it{p}_{T}^{rel}) / light (#Delta#it{R}) jets", "l"); lgKeep = lg; }
    }
    cv->cd(); lgKeep->Draw();
    TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.024); a.SetTextAngle(90); a.SetTextAlign(22);
    for(int r = 0; r < 3; r++){ TPad *p = g.at(0, r); a.DrawLatex(0.018, p->GetYlowNDC() + 0.5*p->GetHNDC(), yT[r]); }
    a.SetTextAngle(0); a.SetTextAlign(31); a.SetTextSize(0.028); a.DrawLatex(0.99, 0.012, "#it{p}_{T}^{jet} (GeV)");
    g.cmsLabel(cv, "Internal", Form("5.02 TeV,  #it{p}_{T}^{rel}: CSVv2 > %.2f;  #Delta#it{R}, #it{p}_{T}^{#mu}: all muon-tagged jets", wp), 1.0);
    savePdfTight(cv, outDir + "means_" + wpTag + ".pdf");
  }
  auto ratioFig = [&](const char *nm, double (*r)[NW][NPR], double (*e)[NW][NPR], int nb, double xMax, const char *xT, const char *yT, double yLo, double yHi){
    TCanvas *cv = new TCanvas(Form("cv_%s", nm), "", 2300, 650);
    GridPads g = makeGridPads(cv, NW, 1, 0.06, 0.01, 0.27, 0.15);
    const bool drawSys[NSYS] = {true, false, true, true, true};
    const int col[NSYS] = {0, 1, 2, 4, 6}; const int mk2[NSYS] = {markFilledCircle, markFilledSquare, markFilledDiamond, markOpenCircle, markOpenSquare};
    TLegend *lgKeep = nullptr;
    for(int w = 0; w < NW; w++){
      g.at(w, 0)->cd(); TH1F *fr = gPad->DrawFrame(0., yLo, xMax, yHi); g.styleFrame(fr, w, 0, 0.06);
      TLine *u = new TLine(0., 1., xMax, 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
      for(int s = 0; s < NSYS; s++){
        if(!drawSys[s]) continue;
        TH1D *h = new TH1D(Form("%s_%d_%d", nm, w, s), "", nb, 0., xMax); h->SetDirectory(nullptr);
        for(int j = 0; j < nb; j++){ h->SetBinContent(j + 1, r[s][w][j] > 0. ? r[s][w][j] : -9.); h->SetBinError(j + 1, e[s][w][j]); }
        styleH(h, s == 0 ? hexData : okabeHex[col[s]], mk2[s], 1.8); h->SetLineWidth(3); h->Draw("E1 X0 SAME");
        if(w == 0 && s == 0){ cv->cd(); lgKeep = makeLegend(0.25, 0.005, 0.85, 0.075, 0.05); lgKeep->SetNColumns(4); g.at(w, 0)->cd(); }
        if(w == 0) lgKeep->AddEntry(h, sysName[s], "pe");
      }
      g.text(w, 0, 0.10, Form("%.0f-%.0f GeV", wLo[w], wHi[w]), 0.065);
    }
    cv->cd(); lgKeep->Draw();
    g.titles(cv, xT, yT, 0.050, 0.020, 0.12);
    g.cmsLabel(cv, "Internal", Form("5.02 TeV,  CSVv2 > %.2f", wp), 1.2);
    savePdfTight(cv, outDir + nm + "_" + wpTag + ".pdf");
  };
  ratioFig("tagPtRelRatio", rPt, ePt, nPR, 5., "muon #it{p}_{T}^{rel} (GeV)", "data / MC (tagged, unit area)", 0.3, 2.0);
  // DeltaR arrays have NDR < nPR columns: copy into nPR-sized buffers
  static double rD2[NSYS][NW][NPR], eD2[NSYS][NW][NPR];
  for(int s = 0; s < NSYS; s++) for(int w = 0; w < NW; w++) for(int j = 0; j < nPR; j++){ rD2[s][w][j] = j < NDR ? rDr[s][w][j] : 0.; eD2[s][w][j] = j < NDR ? eDr[s][w][j] : 0.; }
  ratioFig("dRShape", rD2, eD2, NDR, dRMax, "#Delta#it{R}(#mu, jet)", "data / MC (all muon-tagged, unit area)", 0.3, 2.0);
  printf("\nfigures in %s\n", outDir.Data());
}
