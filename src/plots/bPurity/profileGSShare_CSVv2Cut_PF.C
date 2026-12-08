// The b template's g->bb share PROFILED per jet-pT window in the CSVv2-cut ptRel fit (2026-11-09, user:
// "profile it", after studyCentralGS_PF.C: the natural share fits better than natural + 0.175 almost
// everywhere, and the 0-10% 150-200 GeV drop disappears with a flavor-creation-only b template).
//
// The nominal fit (fitPtRelCSVv2Cut_PF_PbPb.C / fitPtRelCSVv2Cut_pp_PF.C, included; same data, fake
// subtraction, templates and likelihood), refitted on a grid of the b template's g->bb share g' = 0 .. 1
// (share among ALL muon-tagged b jets, as gsShift defines it; f_b profiled at each point). Per system
// and window: natural share, best g', its interval at Delta dev = 1, the all-jet purity at the best g'
// and at the nominal (natural + 0.175), and Delta dev of the nominal and natural shares from the minimum.
// Figure: best g' vs jet pT per system against the natural share and the nominal
//   figures/bPurity/PFJets_PbPb/csvV2/gsProfile/gsShareProfile_wp<cut>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'profileGSShare_CSVv2Cut_PF.C(0.54)'
#include "fitPtRelCSVv2Cut_PF_PbPb.C"

namespace gsprof {
using namespace p2d;
const int NGRID = 41;   // g' = 0, 0.025, ..., 1
double natShare(TFile *fMC, int c, double lo, double hi){   // natural g->bb share of the muon-tagged b jets (both CSVv2 categories)
  double nFC[KMAX][NPR] = {}, eFC[KMAX][NPR] = {}, nGS[KMAX][NPR] = {}, eGS[KMAX][NPR] = {};
  if(c < 0){ fillCounts(fMC, {Form("%s_bJets", h3)}, lo, hi, nFC, eFC); fillCounts(fMC, {Form("%s_bGSJets", h3)}, lo, hi, nGS, eGS); }
  else { fillCounts(fMC, pbc::names(h3, {"bJets"}, c), lo, hi, nFC, eFC); fillCounts(fMC, pbc::names(h3, {"bGSJets"}, c), lo, hi, nGS, eGS); }
  double a = 0., b = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ a += nFC[k][j]; b += nGS[k][j]; }
  return a + b > 0. ? b/(a + b) : 0.;
}
} // namespace gsprof

void profileGSShare_CSVv2Cut_PF(double wp = 0.54, double fitMax = 5.0){
  using namespace pbc; using namespace pcut; using namespace gsprof;
  nFit = (int)(fitMax/ptRelBW + 0.5);
  setJetCollection("PFJets"); initPlotStyle();
  setCats(Form("cut%.2f", wp));
  TFile *fPP = TFile::Open(Form("%s/%s", repo, dataName)), *fPY = TFile::Open(Form("%s/%s", repo, mcName));
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fPP || !fPY || !fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  const Model &M1 = models[0];
  const char *sysName[5] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}; const int sysCls[5] = {-1, 3, 2, 1, 0};
  const double gsNomShift = 0.175;
  double nat[5][NW], best[5][NW], lo1[5][NW], hi1[5][NW], pBest[5][NW], ePBest[5][NW], pNom[5][NW], dNom[5][NW], dNat[5][NW], dMin[5][NW]; int ndf[5][NW];
  double dev[5][NW][NGRID], pur[5][NW][NGRID], epur[5][NW][NGRID];
  for(int s = 0; s < 5; s++) for(int w = 0; w < NW; w++) nat[s][w] = natShare(sysCls[s] < 0 ? fPY : fS[0], sysCls[s], wLo[w], wHi[w]);
  // fit at share g: gsShift = g - natural share of that window (the builders add it to their own natural share)
  auto fitAt = [&](int s, int w, double g, double &P, double &eP, int &nd){
    gsMult = 0.; gsShift = g - nat[s][w];
    Win X; double nEffB = 0.; const int c = sysCls[s];
    if(c < 0){ if(!buildWindows(fPP, fPY)) return -1.; X = W[w]; } else if(!buildCls(fD, c, w, X, nEffB)) return -1.;
    Win Pw = passWin(X); Result r = fitWin(M1, Pw, Pw.d);
    const double sc = (Pw.nData/X.nData)/X.t[0].eps[1]; P = r.pur*sc; eP = r.epur*sc; nd = r.ndf; return r.dev;
  };
  for(int s = 0; s < 5; s++) for(int w = 0; w < NW; w++){
    int ib = 0;
    for(int i = 0; i < NGRID; i++){ dev[s][w][i] = fitAt(s, w, 0.025*i, pur[s][w][i], epur[s][w][i], ndf[s][w]); if(dev[s][w][i] < dev[s][w][ib]) ib = i; }
    // parabola through the minimum and its neighbours for the best share
    double gB = 0.025*ib, dB = dev[s][w][ib];
    if(ib > 0 && ib < NGRID - 1){ const double a = dev[s][w][ib - 1], b = dev[s][w][ib], c2 = dev[s][w][ib + 1], den = a - 2.*b + c2;
      if(den > 0.){ const double off = 0.5*(a - c2)/den; gB = 0.025*(ib + off); dB = b - 0.25*(a - c2)*off; } }
    best[s][w] = gB; dMin[s][w] = dB; pBest[s][w] = pur[s][w][ib]; ePBest[s][w] = epur[s][w][ib];
    // Delta dev = 1 interval, linear interpolation on the grid
    double l = 0., h = 1.;
    for(int i = ib; i > 0; i--) if(dev[s][w][i - 1] - dB > 1.){ const double y1 = dev[s][w][i] - dB, y0 = dev[s][w][i - 1] - dB; l = 0.025*(i - (1. - y1)/(y0 - y1)); break; }
    for(int i = ib; i < NGRID - 1; i++) if(dev[s][w][i + 1] - dB > 1.){ const double y0 = dev[s][w][i] - dB, y1 = dev[s][w][i + 1] - dB; h = 0.025*(i + (1. - y0)/(y1 - y0)); break; }
    lo1[s][w] = l; hi1[s][w] = h;
    double e, P; int nd;
    dNom[s][w] = fitAt(s, w, TMath::Min(1., nat[s][w] + gsNomShift), P, e, nd) - dB; pNom[s][w] = P;
    dNat[s][w] = fitAt(s, w, nat[s][w], P, e, nd) - dB;
  }
  gsShift = gsNomShift; gsMult = 1.175;
  printf("\nCSVv2 > %.2f, fit 0-%.1f GeV: g->bb share of the b template profiled (grid 0-1, step 0.025)\n", wp, fitMax);
  for(int s = 0; s < 5; s++){
    printf("\n==== %s\n  window   | natural | best g'  (Delta dev 1)  | P_all at best   P_all nominal | dev_min/ndf | Delta dev: nominal  natural\n", sysName[s]);
    for(int w = 0; w < NW; w++)
      printf("  %3.0f-%3.0f  |  %.3f  |  %.3f  [%.3f, %.3f]  | %.3f+-%.3f    %.3f        | %5.1f/%d    |        %5.1f    %5.1f\n", wLo[w], wHi[w], nat[s][w], best[s][w], lo1[s][w], hi1[s][w],
             pBest[s][w], ePBest[s][w], pNom[s][w], dMin[s][w], ndf[s][w] - 1, dNom[s][w], dNat[s][w]);
  }
  printf("\nprofiles (Delta dev on the grid, every 4th point = g' 0, 0.1, ..., 1.0)\n");
  for(int s = 0; s < 5; s++) for(int w = 0; w < NW; w++){ printf("  %-6s %3.0f-%3.0f", sysName[s], wLo[w], wHi[w]); for(int i = 0; i < NGRID; i += 4) printf(" %6.1f", dev[s][w][i] - dMin[s][w]); printf("\n"); }

  // ---- figure: best share vs jet pT
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/gsProfile/", repo); gSystem->mkdir(outDir, true);
  const TString wpTag = TString::Format("wp%s", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data());
  const double ptE[NW + 1] = {80., 100., 120., 150., 200., 300.};
  TCanvas *cv = new TCanvas("cvGS", "", 2300, 700);
  GridPads g = makeGridPads(cv, 5, 1, 0.06, 0.01, 0.22, 0.10);
  TLegend *lgK = nullptr;
  for(int s = 0; s < 5; s++){
    g.at(s, 0)->cd(); TH1F *fr = gPad->DrawFrame(80., 0., 300., 1.05); g.styleFrame(fr, s, 0, 0.055);
    TH1D *hN = new TH1D(Form("hN%d", s), "", NW, ptE), *hU = new TH1D(Form("hU%d", s), "", NW, ptE);
    TGraphAsymmErrors *gB = new TGraphAsymmErrors();
    for(int w = 0; w < NW; w++){ hN->SetBinContent(w + 1, nat[s][w]); hU->SetBinContent(w + 1, TMath::Min(1., nat[s][w] + gsNomShift));
      const double x = 0.5*(wLo[w] + wHi[w]); gB->SetPoint(w, x, best[s][w]); gB->SetPointError(w, 0., 0., best[s][w] - lo1[s][w], hi1[s][w] - best[s][w]); }
    for(TH1D *h : {hN, hU}) h->SetDirectory(nullptr);
    styleLine(hN, "#8C8C8C", 4); hN->Draw("HIST SAME");
    styleLine(hU, okabeHex[0], 4); hU->SetLineStyle(2); hU->Draw("HIST SAME");
    gB->SetMarkerStyle(markFilledCircle); gB->SetMarkerSize(2.2); gB->SetLineWidth(3); gB->Draw("P SAME");
    g.text(s, 0, 0.10, sysName[s], 0.07, 62);
    if(s == 0){ cv->cd(); lgK = makeLegend(0.20, 0.005, 0.90, 0.07, 0.045); lgK->SetNColumns(3);
      lgK->AddEntry(gB, "fitted share (#Delta dev = 1)", "pe"); lgK->AddEntry(hN, "natural (MC)", "l"); lgK->AddEntry(hU, "nominal: natural + 0.175", "l"); g.at(s, 0)->cd(); }
  }
  cv->cd(); lgK->Draw();
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "g#rightarrowb#bar{b} share of the b template", 0.045, 0.018, 0.09);
  g.cmsLabel(cv, "Internal", Form("5.02 TeV,  CSVv2 > %.2f,  #it{p}_{T}^{rel} fit 0-%.0f GeV", wp, fitMax), 1.2);
  savePdfTight(cv, outDir + "gsShareProfile_" + wpTag + ".pdf");
  printf("\nfigure in %s\n", outDir.Data());
}
