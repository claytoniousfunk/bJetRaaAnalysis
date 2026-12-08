// Is the high-pT b <-> c trade of the CSVv2-cut ptRel fit statistical? (2026-11-09, user: "run an Asimov
// fit at data statistics for 150-200 GeV, to see if the b<->c trade is statistical"). Follows the
// 2026-11-03 meeting, where the drop of the 0-10% / 10-30% purity at 150-200 GeV was read as b and c
// templates becoming alike; Figure 59 of the AN shows the b - c mean-ptRel gap still ~0.5 GeV there.
//
// Same windows, templates, data (fake-subtracted in PbPb) and likelihood as the nominal fit
// (fitPtRelCSVv2Cut_PF_PbPb.C, fitPtRelCSVv2Cut_pp_PF.C, included). Per system and window, tagged jets:
//   Asimov   pseudo-data = the MC mixture at its true tagged b fraction, scaled to the tagged data count;
//            the fit error there is the EXPECTED precision at the data's size (incl. Barlow-Beeston)
//   toys A   Poisson fluctuations of the Asimov data, nominal templates     -> data-statistics spread
//   toys B   the same, fitted with templates fluctuated within their MC errors -> data + template statistics
//   data     the nominal fit, and its distance from the MC truth in units of the toy-B RMS
// Everything also as the corrected all-jet purity P = P_tag f_pass / eps_b (the chain's purity).
// Then the window-to-window step 120-150 -> 150-200 GeV in data against the truth step, in units of the
// two windows' toy-B RMS in quadrature (independent jets and independent MC jets).
//
// Usage, from src/plots/bPurity/:  root -l -b -q 'studyCSVv2CutToys_PF.C(0.54, 5.0, 500)'
// Prints only; no output file.
#include "fitPtRelCSVv2Cut_PF_PbPb.C"

namespace ctoy {
using namespace p2d;
struct Row { double data, edata, truth, asErr, meanA, rmsA, meanB, rmsB, fEdgeB, scale; bool ok; };

double rmsOf(const std::vector<double> &v, double &mean){
  mean = 0.; if(v.empty()) return 0.;
  for(double x : v) mean += x; mean /= v.size();
  double s = 0.; for(double x : v) s += (x - mean)*(x - mean); return sqrt(s/v.size());
}
// one tagged window P (one category): Asimov + toys
Row study(const Model &M, Win P, double scale, int nToy, TRandom3 &rng){
  Row r{}; r.scale = scale; r.truth = P.truthB;
  Result rd = fitWin(M, P, P.d); r.data = rd.pur; r.edata = rd.epur;
  // Asimov at the true fractions (b, then c and light at the MC c share), normalised over 0-5 GeV as expectAll
  const double f[NF] = {P.truthB, (1. - P.truthB)*P.rc, (1. - P.truthB)*(1. - P.rc)};
  double A[NPR] = {};
  for(int j = 0; j < nPR; j++) for(int F = 0; F < NF; F++) if(P.t[F].tot > 0.) A[j] += P.nData*f[F]*P.t[F].n[0][j]/P.t[F].tot;
  Win Wa = P; for(int j = 0; j < nPR; j++) Wa.d[0][j] = A[j];
  r.asErr = fitWin(M, Wa, Wa.d).epur;
  std::vector<double> vA, vB; int nEdge = 0;
  for(int t = 0; t < nToy; t++){
    Win Wt = P; for(int j = 0; j < nPR; j++) Wt.d[0][j] = rng.Poisson(A[j]);
    vA.push_back(fitWin(M, Wt, Wt.d).pur);
    Win Wb = Wt;   // same pseudo-data, templates fluctuated within their MC errors
    for(int F = 0; F < NF; F++){ Wb.t[F].tot = 0.;
      for(int j = 0; j < nPR; j++){ Wb.t[F].n[0][j] = TMath::Max(0., rng.Gaus(P.t[F].n[0][j], sqrt(P.t[F].e2[0][j]))); Wb.t[F].tot += Wb.t[F].n[0][j]; } }
    const double pb = fitWin(M, Wb, Wb.d).pur; vB.push_back(pb);
    if(pb < 0.02 || pb > 0.98) nEdge++;
  }
  r.rmsA = rmsOf(vA, r.meanA); r.rmsB = rmsOf(vB, r.meanB); r.fEdgeB = nToy > 0 ? double(nEdge)/nToy : 0.;
  r.ok = true;
  return r;
}
void printSys(const char *name, Row R[], int nw){
  printf("\n==== %s  (tagged purity; corrected all-jet purity P = P_tag f_pass / eps_b in brackets)\n", name);
  printf("  window   | MC truth       | data fit                 | Asimov err | toys A: bias  RMS | toys B: bias  RMS  at-limit | (data - truth) / RMS_B\n");
  for(int w = 0; w < nw; w++){ const Row &r = R[w]; const double s = r.scale;
    printf("  %3.0f-%3.0f  | %.3f [%.3f]  | %.3f +- %.3f [%.3f]    | %.3f      | %+.3f  %.3f     | %+.3f  %.3f  %4.1f%%    | %+.1f\n",
           wLo[w], wHi[w], r.truth, r.truth*s, r.data, r.edata, r.data*s, r.asErr, r.meanA - r.truth, r.rmsA, r.meanB - r.truth, r.rmsB, 100.*r.fEdgeB,
           r.rmsB > 0. ? (r.data - r.truth)/r.rmsB : 0.); }
  // the 120-150 -> 150-200 GeV step, corrected all-jet purity
  const Row &a = R[2], &b = R[3];
  const double dD = b.data*b.scale - a.data*a.scale, dT = b.truth*b.scale - a.truth*a.scale, sg = sqrt(pow(a.rmsB*a.scale, 2) + pow(b.rmsB*b.scale, 2));
  printf("  step 120-150 -> 150-200 GeV, all-jet purity: data %+.3f, MC truth %+.3f, toy-B sigma %.3f -> (data - truth) / sigma = %+.1f\n", dD, dT, sg, sg > 0. ? (dD - dT)/sg : 0.);
}
} // namespace ctoy

void studyCSVv2CutToys_PF(double wp = 0.54, double fitMax = 5.0, int nToy = 500){
  using namespace pbc; using namespace pcut; using namespace ctoy;
  nFit = (int)(fitMax/ptRelBW + 0.5);
  setJetCollection("PFJets");
  TRandom3 rng(20261109);
  const Model &M1 = models[0];
  printf("CSVv2 > %.2f, fit 0-%.1f GeV, %d toys per window, engine %s\n", wp, fitMax, nToy, fitEngineTag() == "" ? "minuit" : fitEngineTag().Data());

  // pp
  {
    setCats(Form("cut%.2f", wp));
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
    if(!fD || !fM || !buildWindows(fD, fM)){ printf("ERROR: pp inputs\n"); return; }
    Row R[NW];
    for(int w = 0; w < NW; w++){ Win P = passWin(W[w]); R[w] = study(M1, P, (P.nData/W[w].nData)/W[w].t[0].eps[1], nToy, rng); }
    printSys("pp", R, NW);
  }
  // PbPb, peripheral to central
  setCats(Form("cut%.2f", wp));
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: PbPb inputs\n"); return; }
  for(int c = NC - 1; c >= 0; c--){
    Row R[NW];
    for(int w = 0; w < NW; w++){
      Win X; double nEffB = 0.;
      if(!buildCls(fD, c, w, X, nEffB)) return;
      Win P = passWin(X);
      P.truthB = X.t[0].eps[1]*X.t[0].tot/(X.t[0].eps[1]*X.t[0].tot + X.t[1].eps[1]*X.t[1].tot + X.t[2].eps[1]*X.t[2].tot);
      R[w] = study(M1, P, (P.nData/X.nData)/X.t[0].eps[1], nToy, rng);
    }
    printSys(Form("PbPb %s", cName[c]), R, NW);
  }
}
