// Does the g->bb share of the b template cause the central high-pT purity drop? (2026-11-09, user: "Yes,
// refit", after studyCentralSoftening_PF.C found the central data above 150 GeV short of the MC's
// high-ptRel (3.5-4.5 GeV) tail and of wide-DeltaR muons, where pp agrees: the nominal b template carries
// the natural g->bb share + 0.175, set in pp, and g->bb muons are the broad ones.)
//
// The nominal CSVv2-cut fit (fitPtRelCSVv2Cut_PF_PbPb.C / fitPtRelCSVv2Cut_pp_PF.C, included; same data,
// fake subtraction, templates and likelihood) with the b template's g->bb share
//   nominal  natural + 0.175
//   natural  natural share (gsShift = 0)
//   FC only  flavor creation only (gsShift = -1, clamped at 0)
//   relative natural x 1.175 (the b-jet shapes paper's 15-20% relative MC underestimate, arXiv:2210.08547) and x 1.175 (1 -+ 0.2)
// pp and the four classes, 80-300 GeV. Per variant: corrected all-jet purity P = P_tag f_pass / eps_b
// (eps_b of that b template), tagged purity, deviance / ndf of the tagged fit, <ptRel> of the tagged b
// template. Same data in every variant, so the deviances compare directly (one free parameter each).
// Usage, from src/plots/bPurity/:  root -l -b -q 'studyCentralGS_PF.C(0.54)'   Prints only.
#include "fitPtRelCSVv2Cut_PF_PbPb.C"

void studyCentralGS_PF(double wp = 0.54, double fitMax = 5.0){
  using namespace pbc; using namespace pcut;
  nFit = (int)(fitMax/ptRelBW + 0.5);
  setJetCollection("PFJets");
  setCats(Form("cut%.2f", wp));
  TFile *fPP = TFile::Open(Form("%s/%s", repo, dataName)), *fPY = TFile::Open(Form("%s/%s", repo, mcName));
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fPP || !fPY || !fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  const Model &M1 = models[0];
  const int NV = 6; const double shift[NV] = {0.175, 0., -1., 0., 0., 0.}, mult[NV] = {0., 0., 0., 1.175, 0.94, 1.41};
  const char *vName[NV] = {"old nominal (+0.175)", "natural", "FC only", "natural x 1.175", "x 0.94 (x1.175 -20%)", "x 1.41 (x1.175 +20%)"};
  const char *sysName[5] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}; const int sysCls[5] = {-1, 3, 2, 1, 0};
  double P[5][NW][NV], E[5][NW][NV], PT[5][NW][NV], D[5][NW][NV], MB[5][NW][NV], truth[5][NW]; int ndf[5][NW];
  for(int v = 0; v < NV; v++){
    gsShift = shift[v]; gsMult = mult[v];
    for(int s = 0; s < 5; s++){
      const int c = sysCls[s];
      if(c < 0 && !buildWindows(fPP, fPY)) return;
      for(int w = 0; w < NW; w++){
        Win X; double nEffB = 0.;
        if(c < 0) X = W[w]; else if(!buildCls(fD, c, w, X, nEffB)) return;
        Win Pw = passWin(X);
        Result r = fitWin(M1, Pw, Pw.d);
        const double sc = (Pw.nData/X.nData)/X.t[0].eps[1];
        P[s][w][v] = r.pur*sc; E[s][w][v] = r.epur*sc; PT[s][w][v] = r.pur; D[s][w][v] = r.dev; ndf[s][w] = r.ndf;
        double sb = 0., sx = 0.; for(int j = 0; j < nPR; j++){ sb += Pw.t[0].n[0][j]; sx += Pw.t[0].n[0][j]*(ptRelBW*(j + 0.5)); } MB[s][w][v] = sb > 0. ? sx/sb : 0.;
        if(v == 1) truth[s][w] = X.truthB;   // MC b fraction of all muon-tagged jets at the natural share
      }
    }
  }
  gsShift = 0.175; gsMult = 1.175;
  printf("\nCSVv2 > %.2f, fit 0-%.1f GeV. All-jet purity P = P_tag f_pass / eps_b; dev/ndf of the tagged fit; <ptRel> of the tagged b template\n", wp, fitMax);
  for(int s = 0; s < 5; s++){
    printf("\n==== %s\n  window   | MC b frac |", sysName[s]); for(int v = 0; v < NV; v++) printf(" %-34s|", vName[v]); printf("\n");
    for(int w = 0; w < NW; w++){
      printf("  %3.0f-%3.0f  |   %.3f   |", wLo[w], wHi[w], truth[s][w]);
      for(int v = 0; v < NV; v++) printf(" %.3f+-%.3f  dev %5.1f/%d  <b> %.2f |", P[s][w][v], E[s][w][v], D[s][w][v], ndf[s][w], MB[s][w][v]);
      printf("\n");
    }
  }
  printf("\nR_Z(b) proxy (reco level): [P_class / P_pp](variant) / [P_class / P_pp](nominal), 80-100 100-120 120-150 150-200 200-300\n");
  for(int v = 1; v < NV; v++){ printf("  %s\n", vName[v]); for(int s = 1; s < 5; s++){ printf("    %-7s", sysName[s]); for(int w = 0; w < NW; w++) printf("  %.3f", (P[s][w][v]/P[0][w][v])/(P[s][w][0]/P[0][w][0])); printf("\n"); } }
  printf("\nsummed deviance 80-300 GeV per system (40 ndf)\n");
  for(int v = 0; v < NV; v++){ printf("  %-22s", vName[v]); double tot = 0.; for(int s = 0; s < 5; s++){ double d = 0.; for(int w = 0; w < NW; w++) d += D[s][w][v]; tot += d; printf("  %6.1f", d); } printf("   total %6.1f\n", tot); }
  printf("\nall-jet purity relative to 120-150 GeV (step to 150-200, 200-300), per variant\n");
  for(int s = 0; s < 5; s++){ printf("  %-7s", sysName[s]);
    for(int v = 0; v < NV; v++) printf("  %s: %+.3f %+.3f", v == 0 ? "nom" : v == 1 ? "nat" : v == 2 ? "FC" : v == 3 ? "x1.175" : v == 4 ? "x0.94" : "x1.41", P[s][3][v] - P[s][2][v], P[s][4][v] - P[s][2][v]);
    printf("   | MC truth %+.3f %+.3f\n", truth[s][3] - truth[s][2], truth[s][4] - truth[s][2]); }
}
