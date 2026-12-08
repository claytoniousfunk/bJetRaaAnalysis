// Muon ptRel shapes of the two b-jet production classes inside the b template (2026-11-05, user: "let's also make an
// analogous plot between flavor-creation/flavor-excitation and gluon-splitting b-jets"): b jets NOT from gluon splitting
// (flavor creation + flavor excitation, the scan's "bJets") against b jets from g->bb ("bGSJets"), and the nominal b
// template, their mixture at the natural g->bb share x 1.175 (gsMult, nominal since 2026-11-09), as the fit uses it.
//
// Same samples, windows, selections and layout as plotTemplateShapesByFlavor_PF.C (included; drawShapeFigure): PYTHIA
// DiJet for pp; PYTHIA+HYDJET DiJet + BJet + MuJet combined by effective entries per class (`combined` of
// fitPtRelCSVv2Cut_PF_PbPb.C); the nominal template is X.t[0] of buildPP / buildPb. Two blocks: all muon-tagged jets and
// CSVv2 > wp. Unit area over ptRel 0-5 GeV, MC statistical errors; below, g->bb / FC+FEX and nominal / FC+FEX. Cell
// text: mean ptRel per curve and the natural g->bb share of the b jets in that selection (pp: PYTHIA; PbPb: the DiJet
// sample, which sets the fit's flavor fractions).
//
// FC + FEX = flavor creation + flavor excitation.
//
// Figures: figures/bPurity/PFJets_PbPb/csvV2/templateShapes/bTemplateShapes_FCvsGS_<pp|PbPb_C<i>>_wp<cut>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotBTemplateShapesFCvsGS_PF.C(0.54)'
#include "plotTemplateShapesByFlavor_PF.C"

namespace bgs {
using namespace tshape; using namespace plow;
// natural g->bb share of the b jets in CSVv2 category k (k < 0: all) from FC and GS counts
double gsShare(const double nFC[][NPR], const double nGS[][NPR], int k){
  double f = 0., g = 0.;
  for(int m = 0; m < K; m++) if(k < 0 || m == k) for(int j = 0; j < nPR; j++){ f += nFC[m][j]; g += nGS[m][j]; }
  return f + g > 0. ? g/(f + g) : 0.;
}
// window of three "templates": 0 = FC + FEX, 1 = g->bb, 2 = nominal b template
void setTpl(p2d::Tpl &t, const double n[][NPR], const double e2[][NPR]){ t = p2d::Tpl(); for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ t.n[k][j] = TMath::Max(0., n[k][j]); t.e2[k][j] = e2[k][j]; } }
} // namespace bgs

// 2026-12-07 (user): only the all-muon-tagged-jets block, the 8 windows of the fit (tshape::NG) and its 0.2 GeV bins;
// outputs bTemplateShapes_FCvsGS_<sys>_ptRel.pdf
void plotBTemplateShapesFCvsGS_PF(double wp = 0.54){
  using namespace bgs; using namespace tshape; using namespace plow; using namespace pcut;
  setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  const int NR = 1 + NC, NB = 2;
  const char *rName[NR] = {"PYTHIA 8, pp", "PYTHIA 8 + HYDJET, 50-80%", "PYTHIA 8 + HYDJET, 30-50%", "PYTHIA 8 + HYDJET, 10-30%", "PYTHIA 8 + HYDJET, 0-10%"};
  const char *rFile[NR] = {"pp", "PbPb_C4", "PbPb_C3", "PbPb_C2", "PbPb_C1"};
  const TString wpS = TString::Format("%.2f", wp), wpTag = TString("wp") + TString(wpS).ReplaceAll(".", "p");
  Cell cell[NR][NB][tshape::NG];
  double share[NR][NB][tshape::NG] = {};
  auto fillCells = [&](int r, const Win &X, const double nFC[][NPR], const double nGS[][NPR], const char *id, int w){
    for(int b = 0; b < NB; b++){
      const int k = b == 0 ? -1 : 1;
      cell[r][b][w] = makeCell(X, k, Form("%s_%d_%d", id, b, w), 3);
      share[r][b][w] = gsShare(nFC, nGS, k);
      cell[r][b][w].note = Form("g#rightarrowb#bar{b} %.2f", share[r][b][w]);
    }
  };
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
    if(!fD || !fM || fD->IsZombie() || fM->IsZombie()){ printf("ERROR: pp inputs\n"); return; }
    for(int w = 0; w < tshape::NG; w++){
      Win N; if(!buildPP(fD, fM, gLo[w], gHi[w], N)) return;
      double nFC[KMAX][NPR] = {}, eFC[KMAX][NPR] = {}, nGS[KMAX][NPR] = {}, eGS[KMAX][NPR] = {};
      if(!fillCounts(fM, {Form("%s_bJets", h3)}, gLo[w], gHi[w], nFC, eFC)) return;
      if(!fillCounts(fM, {Form("%s_bGSJets", h3)}, gLo[w], gHi[w], nGS, eGS)) return;
      Win X; setTpl(X.t[0], nFC, eFC); setTpl(X.t[1], nGS, eGS); X.t[2] = N.t[0];
      fillCells(0, X, nFC, nGS, "pp", w);
    }
  }
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
    for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
    if(!fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: PbPb inputs\n"); return; }
    for(int i = 0; i < NC; i++){
      const int c = NC - 1 - i;   // 50-80% first
      for(int w = 0; w < tshape::NG; w++){
        Win N; double nb = 0., nl = 0.; if(!buildPb(fD, c, gLo[w], gHi[w], N, nb, nl)) return;
        Arr sFC, sGS, dFC, dGS;
        if(!combined(0, c, gLo[w], gHi[w], sFC) || !combined(1, c, gLo[w], gHi[w], sGS)) return;
        if(!fillArr(fS[0], names(h3, gMembers[0], c), gLo[w], gHi[w], dFC) || !fillArr(fS[0], names(h3, gMembers[1], c), gLo[w], gHi[w], dGS)) return;
        Win X; setTpl(X.t[0], sFC.n, sFC.e2); setTpl(X.t[1], sGS.n, sGS.e2); X.t[2] = N.t[0];
        fillCells(1 + i, X, dFC.n, dGS.n, cTag[c], w);
      }
    }
  }
  const char *bName[NB] = {"all muon-tagged jets", "CSVv2-tagged"};
  for(int b = 0; b < NB; b++){
    printf("\n%s: mean ptRel (GeV) FC+FEX / g->bb / nominal b  {natural g->bb share}  [effective MC entries FC+FEX / g->bb]\n", bName[b]);
    for(int r = 0; r < NR; r++){
      printf("  %-26s", rName[r]);
      for(int w = 0; w < tshape::NG; w++){ Cell &C = cell[r][b][w]; printf("  %.2f/%.2f/%.2f {%.2f} [%.0f/%.0f]", C.mean[0], C.mean[1], C.mean[2], share[r][b][w], C.neff[0], C.neff[1]); }
      printf("\n");
    }
  }
  const int colF[3] = {TColor::GetColor(okabeHex[1]), TColor::GetColor(okabeHex[3]), TColor::GetColor(okabeHex[0])};   // FC+FEX orange (the b colour), g->bb bluish green, nominal black
  const int ls[3] = {1, 2, 3};
  const char *lab[3] = {"FC+FEX", "g#rightarrowb#bar{b}", "nominal"};
  const char *legLab[3] = {"FC+FEX", "g#rightarrowb#bar{b}", "nominal"};
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/templateShapes/", repo); gSystem->mkdir(outDir, true);
  for(int r = 0; r < NR; r++) drawShapeFigure(cell[r], Form("bgs_%s", rFile[r]), colF, ls, lab, legLab, "/ FC+FEX", rName[r], wpS.Data(), 3.9,
                                              outDir + Form("bTemplateShapes_FCvsGS_%s_ptRel", rFile[r]) + ".pdf", false, 0., true);   // all muon-tagged jets only (2026-12-07)
}
