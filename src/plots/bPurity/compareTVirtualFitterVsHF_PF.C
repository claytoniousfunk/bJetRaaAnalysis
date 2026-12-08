// b purity of the nominal-model 2D fit (muon ptRel x 4 CSVv2 categories, MC tagger shapes, c / light at MC)
// done as a GLOBAL CHI2 FIT WITH TVirtualFitter, the pattern of ROOT's tutorial fit2dHist.C (one user FCN summing
// several histograms with shared parameters, MIGRAD through TVirtualFitter), against the HistFactory fit
// (p2dhf::fitHF) and the hand-written Poisson + Barlow-Beeston-lite likelihood (p2d::fitWin, "minuit"), on the
// SAME windows, templates and data (2026-11-23, user: "check if there is a difference between tvirtualfitter and
// histfactor for the b-purity fits", pointing at fit2dHist.C).
// Model per category k and ptRel bin j:  m_kj = N [ f_b B_kj / B + (1 - f_b) (C_kj + L_kj) / (C + L) ]
// Parameters: N (free normalization, like the tutorial's amplitudes) and f_b. Two chi2 definitions:
//   "neyman"  the tutorial's: (d - m)^2 / sigma_d^2, sigma_d^2 = d, empty data cells skipped
//   "neymanMC" the same with the templates' MC variance added to sigma^2 (template statistics, no extra parameters)
// PbPb: the per-event uncorrelated mu-jet pair subtraction of buildCls, f_b x (1 - fake fraction), as the 2D fit.
// Output: rootFiles/bPurityResults/fitEngines_2D_PF<_7bins>.root, h_pur_<HF|minuit|tvf|tvfMC>_<pp|C4..C1>
// (figure: plotPurity_fitEngines_PF.C). Usage, from src/plots/bPurity/:
//   root -l -b -q -e '#define BJET_PT_7BINS 1' compareTVirtualFitterVsHF_PF.C
#include "fitPtRelCSVv2_2D_ppPbPb_PF.C"
#include "tvfChi2Fit.h"   // tvf::fit, the same code as the surface fit with BJET_SS_ENGINE=tvf

void compareTVirtualFitterVsHF_PF(TString cats = "4cat"){
  using namespace pbc;
  RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);
  setvbuf(stdout, nullptr, _IOLBF, 0);
  if(!setCats(cats)) return;
  nFit = nPR;
  setJetCollection("PFJets");
  TFile *fDpp = TFile::Open(Form("%s/%s", repo, dataName)), *fMpp = TFile::Open(Form("%s/%s", repo, mcName));
  TFile *fDpb = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDpp || !fMpp || !fDpb || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  const int NCOL = 5; const char *colName[NCOL] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  const int colCls[NCOL] = {-1, 3, 2, 1, 0};
  int uid = 0;
  const char *eTag[4] = {"HF", "minuit", "tvf", "tvfMC"}, *colTag[NCOL] = {"pp", "C4", "C3", "C2", "C1"};
  double ed[NW + 1]; for(int w = 0; w < NW; w++) ed[w] = wLo[w]; ed[NW] = wHi[NW - 1];
  TH1D *hE[4][NCOL];
  for(int e = 0; e < 4; e++) for(int c = 0; c < NCOL; c++){ hE[e][c] = new TH1D(Form("h_pur_%s_%s", eTag[e], colTag[c]), "", NW, ed); hE[e][c]->SetDirectory(nullptr); }
  printf("\nb purity, 2D %s, MC tagger shapes, %g GeV ptRel bins, fit 0-5 GeV\n", cats.Data(), ptRelBW);
  printf("columns: HistFactory | TVirtualFitter Neyman chi2 (tutorial) | TVirtualFitter chi2 + MC var. | hand-written Poisson+BB (minuit)\n");
  for(int c = 0; c < NCOL; c++){
    if(c == 0 && !buildWindows(fDpp, fMpp)) return;
    printf("\n==== %s\n", colName[c]);
    printf("  window   | HistFactory     | TVF Neyman            chi2/ndf | TVF Neyman+MC         chi2/ndf | minuit Poisson+BB      dev/ndf | TVF-HF  TVF+MC-HF  minuit-HF\n");
    for(int w = 0; w < NW; w++){
      Win X; double ff = 0.;
      if(c == 0) X = W[w];
      else { double nEffB = 0.; if(!buildCls(fDpb, colCls[c], w, X, nEffB)) return; ff = lastFakeFrac; }
      const double s = 1. - ff;
      const p2dhf::HFResult h = p2dhf::fitHF(X, X.d, uid++);
      const tvf::R a = tvf::fit(X, false), b = tvf::fit(X, true);
      const Result m = fitWin(models[1], X, X.d);
      const double pv[4] = {h.pur, m.pur, a.pur, b.pur}, ev[4] = {h.epur, m.epur, a.epur, b.epur};
      for(int e = 0; e < 4; e++){ hE[e][c]->SetBinContent(w + 1, s*pv[e]); hE[e][c]->SetBinError(w + 1, s*ev[e]); }
      printf("  %3.0f-%3.0f  | %.3f +- %.3f | %.3f +- %.3f %7.1f/%-4d | %.3f +- %.3f %7.1f/%-4d | %.3f +- %.3f %7.1f/%-4d | %+.3f  %+.3f  %+.3f\n",
             wLo[w], wHi[w], s*h.pur, s*h.epur, s*a.pur, s*a.epur, a.chi2, a.ndf, s*b.pur, s*b.epur, b.chi2, b.ndf,
             s*m.pur, s*m.epur, m.dev, m.ndf, s*(a.pur - h.pur), s*(b.pur - h.pur), s*(m.pur - h.pur));
    }
  }
  TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/fitEngines_2D_PF%s.root", repo, ptBinTag()), "RECREATE");
  for(int e = 0; e < 4; e++) for(int c = 0; c < NCOL; c++) hE[e][c]->Write();
  TNamed info("info", Form("b purity of all muon-tagged jets, 2D ptRel x CSVv2 (%s), MC tagger shapes, %g GeV ptRel bins, fit 0-5 GeV: HF = HistFactory, minuit = hand-written Poisson + Barlow-Beeston lite (Minuit2), tvf = TVirtualFitter Neyman chi2 (fit2dHist.C), tvfMC = the same + template MC variance", cats.Data(), ptRelBW));
  info.Write(); fo->Close();
}
