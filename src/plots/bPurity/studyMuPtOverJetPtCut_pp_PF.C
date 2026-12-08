// pp PF b purity and b fraction relative to PYTHIA with a muon pT / jet pT cut
// (2026-10-09, user: "try a muon pT / jet pT cut of 0.2 in pp"). Follows
// studyPtRelMuPtJointFit_pp_PF.C (muon-pT slices: the data/PYTHIA purity excess
// sits at low muon pT). The 3D histogram's jet-pT bins ARE the analysis windows,
// so z = pT_mu / pT_jet is approximated per window by a muon-pT cut at
// z x (window centre), on the nearest muon-pT edge, bracketed by z x (low edge)
// and z x (high edge) (a per-jet z cut needs a z axis in the scan).
// Per window and cut: ptRel-only fit (0-3 GeV, nominal per-window smearing, as the
// joint-fit macro), PYTHIA truth purity, and the reco-level b fraction relative
// to PYTHIA,
//   R = (p_data T_data) / (p_MC T_MC),  T = tagged / inclusive jets
// T_data / T_MC without the cut from the chain inputs (as plotTaggedFraction_PF.C:
// data tagged / N_Z over inclusive per N_Z; PYTHIA from h_inclRecoJetPt_[inclRecoMuonTag_]flavor,
// no trigger, since the data are mu12-efficiency corrected), times each side's kept
// fraction under the cut. R = 1: the pp b fraction equals PYTHIA's (same b tag
// efficiency assumed in data and MC).
// Usage, from src/plots/bPurity/:  root -l -b -q 'studyMuPtOverJetPtCut_pp_PF.C(0.2)'
#include "studyPtRelMuPtJointFit_pp_PF.C"
#include "TVectorD.h"

namespace zc {
int edgeAtLeast(double v){ int j = 0; double best = 1e9; for(int k = 0; k <= NY; k++) if(fabs(yE[k] - v) < best){ best = fabs(yE[k] - v); j = k; } return j; }   // nearest muon-pT edge
}
using namespace zc;

void studyMuPtOverJetPtCut_pp_PF(double z = 0.2){
  setJetCollection("PFJets");
  const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *fD = TFile::Open(dataFile), *fM = TFile::Open(mcFile);
  TFile *fI = TFile::Open(Form("%s/src/calculateJetsPerZ/rootFiles/JetsPerZ/jetsPerZSpectra_PFJets_MBcaloMatched_coarseMuEff.root", base));
  if(!fD || !fM || !fI){ printf("ERROR: inputs\n"); return; }
  TVectorD *NZ = (TVectorD*) fI->Get("NZ"); TH1D *inc = (TH1D*) fI->Get("jetsPerZ_fine_pp");
  TH2 *mAll = (TH2*) fM->Get("h_inclRecoJetPt_flavor"), *mTag = (TH2*) fM->Get("h_inclRecoJetPt_inclRecoMuonTag_flavor");
  TH3D *d3 = nullptr; fD->GetObject(h3Name, d3);
  if(!NZ || !inc || !mAll || !mTag || !d3){ printf("ERROR: histograms missing\n"); return; }
  const double win[][2] = {{80,100},{100,120},{120,150},{150,200},{200,300}};
  printf("pp PF, muon pT / jet pT > %.2f (muon-pT cut at z x window centre; brackets z x low / high edge)\n", z);
  printf(" window  cut    kept data/MC | purity  truth  ratio  chi2  | T_data/T_MC | R = b frac data/PYTHIA\n");
  for(auto &w : win){
    const double lo = w[0], hi = w[1], sg = axisSigmaPPPFFor(lo, hi);
    // tag rates without the cut
    double incl = 0; for(int i = 1; i <= inc->GetNbinsX(); i++){ double c = inc->GetBinCenter(i); if(c > lo && c < hi) incl += inc->GetBinContent(i); }
    const int z1 = d3->GetZaxis()->FindBin(lo + 1e-6), z2 = d3->GetZaxis()->FindBin(hi - 1e-6);
    const double tagD = d3->Integral(0, d3->GetNbinsX() + 1, 0, d3->GetNbinsY() + 1, z1, z2)/(*NZ)[0];
    const int x1 = mAll->GetXaxis()->FindBin(lo + 1e-6), x2 = mAll->GetXaxis()->FindBin(hi - 1e-6);
    const double TD = tagD/incl, TM = mTag->Integral(x1, x2, 0, -1)/mAll->Integral(x1, x2, 0, -1);
    TH2D *d = proj2(fD, h3Name, lo, hi), *b = sumFl(fM, {"b", "bGS"}, lo, hi), *l = sumFl(fM, {"c", "u", "d", "s", "g"}, lo, hi);
    TH2D *bs = smear2(b, sg, 11 + (unsigned) lo), *ls = smear2(l, sg, 23 + (unsigned) lo);
    Grid D = toGrid(d), Bg = toGrid(bs), Lg = toGrid(ls);
    double nDall = 0, nMall = 0; for(int a = 0; a < NX; a++) for(int j = 0; j < NY; j++){ nDall += D.c[a][j]; nMall += Bg.c[a][j] + Lg.c[a][j]; }
    std::vector<std::pair<const char*, int>> cuts = {{"none", 0}, {"z lo", edgeAtLeast(z*lo)}, {"z mid", edgeAtLeast(z*0.5*(lo + hi))}, {"z hi", edgeAtLeast(z*hi)}};
    for(auto &cu : cuts){
      const int jc = cu.second;
      Grid Ds, Bs, Ls;
      for(int a = 0; a < NX; a++) for(int j = jc; j < NY; j++){ Ds.c[a][j] = D.c[a][j]; Ds.e2[a][j] = D.e2[a][j]; Bs.c[a][j] = Bg.c[a][j]; Bs.e2[a][j] = Bg.e2[a][j]; Ls.c[a][j] = Lg.c[a][j]; Ls.e2[a][j] = Lg.e2[a][j]; }
      double nb = 0, nl = 0, nd = 0; for(int a = 0; a < NX; a++) for(int j = jc; j < NY; j++){ nb += Bs.c[a][j]; nl += Ls.c[a][j]; nd += Ds.c[a][j]; }
      Tw B = weight(Bs, 0.), L = weight(Ls, 0.); Best bb;
      for(double f = 0.; f <= 1.0001; f += 0.002){ int n; double c = chi2(Ds, B, L, f, 1, n); if(c < bb.c){ bb.c = c; bb.f = f; bb.ndf = n - 1; } }
      const double pu = purity05(Ds, B, bb.f), tr = nb/(nb + nl), kD = nd/nDall, kM = (nb + nl)/nMall;
      const double R = (pu/tr)*(TD/TM)*(kD/kM);
      printf(" %3.0f-%-3.0f %-5s >%4.1f  %.2f/%.2f | %.3f  %.3f  %.2f  %4.1f/%d |    %.3f    | %.2f\n", lo, hi, cu.first, yE[jc], kD, kM, pu, tr, pu/tr, bb.c, bb.ndf, (TD/TM)*(kD/kM), R);
    }
    delete d; delete b; delete l; delete bs; delete ls;
  }
}
