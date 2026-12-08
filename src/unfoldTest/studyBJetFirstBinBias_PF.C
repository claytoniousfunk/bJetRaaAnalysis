// Where does the first-bin closure bias of the PF b-jet unfolding come from? (2026-10-21, user)
//
// With the MC prior (optimalIterations_bJets_PF_MCprior.C) the 80-100 GeV bin over-closes at every
// N in the central classes (+6% in 0-10%, +4% in 10-30% at N = 2; +3% still at N = 10), while the
// bins above converge. This scans the unfolding configuration, same-sample closure exactly as there
// (pseudo-data = the chain's response with its gen rows tilted by (g/100)^-k, data relative errors,
// response untilted, unfoldOnExt of bJetUnfoldExt.h):
//   A  the nominal under/overflow axis [20,70)[70,80) | 80 .. 200 | [200,500], reco floor 70
//   B  fine truth below 80: [20,30,40,50,60,70,80), floor 70
//   C  as B, floor 60   (reco 60-70 enters the measurement)
//   D  nominal axis split at 60: [20,60)[60,70)[70,80), floor 60
//   E  nominal axis, floor 80 (reco 70-80 dropped)
// for tilt 0.3 and each class's data-like tilt (the chain's fitted k, backup chain file), printing
// unfolded / true at 80-100 .. 150-200 GeV for N = 1, 2, 4.
//
// Usage, from src/unfoldTest/:
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");
//                     gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' studyBJetFirstBinBias_PF.C
#include "TFile.h"
#include "TVectorD.h"
#include "../../headers/functions/jetCollectionInputs.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/dataDrivenPrior.h"
#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif
#include "../../headers/functions/bJetUnfoldExt.h"
#include "../../headers/functions/clipResponseOutliers.h"
#include "../../headers/functions/reverseUnfoldReweightCore.h"

namespace fbb {
const char *chainPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/BJetPerZ_PFJets/backup_2026-10-21_preLeakFit/bJetChain_PFJets_PbPb_dedicatedPurity.root";
TH1D* pseudoMeas(const TH2D *P, TH1D *relSrc, const char *name){
  TH1D *pd = rvu::recoOnEdges(P, name);
  for(int b = 1; b < rvu::NEdge; b++){
    int j = relSrc->FindBin(pd->GetBinCenter(b)); double m = relSrc->GetBinContent(j);
    pd->SetBinError(b, m > 0. ? pd->GetBinContent(b)*relSrc->GetBinError(j)/m : 0.);
  }
  return pd;
}
struct Cfg { const char *name; std::vector<double> e; double floor; };
}
using namespace fbb;

void studyBJetFirstBinBias_PF(){
  setJetCollection("PFJets");
  TFile *fR = TFile::Open(phRespPath), *fC = TFile::Open(chainPath);
  if(!fR || !fC){ printf("ERROR: inputs\n"); return; }
  std::vector<double> mid; for(int i = 0; i < rvu::NEdge; i++) if(rvu::edges[i] > 80. - 1e-6 && rvu::edges[i] < 200. + 1e-6) mid.push_back(rvu::edges[i]);
  auto mk = [&](std::vector<double> lo){ std::vector<double> e = lo; for(double x : mid) e.push_back(x); e.push_back(500.); return e; };
  std::vector<Cfg> cfg = {
    {"A nominal, floor 70",          mk({20., 70.}), 70.},
    {"B fine below 80, floor 70",    mk({20., 30., 40., 50., 60., 70.}), 70.},
    {"C fine below 80, floor 60",    mk({20., 30., 40., 50., 60., 70.}), 60.},
    {"D split at 60, floor 60",      mk({20., 60., 70.}), 60.},
    {"E nominal, floor 80",          mk({20., 70.}), 80.},
  };
  for(int s = 1; s <= 2; s++){
    TH2D *r = nullptr; fR->GetObject(Form(phRespMuTagFmt, s), r);
    TH1D *rel = nullptr; fC->GetObject(Form("bJetPt_meas_C%d", s), rel);
    TVectorD *kv = nullptr; fC->GetObject(Form("priorTilt_C%d", s), kv);
    if(!r || !rel || !kv){ printf("ERROR: inputs C%d\n", s); return; }
    TH2D *R = (TH2D*) r->Clone(Form("R%d", s)); R->SetDirectory(nullptr);
    clipResponseOutliers(R, 100., false, Form("C%d", s));
    for(double k : {0.3, (*kv)[0]}){
      TH2D *P = tiltGenRows(R, k, "P");
      TH1D *pd = pseudoMeas(P, rel, "pd"), *tt = rvu::genOnEdges(P, "tt");
      printf("\n==== %s, tilt k = %.2f: unfolded / true at", s == 1 ? "0-10%" : "10-30%", k);
      for(int b = 1; b < rvu::NEdge; b++) if(bReportedBin(rvu::edges[b-1], rvu::edges[b])) printf("  %.0f-%.0f", rvu::edges[b-1], rvu::edges[b]);
      printf("\n");
      for(auto &c : cfg){
        TH2D *Re = rebin2DTo(R, c.e, "Re");
        for(int N : {1, 2, 4}){
          TH1D *U = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(Re, pd, rvu::NEdge, rvu::edges, c.floor, N, "U");
          printf("  %-28s N=%d:", c.name, N);
          for(int b = 1; b < rvu::NEdge; b++) if(bReportedBin(rvu::edges[b-1], rvu::edges[b])){ const double t = tt->GetBinContent(b); printf("  %.3f", t > 0. ? U->GetBinContent(b)/t : 0.); }
          printf("\n");
          delete U;
        }
        delete Re;
      }
      delete P; delete pd; delete tt;
    }
  }
}
