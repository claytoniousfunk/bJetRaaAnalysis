// Systematic uncertainties of the CALO-jet b jets per Z and of b / inclusive:
// PbPb classes, PbPb/pp and R_CP (0-10/10-30/30-50% over 50-80%), in the
// framework of inclusiveJetsPerZSys_caloJets.C.
//
// The nominal is bJetChain_caloJets_PbPb.C's output (run it first). Only the
// steps a source varies are redone here, all downstream of the purity fit:
// the unfolding of the purity-weighted muon-tagged spectrum with the class's
// muon-tagged b response (reco floor 70 GeV, Bayes N = 1 as the chain). The
// nominal unfolding is rebuilt and checked against the chain's bJetPt_unf_C*
// before anything else runs. The corrections after the unfolding (muon
// efficiency, tag frequency, N_Z) are constants per bin and cancel in every
// relative shift, so a variation of the unfolded spectrum is a variation of
// the b jets per Z.
//
// SOURCES on the b spectrum, PbPb side computed here, pp side read from the pp
// chain's file (bJetSpectrum_inclusive_caloJets_pp.root, h_incl_sysRel_*).
// "corr" = the same variation on both sides of a ratio, ratio per variation;
// "uncorr" = quadrature.
//   bPurity        PbPb: purity x (1 +/- total purity systematic of
//                  systematics_caloJets_PbPb.C), unfolded, envelope. NOTE that
//                  macro's nominal fit (0.98-quantile range, widened light
//                  template) is not the chain's stop-gap fit (0-5 GeV, shared
//                  templates); its RELATIVE uncertainty is carried over. uncorr
//   JEU            gen-level shifted/nominal of the inclusive MC spectrum
//                  unfolded with the JEU-shifted reco (rootFiles/JEU, the
//                  files the inclusive and pp b chains use), at the b chain's
//                  N (PbPb 1, pp 2); signed, so it is corr within PbPb and,
//                  with jeuPPCorr, between pp and PbPb (the deck's inclusive
//                  panel is the JEUppCorr one). In b / inclusive the same
//                  shifts enter the inclusive side at ITS N (pp 4 = the
//                  largest stored, inclusive nominal is 7; PbPb 2,3,2,4), so
//                  the scale shift cancels up to the N and slope difference.
//                  As in pp, the shift is measured on all-flavor MC.     corr
//   JER            PbPb only: response reco axis smeared by an extra Gaussian
//                  of 0.663 x its own resolution (20% worse), as the
//                  inclusive macro; the pp b chain carries no spectrum JER.
//                  corr within PbPb.
//   iterations     PbPb: N = 2 against the nominal N = 1 (N - 1 = 0 does not
//                  exist); pp: N = 2 +/- 1 from the file.              uncorr
//   responseStat   RMS over Poisson toys of the fine response matrix.  uncorr
//   muonTagFreq    binomial MC statistics of f(gen pT).                uncorr
//   turnOn         pp only, from the file (70-80 GeV correction).      uncorr
//   muonEff        the SINGLE-muon reco+ID efficiency: b per Z goes as
//                  epsilon (1/epsilon on the spectrum, 1/epsilon^2 in N_Z), and
//                  so does b / inclusive (1/epsilon). Simulation binomial error
//                  for every system, pp 0.0103/0.9708, PbPb as the inclusive
//                  macro's muEffErr / muEff.                            uncorr
//   NZstat         1/sqrt(N_Z raw), b per Z only, from the inclusive file.
//   massWindow     N_Z in 70-110, ratios of b per Z only, inclusive file. corr
// b / INCLUSIVE adds the inclusive side from inclJetsPerZSys_caloJets
// (_JEUppCorr_tilt0p3, the chain's inclusive input): iterations, responseStat,
// JER, fakeJets, stitchWindow, stitchNormStat, recoFloor, each in quadrature
// across the two systems (that file stores unsigned per-system values, so the
// inclusive macro's own class correlations are not used here: conservative).
// N_Z cancels in b / inclusive, so NZstat, massWindow and the N_Z part of the
// muon efficiency do not enter.
// Totals: quadrature. Before the total, every source that shows no trend
// with jet pT (F-test, headers/plotting/flattenSystematic.h) is replaced by
// its mean over the populated bins: bin-to-bin jumps are statistics of the
// variation, not a pT dependence (flattenSources).
//
// NOT INCLUDED: the chain's template stop-gaps (shared class groups, borrowed
// light shape), the fake-ptRel (T2+T3) subtraction and the bGS enhancement
// (neither applied in the PbPb chain yet), the centrality calibration, the
// unfolding prior.
//
// Output  rootFiles/systematics/bJetsPerZSys_caloJets<sfx>.root
//           h_nom_<q>, h_statRel_<q>, h_sysRel_<src>_<q>, h_sysRel_total_<q>
//           q = b_{pp,C1..C4}, b_PbPbOverPP_C1..C4, b_RCP_C1..C3,
//               bOverIncl_PbPbOverPP_C1..C4, bOverIncl_RCP_C1..C3
//         figures/systematics/bJetsPerZSys_caloJets_{b_spectra,b_C1,b_PbPbOverPP,
//           b_RCP,bOverIncl_PbPbOverPP,bOverIncl_RCP}<sfx>.pdf     breakdowns
//         figures/bJetsPerZ_caloJets/bJetsPerZ_caloJets_spectra_withSys<sfx>.pdf   spectra, pp overlaid
//         figures/bJetsPerZ_caloJets/{bJetsPerZ,bOverIncl}_caloJets_
//           {PbPbOverPP,RCP}_withSys<sfx>.pdf                     ratio panels
//         figures/bJetsPerZ_caloJets/bJetFraction_caloJets_{withSys,overlay}<sfx>.pdf
//           the b-jet fraction b/incl per system (q = bOverIncl_<sys>)
//
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' \
//        'bJetsPerZSys_caloJets_PbPb.C(true)'      // JEU pp-PbPb correlated (default)
//   ... 'bJetsPerZSys_caloJets_PbPb.C(false)'       // JEU pp-PbPb uncorrelated
//   ... 'bJetsPerZSys_caloJets_PbPb.C(true,"_dedicatedPurity")'   // the chain variant with the dedicated purity

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TMath.h"
#include "TRandom3.h"
#include "TSystem.h"
#include "TColor.h"
#include <vector>
#include <cmath>
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/flattenSystematic.h"
#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif

namespace bjs {

TString chainPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/BJetPerZ_caloJets/bJetChain_caloJets_PbPb.root";   // + chainTag
const char *respPath  = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_caloJets_manualJEC_muTaggedJets_oddEvents_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-2_ultraFineCentBins.root";
const char *purSysPath= "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bPuritySys_caloJets_PbPb.root";
const char *ppBPath   = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/CorrectedBJetSpectra/Data/bJetSpectrum_inclusive_caloJets_pp.root";
const char *jeuPbPbPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/JEU/unfold_PYTHIAHYDJET_caloJets_JEUShift.root";
const char *jeuPPPath   = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/JEU/unfold_PYTHIA_caloJets_JEUShift.root";
const char *inclSysPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/inclJetsPerZSys_caloJets_JEUppCorr_tilt0p3.root";
const char *outDir    = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/";
const char *figSysDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/systematics/";
TString figDir    = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bJetsPerZ_caloJets/";   // + chainTag

const int NEdge = 10; const double edges[NEdge] = {50,60,70,80,100,120,150,200,300,500};
const int NB = NEdge - 1;
const double ptReportMin = 80., ptDrawMax = 200., recoFloor = 70.;
const int NS = 5;
const char *sysTag[NS]   = {"pp", "C1", "C2", "C3", "C4"};
const char *sysLabel[NS] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
const int    nIterB[NS]    = {2, 1, 1, 1, 1};           // b chains: pp (unfoldBJetSpectrum_caloJets_pp.C), PbPb (bJetChain)
const int    nIterIncl[NS] = {4, 2, 3, 2, 4};           // inclusive tilt:0.3 optimum, pp capped at the stored N = 4 (nominal 7)
const double muEff[NS]     = {0.9708, 0.8627, 0.9069, 0.9856, 0.9778};
const double muEffErr[NS]  = {0.0103, 0.0264, 0.0205, 0.0114, 0.0127};   // binomial, simulation (inclusive macro)
const double jerExtra = 0.663;
const int    nToys = 200, toySeed = 20261005;
const bool   flattenSources = true;   // sources without a pT trend -> their mean (flattenSystematic.h)

bool reported(int b){ return edges[b-1] >= ptReportMin - 1e-6; }   // b = 1..NB

// ---- pieces of the chain, copied so the nominal is reproduced exactly ---------
TH2D* sliceSum2(TFile *f, const char *base, int ci, const char *tag){
  TH2D *s = nullptr;
  for(int si = coarseSliceLo[ci]; si <= coarseSliceHi[ci]; si++){
    TH2D *h = nullptr; f->GetObject(Form("%s_C%d", base, si), h);
    if(!h) continue;
    if(!s){ s = (TH2D*) h->Clone(Form("%s_%s_%d", base, tag, ci)); s->SetDirectory(nullptr); } else s->Add(h);
  }
  return s;
}
TH2D* rebin2D(TH2D *h, const char *name){
  TH2D *r = new TH2D(name, "", NB, edges, NB, edges); r->SetDirectory(nullptr); r->Sumw2();
  for(int ix = 1; ix <= h->GetNbinsX(); ix++) for(int iy = 1; iy <= h->GetNbinsY(); iy++){
    double c = h->GetBinContent(ix, iy); if(c == 0.) continue;
    int bx = r->GetXaxis()->FindBin(h->GetXaxis()->GetBinCenter(ix)), by = r->GetYaxis()->FindBin(h->GetYaxis()->GetBinCenter(iy));
    if(bx < 1 || bx > NB || by < 1 || by > NB) continue;
    r->SetBinContent(bx, by, r->GetBinContent(bx, by) + c);
    r->SetBinError(bx, by, std::hypot(r->GetBinError(bx, by), h->GetBinError(ix, iy)));
  }
  return r;
}
// the chain's unfolding step: floor on the reco side of R and of the input
TH1D* unfoldB(TH2D *R, TH1D *meas, int N, const char *name){
  TH1D *truth = R->ProjectionY(Form("%s_t", name), 1, NB); truth->SetDirectory(nullptr);
  TH2D *Rt = (TH2D*) R->Clone(Form("%s_Rt", name)); Rt->SetDirectory(nullptr);
  for(int ix = 1; ix <= NB; ix++) if(edges[ix] <= recoFloor + 1e-6) for(int iy = 1; iy <= NB; iy++){ Rt->SetBinContent(ix, iy, 0.); Rt->SetBinError(ix, iy, 0.); }
  TH1D *measMC = Rt->ProjectionX(Form("%s_m", name), 1, NB); measMC->SetDirectory(nullptr);
  TH1D *in = (TH1D*) meas->Clone(Form("%s_in", name)); in->SetDirectory(nullptr);
  for(int b = 1; b <= NB; b++) if(edges[b] <= recoFloor + 1e-6){ in->SetBinContent(b, 0.); in->SetBinError(b, 0.); }
  RooUnfoldResponse resp(measMC, truth, Rt, Form("%s_resp", name), "");
  RooUnfoldBayes unf(&resp, in, N);
  unf.SetVerbose(0);
  TH1D *U = (TH1D*) unf.Hunfold()->Clone(name); U->SetDirectory(nullptr);
  delete truth; delete Rt; delete measMC; delete in;
  return U;
}
// extra Gaussian smearing of the reco axis of the FINE matrix (inclusive macro)
TH2D* smearResp(TH2D *r, const char *name){
  TH2D *o = (TH2D*) r->Clone(name); o->Reset(); o->SetDirectory(nullptr);
  TAxis *ax = r->GetXaxis();
  for(int iy = 1; iy <= r->GetNbinsY(); iy++){
    double g = r->GetYaxis()->GetBinCenter(iy), sw = 0., s1 = 0., s2 = 0.;
    for(int ix = 1; ix <= r->GetNbinsX(); ix++){
      double w = r->GetBinContent(ix, iy); if(w <= 0.) continue;
      double x = ax->GetBinCenter(ix)/g; sw += w; s1 += w*x; s2 += w*x*x;
    }
    if(sw <= 0.) continue;
    double mean = s1/sw, sig = jerExtra*sqrt(TMath::Max(0., s2/sw - mean*mean))*g;
    for(int ix = 1; ix <= r->GetNbinsX(); ix++){
      double w = r->GetBinContent(ix, iy); if(w <= 0.) continue;
      double e2 = pow(r->GetBinError(ix, iy), 2), x0 = ax->GetBinCenter(ix);
      if(sig <= 0.){ o->SetBinContent(ix, iy, o->GetBinContent(ix, iy) + w); continue; }
      for(int jx = 0; jx <= r->GetNbinsX()+1; jx++){
        double lo = (jx == 0) ? -1e9 : ax->GetBinLowEdge(jx), hi = (jx == r->GetNbinsX()+1) ? 1e9 : ax->GetBinUpEdge(jx);
        double p = 0.5*(TMath::Erf((hi - x0)/(sqrt(2.)*sig)) - TMath::Erf((lo - x0)/(sqrt(2.)*sig)));
        if(p < 1e-9) continue;
        o->SetBinContent(jx, iy, o->GetBinContent(jx, iy) + p*w);
        o->SetBinError(jx, iy, sqrt(pow(o->GetBinError(jx, iy), 2) + p*p*e2));
      }
    }
  }
  return o;
}
// sum a fine histogram into the b-jet edges
TH1D* rebinEdges(TH1D *h, const char *name){
  TH1D *o = new TH1D(name, "", NB, edges); o->SetDirectory(nullptr); o->Sumw2();
  for(int i = 1; i <= h->GetNbinsX(); i++){
    int j = o->FindBin(h->GetBinCenter(i)); if(j < 1 || j > NB) continue;
    o->SetBinContent(j, o->GetBinContent(j) + h->GetBinContent(i));
    o->SetBinError(j, sqrt(pow(o->GetBinError(j), 2) + pow(h->GetBinError(i), 2)));
  }
  return o;
}
// signed relative shift var/nom - 1 per bin (0 where the nominal is empty)
std::vector<double> shift(TH1D *var, TH1D *nom){
  std::vector<double> d(NB, 0.);
  for(int i = 1; i <= NB; i++){ double n = nom->GetBinContent(i); d[i-1] = n > 0. ? var->GetBinContent(i)/n - 1. : 0.; }
  return d;
}
std::vector<double> relFromFile(TFile *f, const char *name, bool required = true){
  std::vector<double> u(NB, 0.);
  TH1D *h = nullptr; f->GetObject(name, h);
  if(!h){ if(required) printf("WARNING: %s missing in %s\n", name, f->GetName()); return u; }
  if(h->GetNbinsX() != NB){ printf("ERROR: %s has %d bins, expected %d\n", name, h->GetNbinsX(), NB); return u; }
  for(int i = 1; i <= NB; i++) u[i-1] = fabs(h->GetBinContent(i));
  return u;
}

// ---- sources ---------------------------------------------------------------------
typedef std::vector<std::vector<double>> VV;          // [sys][bin]
typedef std::vector<VV> VVV;                          // [var][sys][bin]
VV zeroVV(){ return VV(NS, std::vector<double>(NB, 0.)); }
struct Source {
  TString name, label;
  bool corr = true, ppUncorr = false, ratioOnly = false, nzOnly = false;
  VVV d;                 // b side, signed per variation (corr)
  VV  u = zeroVV();      // b side, unsigned (uncorr)
  VVV di;                // inclusive side, signed per variation (JEU)
  VV  ui = zeroVV();     // inclusive side, unsigned
  VV  ratioVal;          // [q 5..11][bin], ratioOnly (massWindow)
};

// quantities: 0..4 b per Z spectra; 5..8 b PbPb/pp C1..C4; 9..11 b RCP C1..C3;
// 12..15 b/incl PbPb/pp C1..C4; 16..18 b/incl RCP C1..C3;
// 19..23 the b-jet FRACTION b/incl per system (pp, C1..C4)
const int NQ = 24;
void qSys(int q, int &a, int &b, bool &bi){
  if(q >= 19){ bi = true; a = q - 19; b = -1; return; }
  bi = q >= 12;
  int r = bi ? q - 12 + 5 : q;
  if(r < 5){ a = r; b = -1; } else if(r < 9){ a = r - 4; b = 0; } else { a = r - 8; b = 4; }
}
TString qTag(int q){
  int a, b; bool bi; qSys(q, a, b, bi);
  TString p = bi ? "bOverIncl" : "b";
  if(b < 0) return Form("%s_%s", p.Data(), sysTag[a]);
  return Form("%s_%s_C%d", p.Data(), b == 0 ? "PbPbOverPP" : "RCP", a);
}
TString qLabel(int q){
  int a, b; bool bi; qSys(q, a, b, bi);
  if(b < 0) return bi ? Form("#it{b}-jet fraction, %s", sysLabel[a]) : TString(sysLabel[a]);
  return Form("%s%s / %s", bi ? "#it{b} / inclusive, " : "", sysLabel[a] + 5, b == 0 ? "pp" : "50-80%");
}
double relOf(const Source &S, int q, int i){
  int a, b; bool bi; qSys(q, a, b, bi);
  if(S.ratioOnly){ if(bi || b < 0) return 0.; return S.ratioVal[q-5][i]; }
  if(bi && S.nzOnly) return 0.;
  if(!S.corr){
    double ua = S.u[a][i], ub = b < 0 ? 0. : S.u[b][i];
    double ia = bi ? S.ui[a][i] : 0., ib = (bi && b >= 0) ? S.ui[b][i] : 0.;
    return sqrt(ua*ua + ub*ub + ia*ia + ib*ib);
  }
  double m = 0., ma = 0., mb = 0.;
  for(size_t v = 0; v < S.d.size(); v++){
    double ra = 1. + S.d[v][a][i], rb = b < 0 ? 1. : 1. + S.d[v][b][i];
    if(bi && v < S.di.size()){ ra /= 1. + S.di[v][a][i]; if(b >= 0) rb /= 1. + S.di[v][b][i]; }
    m  = TMath::Max(m, fabs(ra/rb - 1.));
    ma = TMath::Max(ma, fabs(ra - 1.)); if(b >= 0) mb = TMath::Max(mb, fabs(rb - 1.));
  }
  double r = (S.ppUncorr && b == 0) ? sqrt(ma*ma + mb*mb) : m;
  if(bi){ double ia = S.ui[a][i], ib = b >= 0 ? S.ui[b][i] : 0.; r = sqrt(r*r + ia*ia + ib*ib); }
  return r;
}

} // namespace bjs
using namespace bjs;

// chainTag: the chain variant to read, e.g. "_dedicatedPurity" (bJetChain_caloJets_PbPb.C
// purityMode "dedicated"); every output name carries it in front of the JEU suffix
void bJetsPerZSys_caloJets_PbPb(bool jeuPPCorr = true, const char *chainTag = "")
{
  initPlotStyle();
  chainPath = Form("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/BJetPerZ_caloJets/bJetChain_caloJets_PbPb%s.root", chainTag);
  figDir    = Form("/home/clayton/Analysis/code/bJetRaaAnalysis/figures/bJetsPerZ_caloJets%s/", chainTag);
  gSystem->mkdir(outDir, true); gSystem->mkdir(figSysDir, true); gSystem->mkdir(figDir, true);
  const TString sfx = TString(chainTag) + (jeuPPCorr ? "_JEUppCorr" : "_JEUppUncorr");
  TFile *fC = TFile::Open(chainPath), *fR = TFile::Open(respPath), *fPS = TFile::Open(purSysPath), *fP = TFile::Open(ppBPath),
        *fJA = TFile::Open(jeuPbPbPath), *fJP = TFile::Open(jeuPPPath), *fI = TFile::Open(inclSysPath);
  for(TFile *f : {fC, fR, fPS, fP, fJA, fJP, fI}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }

  // ---- nominal pieces per PbPb class -----------------------------------------------
  TH1D *meas[NS] = {nullptr}, *unfNom[NS] = {nullptr}, *purity[NS] = {nullptr}, *tagFreq[NS] = {nullptr}, *tagged[NS] = {nullptr};
  TH2D *Rfine[NS] = {nullptr}, *R[NS] = {nullptr};
  double maxDev = 0.;
  for(int s = 1; s < NS; s++){
    fC->GetObject(Form("bJetPt_meas_%s", sysTag[s]), meas[s]);
    fC->GetObject(Form("bPurity_%s", sysTag[s]), purity[s]);
    fC->GetObject(Form("muTagFreq_%s", sysTag[s]), tagFreq[s]);
    fC->GetObject(Form("muTagJetPt_%s", sysTag[s]), tagged[s]);
    TH1D *uChain = nullptr; fC->GetObject(Form("bJetPt_unf_%s", sysTag[s]), uChain);
    if(!meas[s] || !purity[s] || !tagFreq[s] || !tagged[s] || !uChain){ printf("ERROR: chain output missing for %s\n", sysTag[s]); return; }
    Rfine[s] = sliceSum2(fR, "h_matchedRecoJetPt_genJetPt_bJets", s-1, "resp");
    if(!Rfine[s]){ printf("ERROR: response missing for %s\n", sysTag[s]); return; }
    R[s] = rebin2D(Rfine[s], Form("R_%s", sysTag[s]));
    unfNom[s] = unfoldB(R[s], meas[s], nIterB[s], Form("unfNom_%s", sysTag[s]));
    for(int b = 1; b <= NB; b++) if(reported(b) && uChain->GetBinContent(b) > 0.) maxDev = TMath::Max(maxDev, fabs(unfNom[s]->GetBinContent(b)/uChain->GetBinContent(b) - 1.));
  }
  printf("nominal unfolding rebuilt: largest deviation from the chain's bJetPt_unf %.2e\n", maxDev);
  if(maxDev > 1e-6){ printf("ERROR: the chain's unfolding is not reproduced; inputs changed?\n"); return; }

  std::vector<Source> srcs;
  auto addPPFile = [&](Source &S, const char *hist){ S.u[0] = relFromFile(fP, hist); };

  // b purity (uncorr)
  {
    Source S; S.name = "bPurity"; S.label = "#it{b} purity"; S.corr = false;
    addPPFile(S, "h_incl_sysRel_bPurity");
    for(int s = 1; s < NS; s++){
      TH1D *rel = nullptr; fPS->GetObject(Form("h_sysRel_total_%s", sysTag[s]), rel);
      if(!rel){ printf("ERROR: purity systematic missing for %s\n", sysTag[s]); return; }
      double m[NB] = {0.};
      for(int k = -1; k <= 1; k += 2){
        TH1D *mv = (TH1D*) meas[s]->Clone("mv"); mv->SetDirectory(nullptr);
        for(int b = 1; b <= NB; b++){
          // bins without a fit keep the chain's buffer treatment: the sys file has 0 there
          double f = 1. + k*rel->GetBinContent(b);
          mv->SetBinContent(b, meas[s]->GetBinContent(b)*f); mv->SetBinError(b, meas[s]->GetBinError(b)*f);
        }
        TH1D *u = unfoldB(R[s], mv, nIterB[s], "uv"); std::vector<double> d = shift(u, unfNom[s]);
        for(int i = 0; i < NB; i++) m[i] = TMath::Max(m[i], fabs(d[i]));
        delete u; delete mv;
      }
      for(int i = 0; i < NB; i++) S.u[s][i] = m[i];
    }
    srcs.push_back(S);
  }

  // JEU: gen-level shifted/nominal from the JEU files, at the b chain's N (b side)
  // and the inclusive's N (inclusive side); corr, pp-PbPb per jeuPPCorr
  {
    Source S; S.name = "JEU"; S.label = jeuPPCorr ? "jet energy scale (pp-PbPb corr.)" : "jet energy scale (pp-PbPb uncorr.)"; S.corr = true; S.ppUncorr = !jeuPPCorr;
    const char *dir[2] = {"up", "down"};
    for(int k = 0; k < 2; k++){
      VV db = zeroVV(), di = zeroVV();
      for(int s = 0; s < NS; s++){
        TFile *fj = s == 0 ? fJP : fJA;
        auto get = [&](const char *what, int N){ TH1D *h = nullptr; fj->GetObject(s == 0 ? Form("gen_%s_N%d", what, N) : Form("gen_%s_N%d_%s", what, N, sysTag[s]), h); return h; };
        TH1D *n0 = get("nominal", nIterB[s]), *v0 = get(dir[k], nIterB[s]), *n1 = get("nominal", nIterIncl[s]), *v1 = get(dir[k], nIterIncl[s]);
        if(!n0 || !v0 || !n1 || !v1){ printf("ERROR: JEU inputs missing for %s\n", sysTag[s]); return; }
        TH1D *N0 = rebinEdges(n0, "n0"), *V0 = rebinEdges(v0, "v0"), *N1 = rebinEdges(n1, "n1"), *V1 = rebinEdges(v1, "v1");
        db[s] = shift(V0, N0); di[s] = shift(V1, N1);
        delete N0; delete V0; delete N1; delete V1;
      }
      S.d.push_back(db); S.di.push_back(di);
    }
    srcs.push_back(S);
  }

  // JER: PbPb response smeared (corr within PbPb; nothing on the pp b spectrum);
  // inclusive side unsigned from the inclusive file
  {
    Source S; S.name = "JER"; S.label = "jet energy resolution (+20%)"; S.corr = true;
    VV d = zeroVV();
    for(int s = 1; s < NS; s++){
      TH2D *sm = smearResp(Rfine[s], "sm"); TH2D *Rs = rebin2D(sm, "Rs");
      TH1D *u = unfoldB(Rs, meas[s], nIterB[s], "ujer"); d[s] = shift(u, unfNom[s]);
      delete u; delete Rs; delete sm;
    }
    S.d.push_back(d);
    for(int s = 0; s < NS; s++) S.ui[s] = relFromFile(fI, Form("h_sysRel_JER_%s_bjet", sysTag[s]));
    srcs.push_back(S);
  }

  // iterations (uncorr)
  {
    Source S; S.name = "iterations"; S.label = "iterations"; S.corr = false;
    addPPFile(S, "h_incl_sysRel_iterations");
    for(int s = 1; s < NS; s++){
      TH1D *u = unfoldB(R[s], meas[s], nIterB[s] + 1, "uit"); std::vector<double> d = shift(u, unfNom[s]);
      for(int i = 0; i < NB; i++) S.u[s][i] = fabs(d[i]);
      delete u;
    }
    for(int s = 0; s < NS; s++) S.ui[s] = relFromFile(fI, Form("h_sysRel_iterations_%s_bjet", sysTag[s]));
    srcs.push_back(S);
  }

  // response MC statistics, toys on the fine matrix (uncorr)
  {
    Source S; S.name = "responseStat"; S.label = "response MC stat."; S.corr = false;
    addPPFile(S, "h_incl_sysRel_responseStat");
    TRandom3 rnd(toySeed);
    for(int s = 1; s < NS; s++){
      std::vector<double> s1(NB, 0.), s2(NB, 0.);
      for(int t = 0; t < nToys; t++){
        TH2D *r2 = (TH2D*) Rfine[s]->Clone("toyR"); r2->SetDirectory(nullptr);
        for(int ix = 1; ix <= r2->GetNbinsX(); ix++) for(int iy = 1; iy <= r2->GetNbinsY(); iy++){
          double c = Rfine[s]->GetBinContent(ix, iy), e = Rfine[s]->GetBinError(ix, iy);
          if(c <= 0. || e <= 0.) continue;
          double ne = (c/e)*(c/e);
          r2->SetBinContent(ix, iy, rnd.Poisson(ne)*e*e/c);
        }
        TH2D *Rt = rebin2D(r2, "toyRb"); TH1D *u = unfoldB(Rt, meas[s], nIterB[s], "toyU");
        std::vector<double> d = shift(u, unfNom[s]);
        for(int i = 0; i < NB; i++){ s1[i] += 1. + d[i]; s2[i] += (1. + d[i])*(1. + d[i]); }
        delete u; delete Rt; delete r2;
      }
      for(int i = 0; i < NB; i++){ double m = s1[i]/nToys; S.u[s][i] = sqrt(TMath::Max(0., s2[i]/nToys - m*m)); }
      printf("  response toys done: %s\n", sysTag[s]);
    }
    for(int s = 0; s < NS; s++) S.ui[s] = relFromFile(fI, Form("h_sysRel_responseStat_%s_bjet", sysTag[s]));
    srcs.push_back(S);
  }

  // muon-tag frequency, binomial MC statistics (uncorr)
  {
    Source S; S.name = "muonTagFreq"; S.label = "muon-tag frequency (MC stat.)"; S.corr = false;
    addPPFile(S, "h_incl_sysRel_muonTagFrequency");
    for(int s = 1; s < NS; s++) for(int b = 1; b <= NB; b++){ double f = tagFreq[s]->GetBinContent(b); S.u[s][b-1] = f > 0. ? tagFreq[s]->GetBinError(b)/f : 0.; }
    srcs.push_back(S);
  }

  // pp turn-on correction (uncorr, pp only)
  {
    Source S; S.name = "turnOn"; S.label = "pp 70-80 GeV turn-on"; S.corr = false;
    addPPFile(S, "h_incl_sysRel_turnOn");
    srcs.push_back(S);
  }

  // single-muon efficiency (uncorr)
  {
    Source S; S.name = "muonEff"; S.label = "muon efficiency"; S.corr = false;
    for(int s = 0; s < NS; s++) for(int i = 0; i < NB; i++) S.u[s][i] = muEffErr[s]/muEff[s];
    srcs.push_back(S);
  }

  // N_Z statistics (uncorr, b per Z only) and mass window (ratios of b per Z only)
  {
    Source A; A.name = "NZstat"; A.label = "#it{N}_{Z} stat."; A.corr = false; A.nzOnly = true;
    for(int s = 0; s < NS; s++) A.u[s] = relFromFile(fI, Form("h_sysRel_NZstat_%s_bjet", sysTag[s]));
    srcs.push_back(A);
    Source M; M.name = "massWindow"; M.label = "#it{N}_{Z} mass window"; M.ratioOnly = true;
    for(int q = 5; q < 12; q++){
      int a, b; bool bi; qSys(q, a, b, bi);
      M.ratioVal.push_back(relFromFile(fI, Form("h_sysRel_massWindow_%s_C%d_bjet", b == 0 ? "PbPbOverPP" : "RCP", a)));
    }
    srcs.push_back(M);
  }

  // inclusive-only sources, b / inclusive only (uncorr across the two systems)
  {
    const char *nm[4] = {"fakeJets", "stitchWindow", "stitchNormStat", "recoFloor"};
    const char *lb[4] = {"incl.: fake-jet subtraction", "incl.: stitching windows", "incl.: stitch normalization stat.", "incl.: reco floor"};
    for(int k = 0; k < 4; k++){
      Source S; S.name = Form("incl_%s", nm[k]); S.label = lb[k]; S.corr = false;
      for(int s = 0; s < NS; s++) S.ui[s] = relFromFile(fI, Form("h_sysRel_%s_%s_bjet", nm[k], sysTag[s]));
      srcs.push_back(S);
    }
  }

  // ---- outputs ---------------------------------------------------------------------
  TFile *fo = TFile::Open(Form("%sbJetsPerZSys_caloJets%s.root", outDir, sfx.Data()), "recreate");
  const int NSrc = srcs.size();
  for(int q = 0; q < NQ; q++){
    int a, b; bool bi; qSys(q, a, b, bi);
    TString nomName = b < 0 ? Form("bJetsPerZ_%s", sysTag[a]) : Form("r_%s_%s_C%d", bi ? "bOverIncl" : "b", b == 0 ? "PbPbOverPP" : "CP", a);
    TH1D *n0 = nullptr; fC->GetObject(nomName, n0);
    if(!n0){ printf("ERROR: %s missing in the chain file\n", nomName.Data()); return; }
    if(b < 0 && bi){   // the fraction: b per Z over inclusive per Z, same system, both per GeV
      TH1D *inc = nullptr; fC->GetObject(Form("jetsPerZ_%s", sysTag[a]), inc);
      if(!inc){ printf("ERROR: jetsPerZ_%s missing in the chain file\n", sysTag[a]); return; }
      TH1D *fr = (TH1D*) n0->Clone(Form("frac_%s", sysTag[a])); fr->SetDirectory(nullptr); fr->Divide(inc);
      for(int i = 1; i <= NB; i++) if(n0->GetBinContent(i) <= 0. || inc->GetBinContent(i) <= 0.){ fr->SetBinContent(i, 0.); fr->SetBinError(i, 0.); }
      n0 = fr;
    }
    TH1D *v = (TH1D*) n0->Clone(Form("h_nom_%s", qTag(q).Data())); v->SetDirectory(nullptr);
    v->SetTitle(Form("%s;#it{p}_{T}^{jet} [GeV];%s", qLabel(q).Data(), b < 0 ? (bi ? "#it{b}-jet fraction" : "#it{b} jets per #it{N}_{Z} per GeV") : "ratio"));
    TH1D *st = new TH1D(Form("h_statRel_%s", qTag(q).Data()), "stat.;#it{p}_{T}^{jet} [GeV];relative uncertainty", NB, edges);
    TH1D *to = new TH1D(Form("h_sysRel_total_%s", qTag(q).Data()), "total systematic;#it{p}_{T}^{jet} [GeV];relative uncertainty", NB, edges);
    std::vector<TH1D*> hs;
    for(int k = 0; k < NSrc; k++)
      hs.push_back(new TH1D(Form("h_sysRel_%s_%s", srcs[k].name.Data(), qTag(q).Data()), Form("%s;#it{p}_{T}^{jet} [GeV];relative uncertainty", srcs[k].label.Data()), NB, edges));
    for(int i = 1; i <= NB; i++){
      if(v->GetBinContent(i) <= 0. || !reported(i)) continue;
      st->SetBinContent(i, v->GetBinError(i)/v->GetBinContent(i));
      for(int k = 0; k < NSrc; k++) hs[k]->SetBinContent(i, relOf(srcs[k], q, i-1));
    }
    // a source with no pT trend is replaced by its mean (headers/plotting/flattenSystematic.h)
    if(flattenSources) for(int k = 0; k < NSrc; k++){
      double mean, F; if(flattenIfNoTrend(hs[k], mean, F)) printf("  flattened %-14s %-36s mean %5.1f%%  F = %.1f\n", srcs[k].name.Data(), qLabel(q).Data(), 100*mean, F);
    }
    for(int i = 1; i <= NB; i++){
      if(v->GetBinContent(i) <= 0. || !reported(i)) continue;
      double t2 = 0.;
      for(int k = 0; k < NSrc; k++){ double r = hs[k]->GetBinContent(i); t2 += r*r; }
      to->SetBinContent(i, sqrt(t2));
    }
    fo->cd(); v->Write(); st->Write(); to->Write(); for(auto h : hs) h->Write();
  }

  // ---- printout --------------------------------------------------------------------
  for(int q = 0; q < NQ; q++){
    printf("\n=== %s (%%) ===\n%-8s %6s", qLabel(q).Data(), "pT", "stat");
    for(int k = 0; k < NSrc; k++) printf(" %8.8s", srcs[k].name.Data());
    printf(" %7s\n", "TOTAL");
    TH1D *st = (TH1D*) fo->Get(Form("h_statRel_%s", qTag(q).Data())), *to = (TH1D*) fo->Get(Form("h_sysRel_total_%s", qTag(q).Data()));
    for(int i = 1; i <= NB; i++){
      if(to->GetBinContent(i) <= 0.) continue;
      printf("%3.0f-%-4.0f %6.1f", edges[i-1], edges[i], 100*st->GetBinContent(i));
      for(int k = 0; k < NSrc; k++) printf(" %8.1f", 100*((TH1D*) fo->Get(Form("h_sysRel_%s_%s", srcs[k].name.Data(), qTag(q).Data())))->GetBinContent(i));
      printf(" %7.1f\n", 100*to->GetBinContent(i));
    }
  }

  // ---- figures ---------------------------------------------------------------------
  const char *srcHex[16]  = {"#E69F00", "#D55E00", "#CC79A7", "#0072B2", "#56B4E9", "#009E73", "#999999", "#000000", "#E69F00", "#CC79A7", "#0072B2", "#56B4E9", "#009E73", "#D55E00", "#999999", "#E69F00"};
  const int   srcStyle[16] = {1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 7, 7, 7, 7, 7};
  auto breakdown = [&](int q0, int nq, int nx, int ny, const char *file){
    const double legH = ny > 1 ? 0.16 : (nx == 1 ? 0.34 : 0.28);
    TCanvas *cv = new TCanvas(Form("cvB_%s", file), "", 520*nx, (int)(460*ny/(1. - legH)));
    TLegend *lg = nullptr;
    for(int p = 0; p < nq; p++){
      int q = q0 + p, col = p % nx, row = p / nx;
      double x1 = (double) col/nx, x2 = (double)(col + 1)/nx;
      double y2 = 1. - (1. - legH)*row/ny, y1 = 1. - (1. - legH)*(row + 1)/ny;
      cv->cd();
      TPad *pd = new TPad(Form("pd_%s_%d", file, p), "", x1, y1, x2, y2); pd->Draw(); pd->cd();
      pd->SetLeftMargin(0.14); pd->SetRightMargin(0.03); pd->SetTopMargin(0.09); pd->SetBottomMargin(0.13);
      TH1D *to = (TH1D*) fo->Get(Form("h_sysRel_total_%s", qTag(q).Data()))->Clone();
      TH1D *st = (TH1D*) fo->Get(Form("h_statRel_%s", qTag(q).Data()))->Clone();
      double ymax = 0.;
      for(int i = 1; i <= NB; i++) if(reported(i) && edges[i-1] < ptDrawMax - 1e-6) ymax = TMath::Max(ymax, TMath::Max(to->GetBinContent(i), st->GetBinContent(i)));
      TH1F *fr = pd->DrawFrame(ptReportMin, 0., ptDrawMax, 100.*ymax*1.1);
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("relative uncertainty [%]");
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
      fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(1.3);
      for(TH1D *h : {to, st}){ h->Scale(100.); for(int i = 0; i <= NB+1; i++) h->SetBinError(i, 0.); h->GetXaxis()->SetRangeUser(ptReportMin, ptDrawMax); }
      styleLine(to, "#000000", 5); to->Draw("HIST same");
      if(p == 0){ lg = makeLegend(0.03, 0.05, 0.99, 0.95); lg->SetTextFont(43); lg->SetTextSize(nx == 1 ? 15 : 18); lg->SetNColumns(nx == 1 ? 2 : 4); lg->AddEntry(to, "total syst.", "l"); }
      for(int k = 0; k < NSrc; k++){
        TH1D *h = (TH1D*) fo->Get(Form("h_sysRel_%s_%s", srcs[k].name.Data(), qTag(q).Data()))->Clone();
        bool any = false; for(int i = 1; i <= NB; i++) if(h->GetBinContent(i) > 0.) any = true;
        if(srcs[k].name == "turnOn") any = false;   // in the total, too small for a line
        h->Scale(100.); for(int i = 0; i <= NB+1; i++) h->SetBinError(i, 0.);
        h->GetXaxis()->SetRangeUser(ptReportMin, ptDrawMax);
        styleLine(h, srcHex[k % 16], 2); h->SetLineStyle(srcStyle[k % 16]);
        if(any) h->Draw("HIST same");
        if(p == 0 && any) lg->AddEntry(h, srcs[k].label, "l");
      }
      styleLine(st, "#000000", 2); st->SetLineStyle(2); st->Draw("HIST same");
      if(p == 0) lg->AddEntry(st, "stat.", "l");
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.17, 0.935, Form("%s, calo jets", qLabel(q).Data()));
    }
    cv->cd();
    TPad *pl = new TPad(Form("pl_%s", file), "", 0., 0., 1., legH); pl->Draw(); pl->cd();
    lg->Draw();
    savePdfTight(cv, Form("%s%s%s.pdf", figSysDir, file, sfx.Data()));
    delete cv;
  };
  breakdown(0,  5, 3, 2, "bJetsPerZSys_caloJets_b_spectra");
  breakdown(1,  1, 1, 1, "bJetsPerZSys_caloJets_b_C1");        // single panel for talks
  breakdown(5,  4, 2, 2, "bJetsPerZSys_caloJets_b_PbPbOverPP");
  breakdown(9,  3, 3, 1, "bJetsPerZSys_caloJets_b_RCP");
  breakdown(12, 4, 2, 2, "bJetsPerZSys_caloJets_bOverIncl_PbPbOverPP");
  breakdown(16, 3, 3, 1, "bJetsPerZSys_caloJets_bOverIncl_RCP");
  breakdown(19, 5, 3, 2, "bJetsPerZSys_caloJets_bFraction");

  // ratios with stat. bars and systematic boxes, the inclusive panels' layout
  auto ratioFig = [&](int q0, int nq, int nx, int ny, const char *ytitle, const char *file){
    TCanvas *cv = new TCanvas(Form("cvR_%s", file), "", 520*nx, 460*ny);
    cv->Divide(nx, ny, 0.001, 0.001);
    for(int p = 0; p < nq; p++){
      int q = q0 + p;
      cv->cd(p + 1);
      gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
      TH1D *v  = (TH1D*) fo->Get(Form("h_nom_%s", qTag(q).Data()))->Clone();
      TH1D *to = (TH1D*) fo->Get(Form("h_sysRel_total_%s", qTag(q).Data()));
      double ymax = 0.;
      for(int i = 1; i <= NB; i++) if(reported(i) && edges[i-1] < ptDrawMax - 1e-6 && v->GetBinContent(i) > 0.)
        ymax = TMath::Max(ymax, v->GetBinContent(i)*(1. + to->GetBinContent(i)) + v->GetBinError(i));
      TH1F *fr = gPad->DrawFrame(ptReportMin, 0., ptDrawMax, TMath::Max(1.3, 1.35*ymax));
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle(ytitle);
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
      fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(1.3);
      TLine *one = new TLine(ptReportMin, 1., ptDrawMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
      const int col = TColor::GetColor("#D55E00");
      for(int i = 1; i <= NB; i++){
        double y = v->GetBinContent(i); if(y <= 0. || !reported(i) || edges[i-1] >= ptDrawMax - 1e-6) continue;
        TBox *bx = new TBox(edges[i-1], y*(1. - to->GetBinContent(i)), edges[i], y*(1. + to->GetBinContent(i)));
        bx->SetFillColorAlpha(col, 0.30); bx->SetLineColor(col); bx->Draw();
      }
      for(int i = 1; i <= NB; i++) if(!reported(i) || v->GetBinContent(i) <= 0.){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); }
      styleH(v, "#000000", markFilledCircle, 1.1); v->Draw("E1 X0 same");
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.17, 0.935, Form("%s, calo jets", qLabel(q).Data()));
      if(p == 0){
        TLegend *lg = makeLegend(0.17, 0.74, 0.70, 0.88, 0.042);
        lg->AddEntry(v, "stat.", "pe");
        TBox *lb = new TBox(); lb->SetFillColorAlpha(col, 0.30); lb->SetLineColor(col);
        lg->AddEntry(lb, jeuPPCorr ? "total syst. (JEU pp-PbPb corr.)" : "total syst. (JEU pp-PbPb uncorr.)", "f"); lg->Draw();
      }
    }
    savePdfTight(cv, Form("%s%s%s.pdf", figDir.Data(), file, sfx.Data()));
    delete cv;
  };
  // the b spectra themselves: one panel per system (already per Z per GeV),
  // stat. bars and systematic boxes, pp repeated as open markers in the PbPb panels
  {
    TCanvas *cv = new TCanvas("cvSpecB", "", 520*3, 460*2);
    cv->Divide(3, 2, 0.001, 0.001);
    const int col = TColor::GetColor("#D55E00");
    TH1D *ppD = nullptr;
    for(int q = 0; q < 5; q++){
      cv->cd(q + 1); gPad->SetLogy();
      gPad->SetLeftMargin(0.16); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
      TH1D *v  = (TH1D*) fo->Get(Form("h_nom_%s", qTag(q).Data()))->Clone(Form("specB_%d", q)); v->SetDirectory(nullptr);
      TH1D *to = (TH1D*) fo->Get(Form("h_sysRel_total_%s", qTag(q).Data()));
      auto shown = [&](TH1D *h, int i){ return reported(i) && edges[i-1] < ptDrawMax - 1e-6 && h->GetBinContent(i) > 0.; };
      double ymax = 0., ymin = 1e30;
      for(int i = 1; i <= NB; i++) if(shown(v, i)){ ymax = TMath::Max(ymax, v->GetBinContent(i)*(1. + to->GetBinContent(i))); ymin = TMath::Min(ymin, v->GetBinContent(i)*(1. - to->GetBinContent(i))); }
      if(q == 0){ ppD = (TH1D*) v->Clone("specB_ppRef"); ppD->SetDirectory(nullptr); }
      else for(int i = 1; i <= NB; i++) if(shown(ppD, i)){ ymax = TMath::Max(ymax, ppD->GetBinContent(i)); ymin = TMath::Min(ymin, ppD->GetBinContent(i)); }
      TH1F *fr = gPad->DrawFrame(ptReportMin, 0.3*ymin, ptDrawMax, 5.*ymax);
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("#it{b} jets per #it{N}_{Z} per GeV");
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
      fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(1.5);
      for(int i = 1; i <= NB; i++){
        if(!shown(v, i)) continue; double y = v->GetBinContent(i);
        TBox *bx = new TBox(edges[i-1], y*(1. - to->GetBinContent(i)), edges[i], y*(1. + to->GetBinContent(i)));
        bx->SetFillColorAlpha(col, 0.30); bx->SetLineColor(col); bx->Draw();
      }
      if(q > 0){
        TH1D *pr = (TH1D*) ppD->Clone(Form("specB_ppRef_%d", q)); pr->SetDirectory(nullptr);
        for(int i = 1; i <= NB; i++) if(!shown(ppD, i)){ pr->SetBinContent(i, -999.); pr->SetBinError(i, 0.); }
        styleH(pr, "#999999", markOpenSquare, 1.0); pr->Draw("E1 X0 same");
      }
      for(int i = 1; i <= NB; i++) if(!shown(v, i)){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); }
      styleH(v, "#000000", markFilledCircle, 1.1); v->Draw("E1 X0 same");
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.19, 0.935, Form("%s, calo #it{b} jets", qLabel(q).Data()));
    }
    cv->cd(6);
    TLegend *lg = makeLegend(0.08, 0.50, 0.95, 0.85, 0.055);
    TH1D *lv = (TH1D*) ppD->Clone("legSpecB"); styleH(lv, "#000000", markFilledCircle, 1.1);
    TH1D *lp = (TH1D*) ppD->Clone("legSpecBPP"); styleH(lp, "#999999", markOpenSquare, 1.0);
    TBox *lb = new TBox(); lb->SetFillColorAlpha(col, 0.30); lb->SetLineColor(col);
    lg->AddEntry(lv, "stat.", "pe"); lg->AddEntry(lb, "total syst.", "f"); lg->AddEntry(lp, "pp, for reference", "pe"); lg->Draw();
    savePdfTight(cv, Form("%sbJetsPerZ_caloJets_spectra_withSys%s.pdf", figDir.Data(), sfx.Data()));
    delete cv;
  }
  ratioFig(5,  4, 2, 2, "#it{b} jets per #it{N}_{Z}: PbPb / pp",     "bJetsPerZ_caloJets_PbPbOverPP_withSys");
  ratioFig(9,  3, 3, 1, "#it{b} jets per #it{N}_{Z}: class / 50-80%", "bJetsPerZ_caloJets_RCP_withSys");
  ratioFig(12, 4, 2, 2, "#it{b} / inclusive: PbPb / pp",             "bOverIncl_caloJets_PbPbOverPP_withSys");
  ratioFig(16, 3, 3, 1, "#it{b} / inclusive: class / 50-80%",        "bOverIncl_caloJets_RCP_withSys");

  // the b-jet fraction per system: a grid with bands, and one panel with every
  // system overlaid (stat. only, one color and marker per system)
  {
    TCanvas *cv = new TCanvas("cvFrac", "", 520*3, 460*2);
    cv->Divide(3, 2, 0.001, 0.001);
    const int col = TColor::GetColor("#D55E00");
    double yHi = 0.;
    for(int q = 19; q < 24; q++){
      TH1D *v = (TH1D*) fo->Get(Form("h_nom_%s", qTag(q).Data())), *to = (TH1D*) fo->Get(Form("h_sysRel_total_%s", qTag(q).Data()));
      for(int i = 1; i <= NB; i++) if(reported(i) && edges[i-1] < ptDrawMax - 1e-6 && v->GetBinContent(i) > 0.) yHi = TMath::Max(yHi, v->GetBinContent(i)*(1. + to->GetBinContent(i)) + v->GetBinError(i));
    }
    yHi *= 135.;   // in percent, with headroom
    for(int q = 19; q < 24; q++){
      cv->cd(q - 18);
      gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
      TH1D *v  = (TH1D*) fo->Get(Form("h_nom_%s", qTag(q).Data()))->Clone(Form("frac_%d", q)); v->SetDirectory(nullptr); v->Scale(100.);
      TH1D *to = (TH1D*) fo->Get(Form("h_sysRel_total_%s", qTag(q).Data()));
      TH1F *fr = gPad->DrawFrame(ptReportMin, 0., ptDrawMax, yHi);
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("#it{b}-jet fraction [%]");
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
      fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(1.3);
      for(int i = 1; i <= NB; i++){
        double y = v->GetBinContent(i); if(y <= 0. || !reported(i) || edges[i-1] >= ptDrawMax - 1e-6) continue;
        TBox *bx = new TBox(edges[i-1], y*(1. - to->GetBinContent(i)), edges[i], y*(1. + to->GetBinContent(i)));
        bx->SetFillColorAlpha(col, 0.30); bx->SetLineColor(col); bx->Draw();
      }
      for(int i = 1; i <= NB; i++) if(!reported(i) || v->GetBinContent(i) <= 0.){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); }
      styleH(v, "#000000", markFilledCircle, 1.1); v->Draw("E1 X0 same");
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.17, 0.935, Form("%s, calo jets", sysLabel[q - 19]));
      if(q == 19){
        TLegend *lg = makeLegend(0.17, 0.74, 0.70, 0.88, 0.042);
        lg->AddEntry(v, "stat.", "pe");
        TBox *lb = new TBox(); lb->SetFillColorAlpha(col, 0.30); lb->SetLineColor(col);
        lg->AddEntry(lb, "total syst.", "f"); lg->Draw();
      }
    }
    savePdfTight(cv, Form("%sbJetFraction_caloJets_withSys%s.pdf", figDir.Data(), sfx.Data()));
    delete cv;

    TCanvas *co = new TCanvas("cvFracOv", "", 700, 650);
    co->SetLeftMargin(0.15); co->SetRightMargin(0.04); co->SetTopMargin(0.05); co->SetBottomMargin(0.14);
    TH1F *fr = co->DrawFrame(ptReportMin, 0., ptDrawMax, yHi);
    fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("#it{b}-jet fraction [%]");
    fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055);
    fr->GetXaxis()->SetLabelSize(0.048); fr->GetYaxis()->SetLabelSize(0.048);
    fr->GetXaxis()->SetTitleOffset(1.1); fr->GetYaxis()->SetTitleOffset(1.25); fr->GetYaxis()->SetNdivisions(505);
    const int ovColor[5] = {7, 6, 5, 3, 0}, ovMark[5] = {markOpenSquare, markFilledCircle, markFilledSquare, markFilledDiamond, markCross};
    TLegend *lg = makeLegend(0.58, 0.55, 0.93, 0.90, 0.048);
    for(int q = 19; q < 24; q++){
      TH1D *v = (TH1D*) fo->Get(Form("h_nom_%s", qTag(q).Data()))->Clone(Form("fracOv_%d", q)); v->SetDirectory(nullptr); v->Scale(100.);
      for(int i = 1; i <= NB; i++) if(!reported(i) || v->GetBinContent(i) <= 0.){ v->SetBinContent(i, -999.); v->SetBinError(i, 0.); }
      styleH(v, okabeHex[ovColor[q-19]], ovMark[q-19], ovMark[q-19] == markFilledDiamond ? 2.3 : 1.6); v->SetLineWidth(2); v->Draw("E1 X0 same");
      lg->AddEntry(v, sysLabel[q-19], "pe");
    }
    lg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
    la.DrawLatex(0.19, 0.88, "calo jets, stat. only");
    savePdfTight(co, Form("%sbJetFraction_caloJets_overlay%s.pdf", figDir.Data(), sfx.Data()));
    delete co;
  }

  fo->Close();
  printf("\nwrote %sbJetsPerZSys_caloJets%s.root and figures in %s, %s\n", outDir, sfx.Data(), figSysDir, figDir.Data());
}
