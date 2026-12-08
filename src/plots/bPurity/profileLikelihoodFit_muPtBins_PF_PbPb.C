// Profile-likelihood b purity in MUON-pT BINS, PF PbPb, one class (2026-10-29, user: "build the
// muon-pT-binned purity fit from the existing maps"). Question: does splitting the muon-tagged jets
// by muon pT break the central degeneracy between the b fraction and the extra jet-axis smearing?
//
// Why it might: ptRel = p_mu sin(angle to the axis). A b decay's own ptRel is set by the b mass and
// is nearly independent of the muon pT, but an axis displaced by delta_theta adds ~ p_mu x delta_theta.
// The same angular smearing therefore widens ptRel more for hard muons than for soft ones, while a
// change of b fraction moves every muon-pT bin the same way. With one shared smearing parameter and
// a free b fraction per muon-pT bin, the bins' DIFFERENT ptRel responses pin the smearing.
//
// Model, per jet-pT window w (80-300 GeV, the chain's windows) and muon-pT bin m, ptRel 0-5 GeV in
// 0.5 GeV bins:
//   mu_wmi = N_wm [ phi_w F_wi + (1 - phi_w) ( f_wm B_wmi(delta, kappa) + (1 - f_wm) LC_wmi(theta_c, kappa) ) ]
//   f_wm     b fraction of the non-fake jets, FREE per window AND muon-pT bin (the b fraction does
//            depend on muon pT: b muons are harder); only the shapes are fitted, each cell's model
//            renormalised to its data, so the muon-pT spectrum itself is not used
//   kappa    extra axis smearing of every flavor beyond PYTHIA+HYDJET, sigma_x = kappa x 100 GeV /
//            window centre, ONE value for every window and muon-pT bin, no prior, [0, 0.03]
//   delta    g->bb share shift, N(0.175, 0.10) (as profileLikelihoodFit_PF_PbPb.C)
//   theta_c  c weight 1 + 0.2 theta_c, N(0, 1)
//   Barlow-Beeston lite for the template statistics (Conway, arXiv:1103.0354)
//   purity_w = (1 - phi_w) sum_m N_wm f_wm / sum_m N_wm   (b / all tagged jets, 0-5 GeV), Hesse error
// Templates, from the ptRel x muon pT x jet pT maps (headers/AnalysisSetup/ptRelMuPt3D.h):
//   b (flavor creation, g->bb), c: the 2026-10-26 PYTHIA+HYDJET pThat-30 DiJet / BJet / MuJet scans,
//            combined as caloJetBPurityFit_PbPb.h does (unit shapes weighted by effective entries;
//            c from DiJet + MuJet); natural g->bb share, c share and truth b fraction from DiJet, per cell
//   light    "ppSmeared" (default, as the nominal PbPb fit): the 2026-10-27 pp PYTHIA u+d+s+g,
//            smeared by the closure sigma* of the window (lightSigmaClosure_PF_PbPb.h) and kappa in
//            quadrature; "PH": PYTHIA+HYDJET light (thin in central), smeared by kappa only
//   SMEARING TOY: every (ptRel, muon pT) cell of the 2D map is drawn NSD times (uniform in the cell,
//            isotropic Gaussian axis offset sigma); the muon keeps its OWN pT, so the response scales
//            with p_mu as in the data. The same draws at every sigma (common random numbers), so the
//            shapes vary smoothly in kappa; cubic (Catmull-Rom) morphing between the grid points
//   4th argument false ("_lightFixed"): the light template does NOT take kappa, only b and c do,
//            as in profileLikelihoodFit_PF_PbPb.C; there the b fraction can trade against kappa
//   fakes    phi_w and the fake ptRel shape from the mixed-event T2 + T3 estimate of the window
//            (dataWin, kFitComponent), the SAME in every muon-pT bin: the fake estimate has no muon-pT
//            axis (assumption; phi is ~0.05 in 0-10%)
// 6th argument true ("_fixedNuis"): kappa = 0, c weight nominal, g->bb share = natural + 0.175, only the
//            b fractions float (no kappa profiles, no Asimov, no kappa figure)
// Data: the 2026-10-27 PbPb SingleMuon scan (plain PF, mu12 with the trigger-efficiency correction).
//
// Configurations, same jets: "incl" = one muon-pT bin 15-150 GeV (the ptRel-only profile fit on these
// inputs), and the binned fit (2nd argument: "3bin" 15-20-30-150, "4bin" 15-20-25-35-150, "2bin"
// 15-25-150, "hiSplit" 15-20-30-35-40-150, "hiSplit50" 15-20-30-35-40-50-150; run with a 5th argument true first:
// it prints each cell's template effective MC entries and stops). For each: best fit, the kappa profile (-2 Delta lnL and every purity at fixed kappa),
// and the same profile on ASIMOV data generated from the binned best fit (the expected constraint,
// free of mis-modelling). Reference points: the DeltaR-joint profile fit (profileLikelihoodFit_PF_PbPb.C,
// rootFiles/bPurityResults/profileFit_PF_PbPb_<C>.root, older data and templates) and the nominal
// ptRel-only and CSVv2-loose purities.
//
// Output: rootFiles/bPurityResults/profileFit_muPtBins_PF_PbPb_<C>_<bins>[_PHlight].root
//         figures/bPurity/PFJets_PbPb/profileFit/muPtBins/{kappaProfile,purity,purityPerMuBin,fits}_<C>_<bins>[_PHlight].pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'profileLikelihoodFit_muPtBins_PF_PbPb.C(0)'          // 0-10%, 3bin
//                                   root -l -b -q 'profileLikelihoodFit_muPtBins_PF_PbPb.C(0,"4bin","PH")'
//                                   root -l -b -q 'profileLikelihoodFit_muPtBins_PF_PbPb.C(0,"3bin","ppSmeared",false)'   // light not smeared by kappa
#include "RooMsgService.h"
#include "Math/Minimizer.h"
#include "Math/Factory.h"
#include "Math/Functor.h"
#include "TH3D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TLegend.h"
#include "THStack.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include "TRandom3.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"   // dataWin (fakes), clsSlice, clsName, clsTag
#include "../../../headers/fitParameters/lightSigmaClosure_PF_PbPb.h"

namespace mpf {
const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *dataName = "rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-27_ultraFineCentBins.root";
const char *phFmt = "rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_manualJEC_%s_pThat-30_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-10-26_ultraFineCentBins.root";
const char *ppName = "rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-27.root";
const char *h3 = "h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn";
const int NW = 5;
const double wLo[NW] = {80., 100., 120., 150., 200.}, wHi[NW] = {100., 120., 150., 200., 300.};
const int NPR = 10, NXF = 50;           // fit bins (0.5 GeV) and map bins (0.1 GeV) over 0-5 GeV
const int NMMAX = 8;
const int NK = 13;   // to 0.03: with the PYTHIA+HYDJET light the fit runs into 0.02
const double kGrid[NK] = {0., 0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.0175, 0.02, 0.0225, 0.025, 0.0275, 0.03};
const double kappaMax = 0.03;
const double delta0 = 0.175, sigmaDelta = 0.10, cMultStep = 0.20;
const int NSD = 100;
const double neffWarn = 30.;          // flag cells whose b or light template has fewer effective MC entries                    // smearing draws per (ptRel, muon pT) cell
const int NS = 3; const char *sName[NS] = {"DiJet", "BJet", "MuJet"};
const int NG = 4;                       // b flavor creation, b g->bb, c, light
const std::vector<std::vector<const char*>> gMembers = {{"bJets"}, {"bGSJets"}, {"cJets"}, {"uJets", "dJets", "sJets", "gJets"}};
const std::vector<std::vector<int>> gSamples = {{0, 1, 2}, {0, 1, 2}, {0, 2}, {0, 1, 2}};
bool lightPP = true;
bool fixedNuis = false;     // true: kappa = 0, c weight nominal (theta_c = 0), g->bb shift fixed at delta0 = +0.175; only the b fractions float
bool lightKappa = true;    // false: the light template does not take the extra smearing (as profileLikelihoodFit_PF_PbPb.C)
int cls = 0;
TFile *fS[NS] = {}, *fPP = nullptr, *fD = nullptr;

// fixed draws shared by every cell and sigma
struct Draws { double u1[NSD], u2[NSD], th[NSD], z1[NSD], z2[NSD]; } dr;
void makeDraws(){ TRandom3 r(20261029); for(int s = 0; s < NSD; s++){ dr.u1[s] = r.Uniform(); dr.u2[s] = r.Uniform(); dr.th[s] = r.Uniform(0., TMath::TwoPi()); dr.z1[s] = r.Gaus(); dr.z2[s] = r.Gaus(); } }

// ptRel (0.1 GeV, 0-5) x muon pT map of one window and muon-pT range, summed over histograms
struct Map2 { int ny = 0; std::vector<double> yLo, yW, w, e2; double tot() const { double s = 0; for(double x : w) s += x; return s; }
              double neff() const { double s = 0, v = 0; for(size_t i = 0; i < w.size(); i++){ s += w[i]; v += e2[i]; } return v > 0. ? s*s/v : 0.; } };
bool getMap(TFile *f, const std::vector<TString> &names, double lo, double hi, double mlo, double mhi, Map2 &M){
  M = Map2();
  for(const TString &nm : names){
    TH3D *H = nullptr; f->GetObject(nm, H);
    if(!H){ printf("ERROR: %s missing in %s\n", nm.Data(), gSystem->BaseName(f->GetName())); return false; }
    const int z0 = H->GetZaxis()->FindBin(lo + 1e-6), z1 = H->GetZaxis()->FindBin(hi - 1e-6);
    const int y0 = H->GetYaxis()->FindBin(mlo + 1e-6), y1 = H->GetYaxis()->FindBin(mhi - 1e-6);
    if(fabs(H->GetZaxis()->GetBinLowEdge(z0) - lo) > 1e-6 || fabs(H->GetZaxis()->GetBinUpEdge(z1) - hi) > 1e-6
       || fabs(H->GetYaxis()->GetBinLowEdge(y0) - mlo) > 1e-6 || fabs(H->GetYaxis()->GetBinUpEdge(y1) - mhi) > 1e-6){
      printf("ERROR: window %.0f-%.0f / muon %.1f-%.1f not on the map's bin edges\n", lo, hi, mlo, mhi); return false;
    }
    if(M.ny == 0){
      M.ny = y1 - y0 + 1; M.w.assign(NXF*M.ny, 0.); M.e2.assign(NXF*M.ny, 0.);
      for(int y = y0; y <= y1; y++){ M.yLo.push_back(H->GetYaxis()->GetBinLowEdge(y)); M.yW.push_back(H->GetYaxis()->GetBinWidth(y)); }
    }
    for(int z = z0; z <= z1; z++) for(int y = y0; y <= y1; y++) for(int x = 1; x <= NXF; x++){
      const int k = (x - 1)*M.ny + (y - y0);
      M.w[k] += H->GetBinContent(x, y, z); M.e2[k] += pow(H->GetBinError(x, y, z), 2);
    }
  }
  return true;
}
// toy-smeared ptRel (0.5 GeV bins, 0-5) of a map at axis sigma; each cell's draws are one
// correlated unit, so its MC error goes into every bin it feeds in proportion
void smearMap(const Map2 &M, double sigma, double out[NPR], double oe2[NPR]){
  for(int j = 0; j < NPR; j++) out[j] = oe2[j] = 0.;
  for(int x = 0; x < NXF; x++) for(int y = 0; y < M.ny; y++){
    const int k = x*M.ny + y; const double w = M.w[k]; if(w == 0.) continue;
    const double e = sqrt(M.e2[k]);
    double fr[NPR] = {};
    for(int s = 0; s < NSD; s++){
      const double prl = 0.1*(x + dr.u1[s]), pt = M.yLo[y] + dr.u2[s]*M.yW[y], d = prl/pt;
      double v = prl;
      if(sigma > 0.){
        const double a = d*cos(dr.th[s]) + sigma*dr.z1[s], b = d*sin(dr.th[s]) + sigma*dr.z2[s], d2 = sqrt(a*a + b*b);
        if(d2 >= 0.4) continue;   // leaves the tag cone
        v = pt*d2;
      }
      const int j = (int)(v/0.5); if(j >= 0 && j < NPR) fr[j] += 1./NSD;
    }
    for(int j = 0; j < NPR; j++){ out[j] += w*fr[j]; oe2[j] += pow(e*fr[j], 2); }
  }
}

// one jet-pT window x one muon-pT bin
struct Cell {
  double d[NPR] = {}, alt[NPR] = {}, N = 0., phi = 0., F[NPR] = {};
  double t[NG][NK][NPR] = {}, te2[NG][NK][NPR] = {};   // unit shapes over 0-5 GeV per kappa grid point
  double fGSnat = 0., cs = 0., truthB = 0.;
  double neff[NG] = {};                                 // template effective MC entries, summed over samples
};
struct Set { int NM = 1; double mLo[NMMAX] = {}, mHi[NMMAX] = {}; Cell c[NW][NMMAX]; TString name; };
Set SI, SB;
Set *S = nullptr;
bool useAlt = false;          // fit the Asimov data
inline int NP(){ return NW*S->NM + 3; }
inline int iD(){ return NW*S->NM; }

bool setBins(Set &X, const TString &b){
  std::vector<double> e;
  if(b == "incl") e = {15, 150};
  else if(b == "2bin") e = {15, 25, 150};
  else if(b == "3bin") e = {15, 20, 30, 150};
  else if(b == "4bin") e = {15, 20, 25, 35, 150};
  // 3bin with 30-150 split as finely as the templates allow: above 40 GeV the pp light has 7-24 effective
  // MC jets per cell at 80-150 GeV jet pT (80-100 GeV, mu > 80: none), and 15-20-...-50-60-80-150 fails (Hesse)
  else if(b == "hiSplit") e = {15, 20, 30, 35, 40, 150};
  else if(b == "hiSplit50") e = {15, 20, 30, 35, 40, 50, 150};   // 40-50 GeV light 24-50 effective entries: marginal
  else return false;
  X.NM = (int) e.size() - 1; X.name = b;
  for(int m = 0; m < X.NM; m++){ X.mLo[m] = e[m]; X.mHi[m] = e[m+1]; }
  return true;
}
std::vector<TString> names(const std::vector<const char*> &fls, bool slices){
  std::vector<TString> v;
  for(const char *fl : fls){
    if(!slices){ v.push_back(fl[0] ? Form("%s_%s", h3, fl) : TString(h3)); continue; }
    for(int i = clsSlice[cls][0]; i <= clsSlice[cls][1]; i++) v.push_back(fl[0] ? Form("%s_%s_C%d", h3, fl, i) : Form("%s_C%d", h3, i));
  }
  return v;
}
double lightSigma(int w){
  const double s = lsSigma[cls][w];
  if(s < 0.){ printf("  NOTE: no closure sigma* for %s %.0f-%.0f GeV, light smeared by 0.01\n", clsName[cls], wLo[w], wHi[w]); return 0.01; }
  return s;
}

// fake fraction and unit shape per window (same in every muon-pT bin)
double fkPhi[NW], fkF[NW][NPR], dTot05[NW];
bool buildFakes(){
  for(int w = 0; w < NW; w++){
    TH1D *d05 = dataWin(fD, cls, wLo[w], wHi[w]);
    if(!d05){ printf("ERROR: dataWin\n"); return false; }
    dTot05[w] = d05->Integral(); fkPhi[w] = 0.; for(int j = 0; j < NPR; j++) fkF[w][j] = 0.;
    if(activeFakeTpl){
      double s = 0.;
      for(int i = 1; i <= activeFakeTpl->GetNbinsX(); i++){
        const double x = activeFakeTpl->GetBinCenter(i), v = TMath::Max(0., activeFakeTpl->GetBinContent(i));
        if(x < 0. || x >= 5.) continue;
        fkF[w][(int)(x/0.5)] += v; s += v;
      }
      if(s > 0.) for(int j = 0; j < NPR; j++) fkF[w][j] /= s;
      fkPhi[w] = TMath::Min(0.95, s/dTot05[w]);
    }
    delete d05;
  }
  return true;
}

// combined unit shape of flavor group G at axis sigma (samples weighted by effective entries)
void groupShape(int G, int w, double mlo, double mhi, double sigma, double out[NPR], double oe2[NPR], const std::vector<Map2> &maps){
  for(int j = 0; j < NPR; j++) out[j] = oe2[j] = 0.;
  double wsum = 0.;
  for(const Map2 &M : maps){ const double I = M.tot(), ne = M.neff(); if(I > 0. && ne > 0.) wsum += ne; }
  for(const Map2 &M : maps){
    const double I = M.tot(), ne = M.neff(); if(I <= 0. || ne <= 0.) continue;
    double o[NPR], e2[NPR]; smearMap(M, sigma, o, e2);
    const double a = ne/(wsum*I);
    for(int j = 0; j < NPR; j++){ out[j] += a*o[j]; oe2[j] += a*a*e2[j]; }
  }
  double s = 0.; for(int j = 0; j < NPR; j++) s += out[j];
  if(s > 0.) for(int j = 0; j < NPR; j++){ out[j] /= s; oe2[j] /= s*s; }
}

bool buildSet(Set &X){
  for(int w = 0; w < NW; w++) for(int m = 0; m < X.NM; m++){
    Cell &C = X.c[w][m]; C = Cell();
    const double lo = wLo[w], hi = wHi[w], mlo = X.mLo[m], mhi = X.mHi[m], pTc = 0.5*(lo + hi);
    Map2 D; if(!getMap(fD, names({""}, true), lo, hi, mlo, mhi, D)) return false;
    for(int x = 0; x < NXF; x++) for(int y = 0; y < D.ny; y++) C.d[x/5] += D.w[x*D.ny + y];
    for(int j = 0; j < NPR; j++) C.N += C.d[j];
    C.phi = fkPhi[w];
    for(int j = 0; j < NPR; j++) C.F[j] = fkF[w][j];
    // fractions: DiJet, unsmeared
    double y[NG];
    for(int G = 0; G < NG; G++){ Map2 M; if(!getMap(fS[0], names(gMembers[G], true), lo, hi, mlo, mhi, M)) return false; y[G] = M.tot(); }
    C.fGSnat = (y[0] + y[1]) > 0. ? y[1]/(y[0] + y[1]) : 0.;
    C.cs = (y[2] + y[3]) > 0. ? y[2]/(y[2] + y[3]) : 0.;
    C.truthB = (y[0] + y[1] + y[2] + y[3]) > 0. ? (y[0] + y[1])/(y[0] + y[1] + y[2] + y[3]) : -1.;
    // shapes on the kappa grid
    for(int G = 0; G < NG; G++){
      std::vector<Map2> maps;
      const bool pp = (G == 3 && lightPP);
      if(pp){ Map2 M; if(!getMap(fPP, names(gMembers[G], false), lo, hi, mlo, mhi, M)) return false; maps.push_back(M); }
      else for(int s : gSamples[G]){ Map2 M; if(!getMap(fS[s], names(gMembers[G], true), lo, hi, mlo, mhi, M)) return false; maps.push_back(M); }
      for(const Map2 &M : maps) C.neff[G] += M.neff();
      for(int k = 0; k < NK; k++){
        const double sx = kGrid[k]*100./pTc, sxG = (G == 3 && !lightKappa) ? 0. : sx;
        const double sig = pp ? std::hypot(lightSigma(w), sxG) : sxG;
        groupShape(G, w, mlo, mhi, sig, C.t[G][k], C.te2[G][k], maps);
      }
    }
  }
  return true;
}

// cubic (Catmull-Rom) interpolation in kappa, as profileLikelihoodFit_PF_PbPb.C
inline void morph(const double g[NK][NPR], const double ge2[NK][NPR], double kappa, int i, double &v, double &e2){
  int k = 0; while(k < NK - 2 && kappa > kGrid[k+1]) k++;
  double t = (kappa - kGrid[k])/(kGrid[k+1] - kGrid[k]); t = TMath::Max(0., TMath::Min(1., t));
  const int km = TMath::Max(0, k - 1), kp = TMath::Min(NK - 1, k + 2);
  const double h = kGrid[k+1] - kGrid[k];
  const double p0 = g[km][i], p1 = g[k][i], p2 = g[k+1][i], p3 = g[kp][i];
  const double m1 = (km < k)  ? (p2 - p0)/(kGrid[k+1] - kGrid[km])*h : (p2 - p1);
  const double m2 = (kp > k+1) ? (p3 - p1)/(kGrid[kp] - kGrid[k])*h  : (p2 - p1);
  const double t2 = t*t, t3 = t2*t;
  v = TMath::Max(0., (2*t3 - 3*t2 + 1)*p1 + (t3 - 2*t2 + t)*m1 + (-2*t3 + 3*t2)*p2 + (t3 - t2)*m2);
  e2 = pow((1. - t)*sqrt(ge2[k][i]) + t*sqrt(ge2[k+1][i]), 2);
}
// expected counts of one cell (before renormalisation) and their template variance; comp: b, light+c, fake
inline void expect(const Cell &C, double f, const double *p, double mu[NPR], double va[NPR], double comp[3][NPR] = nullptr){
  const double s = TMath::Max(0., TMath::Min(1., C.fGSnat + p[iD()]));
  const double m = TMath::Max(0., 1. + cMultStep*p[iD()+2]), sc = C.cs*m/(1. - C.cs + C.cs*m);
  const double kap = p[iD()+1];
  for(int i = 0; i < NPR; i++){
    double bf, ebf, bg, ebg, cc, ec, ll, el;
    morph(C.t[0], C.te2[0], kap, i, bf, ebf); morph(C.t[1], C.te2[1], kap, i, bg, ebg);
    morph(C.t[2], C.te2[2], kap, i, cc, ec);  morph(C.t[3], C.te2[3], kap, i, ll, el);
    const double B = (1. - s)*bf + s*bg, LC = (1. - sc)*ll + sc*cc;
    const double cb = C.N*(1. - C.phi)*f*B, cl = C.N*(1. - C.phi)*(1. - f)*LC, cf = C.N*C.phi*C.F[i];
    mu[i] = cb + cl + cf;
    va[i] = C.N*C.N*pow(1. - C.phi, 2)*(f*f*((1. - s)*(1. - s)*ebf + s*s*ebg) + (1. - f)*(1. - f)*((1. - sc)*(1. - sc)*el + sc*sc*ec));
    if(comp){ comp[0][i] = cb; comp[1][i] = cl; comp[2][i] = cf; }
  }
}
// -lnL (or the deviance against the saturated model) of one cell, Barlow-Beeston lite
double nllCell(const Cell &C, double f, const double *p, bool dev = false){
  const double *d = useAlt ? C.alt : C.d;
  double mu[NPR], va[NPR]; expect(C, f, p, mu, va);
  double muIn = 0., nIn = 0.; for(int i = 0; i < NPR; i++){ muIn += mu[i]; nIn += d[i]; }
  const double sc = muIn > 0. ? nIn/muIn : 1.;
  double L = 0.;
  for(int i = 0; i < NPR; i++){
    double m = TMath::Max(mu[i]*sc, 1e-9); const double n = d[i];
    double pen = 0.;
    if(va[i] > 0.){
      const double s2 = va[i]*sc*sc/(m*m), a = 1. - m*s2, beta = 0.5*(a + sqrt(a*a + 4.*n*s2));
      pen = (beta - 1.)*(beta - 1.)/(2.*s2); m = TMath::Max(m*beta, 1e-9);
    }
    if(dev) L += 2.*(m - n + (n > 0. ? n*log(n/m) : 0.));
    else    L += m - n*log(m) + pen;
  }
  return L;
}
double nll(const double *p){
  double L = 0.;
  for(int w = 0; w < NW; w++) for(int m = 0; m < S->NM; m++) L += nllCell(S->c[w][m], p[w*S->NM + m], p);
  return L + 0.5*pow((p[iD()] - delta0)/sigmaDelta, 2) + 0.5*p[iD()+2]*p[iD()+2];
}

const int NPMAX = NW*NMMAX + 3;
struct Result { double par[NPMAX] = {}, err[NPMAX] = {}, pur[NW] = {}, epur[NW] = {}, nll = 0.; int status = -1, hesse = -1; };
// purity of a window from the per-muon-bin b fractions; cov: Hesse covariance (nullptr: no error)
void purities(Result &r, const ROOT::Math::Minimizer *mn){
  for(int w = 0; w < NW; w++){
    double Nw = 0.; for(int m = 0; m < S->NM; m++) Nw += S->c[w][m].N;
    double P = 0., v = 0.;
    for(int m = 0; m < S->NM; m++){
      const double a = (1. - S->c[w][m].phi)*S->c[w][m].N/Nw; P += a*r.par[w*S->NM + m];
      if(mn) for(int m2 = 0; m2 < S->NM; m2++) v += a*(1. - S->c[w][m2].phi)*S->c[w][m2].N/Nw*mn->CovMatrix(w*S->NM + m, w*S->NM + m2);
    }
    r.pur[w] = P; r.epur[w] = sqrt(TMath::Max(0., v));
  }
}
Result fit(const double *start, bool fixKappa){
  ROOT::Math::Minimizer *mn = ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");
  mn->SetPrintLevel(0); mn->SetStrategy(1); mn->SetMaxFunctionCalls(200000); mn->SetErrorDef(0.5); mn->SetTolerance(0.1);
  ROOT::Math::Functor fn(&nll, NP()); mn->SetFunction(fn);
  for(int k = 0; k < iD(); k++) mn->SetLimitedVariable(k, Form("f%d", k), TMath::Max(0.01, TMath::Min(0.99, start[k])), 0.02, 0., 1.);
  if(fixedNuis){
    mn->SetFixedVariable(iD(), "delta", delta0); mn->SetFixedVariable(iD()+1, "kappa", 0.); mn->SetFixedVariable(iD()+2, "thetaC", 0.);
  } else {
    mn->SetLimitedVariable(iD(), "delta", start[iD()], 0.02, -0.3, 0.8);
    if(fixKappa) mn->SetFixedVariable(iD()+1, "kappa", start[iD()+1]);
    else mn->SetLimitedVariable(iD()+1, "kappa", start[iD()+1], 0.002, 0., kappaMax);
    mn->SetLimitedVariable(iD()+2, "thetaC", start[iD()+2], 0.2, -4., 4.);
  }
  mn->Minimize();
  Result r; r.status = mn->Status();
  const bool doHesse = !fixKappa || fixedNuis;
  if(doHesse){ mn->Hesse(); r.hesse = mn->Status(); }
  r.nll = mn->MinValue();
  for(int k = 0; k < NP(); k++){ r.par[k] = mn->X()[k]; r.err[k] = mn->Errors()[k]; }
  purities(r, doHesse ? mn : nullptr);
  delete mn;
  return r;
}
Result best(){   // global minimum: start at kappa = 0 and mid-range
  double s0[NPMAX], s1[NPMAX];
  for(int k = 0; k < iD(); k++) s0[k] = s1[k] = 0.5;
  s0[iD()] = s1[iD()] = delta0; s0[iD()+2] = s1[iD()+2] = 0.; s0[iD()+1] = 0.; s1[iD()+1] = 0.008;
  Result a = fit(s0, false), b = fit(s1, false);
  return (b.nll < a.nll - 1e-4) ? b : a;
}
const int NSC = 31;
struct Profile { double k[NSC], d2[NSC], pur[NSC][NW]; };
Profile profileKappa(const Result &r0){
  Profile P;
  for(int j = 0; j < NSC; j++){
    P.k[j] = kappaMax*j/(NSC - 1.);
    double s[NPMAX]; for(int k = 0; k < NP(); k++) s[k] = r0.par[k]; s[iD()+1] = P.k[j];
    Result r = fit(s, true);
    P.d2[j] = 2.*(r.nll - r0.nll); for(int w = 0; w < NW; w++) P.pur[j][w] = r.pur[w];
  }
  return P;
}
// kappa interval from a profile: -2 Delta lnL = 1 crossings (linear interpolation), -1 = at the edge
void kappaInterval(const Profile &P, double kBest, double &lo, double &hi){
  lo = -1.; hi = -1.;
  for(int j = 0; j + 1 < NSC; j++){
    if(P.k[j+1] <= kBest && P.d2[j] >= 1. && P.d2[j+1] < 1.) lo = P.k[j] + (P.d2[j] - 1.)/(P.d2[j] - P.d2[j+1])*(P.k[j+1] - P.k[j]);
    if(P.k[j] >= kBest && P.d2[j] < 1. && P.d2[j+1] >= 1.) hi = P.k[j] + (1. - P.d2[j])/(P.d2[j+1] - P.d2[j])*(P.k[j+1] - P.k[j]);
  }
  if(P.k[0] >= 0. && lo < 0. && P.d2[0] < 1.) lo = 0.;   // no crossing below: interval reaches kappa = 0
}
double deviance(const Result &r, int &ndf){
  double D = 0.; ndf = 0;
  for(int w = 0; w < NW; w++) for(int m = 0; m < S->NM; m++){ D += nllCell(S->c[w][m], r.par[w*S->NM + m], r.par, true); ndf += NPR - 1; }
  ndf -= NP();
  return D;
}
void printResult(const char *name, const Result &r){
  int ndf; const double D = deviance(r, ndf);
  printf("%-14s migrad %d hesse %d  -lnL %.2f  deviance %.1f / %d  delta %+.3f +- %.3f  kappa %.4f +- %.4f  theta_c %+.2f +- %.2f\n               purity:",
         name, r.status, r.hesse, r.nll, D, ndf, r.par[iD()], r.err[iD()], r.par[iD()+1], r.err[iD()+1], r.par[iD()+2], r.err[iD()+2]);
  for(int w = 0; w < NW; w++) printf("  %3.0f-%3.0f %.3f+-%.3f", wLo[w], wHi[w], r.pur[w], r.epur[w]);
  printf("\n");
  if(S->NM > 1) for(int m = 0; m < S->NM; m++){
    printf("               mu %3.0f-%3.0f b frac:", S->mLo[m], S->mHi[m]);
    for(int w = 0; w < NW; w++) printf("  %.3f+-%.3f (MC %.3f)", r.par[w*S->NM + m], r.err[w*S->NM + m], S->c[w][m].truthB);
    printf("\n");
  }
}
// Asimov data of the current set from a result (each cell normalised to its real data count)
void makeAsimov(const Result &r){
  for(int w = 0; w < NW; w++) for(int m = 0; m < S->NM; m++){
    Cell &C = S->c[w][m]; double mu[NPR], va[NPR]; expect(C, r.par[w*S->NM + m], r.par, mu, va);
    double s = 0.; for(int i = 0; i < NPR; i++) s += mu[i];
    for(int i = 0; i < NPR; i++) C.alt[i] = s > 0. ? mu[i]*C.N/s : 0.;
  }
}
} // namespace mpf

void profileLikelihoodFit_muPtBins_PF_PbPb(int clsArg = 0, TString bins = "3bin", TString light = "ppSmeared", bool lightKappaArg = true, bool statsOnly = false, bool fixedNuisArg = false){
  using namespace mpf;
  cls = clsArg;
  if(!setBins(SI, "incl") || !setBins(SB, bins) || bins == "incl"){ printf("ERROR: bins = 2bin, 3bin, 4bin, hiSplit or hiSplit50\n"); return; }
  if(light != "ppSmeared" && light != "PH"){ printf("ERROR: light = ppSmeared or PH\n"); return; }
  lightPP = light == "ppSmeared"; lightKappa = lightKappaArg; fixedNuis = fixedNuisArg;
  const TString tag = TString(clsTag[cls]) + "_" + bins + (lightPP ? "" : "_PHlight") + (lightKappa ? "" : "_lightFixed") + (fixedNuis ? "_fixedNuis" : "");
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL); initPlotStyle();
  fD = TFile::Open(Form("%s/%s", repo, dataName)); fPP = TFile::Open(Form("%s/%s", repo, ppName));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fD || !fPP || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  makeDraws();
  printf("muon-pT-binned profile-likelihood purity, PF PbPb %s, ptRel 0-5 GeV, muon-pT bins %s, light %s, light %s the extra smearing\n", clsName[cls], bins.Data(), light.Data(), lightKappa ? "takes" : "does NOT take");
  if(!buildFakes() || !buildSet(SI) || !buildSet(SB)) return;
  for(int w = 0; w < NW; w++){
    printf("  %3.0f-%3.0f GeV  fake %.3f  jets: 2D map 0-5 GeV %.0f (muon 15-150: %.0f)", wLo[w], wHi[w], fkPhi[w], dTot05[w], SI.c[w][0].N);
    for(int m = 0; m < SB.NM; m++) printf("  | mu %.0f-%.0f: %.0f, g->bb %.3f, c share %.3f, MC b %.3f", SB.mLo[m], SB.mHi[m], SB.c[w][m].N, SB.c[w][m].fGSnat, SB.c[w][m].cs, SB.c[w][m].truthB);
    printf("\n");
  }
  // template statistics per cell: a muon-pT bin with a few effective MC jets cannot carry its own shape
  printf("template effective MC entries per cell (b = flavor creation + g->bb | c | light), * = b or light below %.0f:\n", neffWarn);
  for(int w = 0; w < NW; w++){
    printf("  %3.0f-%3.0f", wLo[w], wHi[w]);
    for(int m = 0; m < SB.NM; m++){ const Cell &C = SB.c[w][m]; const bool low = C.neff[0] + C.neff[1] < neffWarn || C.neff[3] < neffWarn;
      printf("  | mu %.0f-%.0f: %.0f | %.0f | %.0f%s", SB.mLo[m], SB.mHi[m], C.neff[0] + C.neff[1], C.neff[2], C.neff[3], low ? " *" : ""); }
    printf("\n");
  }
  if(statsOnly) return;   // 5th argument: inputs and template statistics only, no fits
  // mean ptRel per muon-pT bin of the b and light templates at kappa = 0 and 0.015: the lever arm
  printf("template <ptRel> [GeV] at kappa 0 -> 0.015 (index 6), b flavor creation | light:\n");
  for(int w = 0; w < NW; w++){
    printf("  %3.0f-%3.0f", wLo[w], wHi[w]);
    for(int m = 0; m < SB.NM; m++){
      double mb[2] = {}, ml[2] = {}; const int ks[2] = {0, 6};
      for(int q = 0; q < 2; q++) for(int i = 0; i < NPR; i++){ mb[q] += (0.5*i + 0.25)*SB.c[w][m].t[0][ks[q]][i]; ml[q] += (0.5*i + 0.25)*SB.c[w][m].t[3][ks[q]][i]; }
      printf("  | mu %.0f-%.0f: b %.2f->%.2f  l %.2f->%.2f", SB.mLo[m], SB.mHi[m], mb[0], mb[1], ml[0], ml[1]);
    }
    printf("\n");
  }

  // ---- fits on data
  if(fixedNuis) printf("FIXED NUISANCES: kappa = 0, c weight 1 (theta_c = 0), g->bb share = natural %+.3f; only the b fractions float\n", delta0);
  S = &SI; useAlt = false; Result rI = best(); printResult("incl", rI);
  S = &SB; Result rB = best(); printResult(bins.Data(), rB);
  Profile pI{}, pB{}, qI{}, qB{}; Result aI, aB;
  double kl[4] = {-1, -1, -1, -1}, kh[4] = {-1, -1, -1, -1};
  const char *pn[4] = {"data incl", "data binned", "Asimov incl", "Asimov binned"}; const Profile *pp[4] = {&pI, &pB, &qI, &qB};
  double kDR = -1., ekDR = 0.;
  if(!fixedNuis){   // the kappa profiles and the Asimov constraint: only with kappa free
  S = &SI; pI = profileKappa(rI);
  S = &SB; pB = profileKappa(rB);
  // purity at the DeltaR-joint kappa (older inputs; for orientation)
  { TFile *fj = TFile::Open(Form("%s/rootFiles/bPurityResults/profileFit_PF_PbPb_%s.root", repo, clsTag[cls]));
    TNamed *inf = fj ? (TNamed*) fj->Get("info") : nullptr;
    if(inf){ TString t = inf->GetTitle(); const int i = t.Index("joint: delta"); if(i >= 0){ TString s = t(i, t.Length()); const int j = s.Index("kappa "); if(j >= 0) sscanf(TString(s(j + 6, 40)).Data(), "%lf +- %lf", &kDR, &ekDR); } }
    if(fj) fj->Close(); }
  // ---- Asimov from the binned best fit: expected constraint
  S = &SB; makeAsimov(rB);
  for(int w = 0; w < NW; w++){ for(int i = 0; i < NPR; i++){ double s = 0.; for(int m = 0; m < SB.NM; m++) s += SB.c[w][m].alt[i]; SI.c[w][0].alt[i] = s; } }
  useAlt = true;
  S = &SB; aB = best(); printResult("Asimov binned", aB); qB = profileKappa(aB);
  S = &SI; aI = best(); printResult("Asimov incl", aI); qI = profileKappa(aI);
  useAlt = false;
  kappaInterval(pI, rI.par[NW*SI.NM+1], kl[0], kh[0]); kappaInterval(pB, rB.par[NW*SB.NM+1], kl[1], kh[1]);
  kappaInterval(qI, aI.par[NW*SI.NM+1], kl[2], kh[2]); kappaInterval(qB, aB.par[NW*SB.NM+1], kl[3], kh[3]);
  printf("kappa profiles, -2 Delta lnL (68%% interval; -1 = no crossing inside [0, %.3f]):\n", kappaMax);
  for(int q = 0; q < 4; q++){ printf("  %-14s [%.4f, %.4f] ", pn[q], kl[q], kh[q]); for(int j = 0; j < NSC; j += 2) printf(" %.3f:%.1f", pp[q]->k[j], pp[q]->d2[j]); printf("\n"); }
  printf("purity spread over the kappa interval (data), incl | binned:\n");
  for(int w = 0; w < NW; w++){
    double a[2] = {9, 9}, b[2] = {-9, -9};
    for(int q = 0; q < 2; q++) for(int j = 0; j < NSC; j++) if(pp[q]->d2[j] < 1.){ a[q] = TMath::Min(a[q], pp[q]->pur[j][w]); b[q] = TMath::Max(b[q], pp[q]->pur[j][w]); }
    printf("  %3.0f-%3.0f  [%.3f, %.3f] | [%.3f, %.3f]\n", wLo[w], wHi[w], a[0], b[0], a[1], b[1]);
  }
  if(kDR >= 0.) printf("DeltaR-joint kappa (profileFit_PF_PbPb_%s.root, older data / templates): %.4f +- %.4f\n", clsTag[cls], kDR, ekDR);
  }   // !fixedNuis

  // ---- output file
  gSystem->mkdir(Form("%s/figures/bPurity/PFJets_PbPb/profileFit/muPtBins", repo), true);
  TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/profileFit_muPtBins_PF_PbPb_%s.root", repo, tag.Data()), "recreate");
  double e[NW+1]; for(int w = 0; w < NW; w++) e[w] = wLo[w]; e[NW] = wHi[NW-1];
  auto purH = [&](const char *nm, const Result &r){ TH1D *h = new TH1D(Form("h_bPurity_%s_%s", nm, clsTag[cls]), ";jet p_{T} [GeV];b purity (Hesse error)", NW, e);
    for(int w = 0; w < NW; w++){ h->SetBinContent(w+1, r.pur[w]); h->SetBinError(w+1, r.epur[w]); } h->Write(); return h; };
  purH("incl", rI); purH("binned", rB);
  for(int m = 0; m < SB.NM; m++){
    TH1D *h = new TH1D(Form("h_bPurity_mu%.0fto%.0f_%s", SB.mLo[m], SB.mHi[m], clsTag[cls]), ";jet p_{T} [GeV];b purity in the muon-pT bin", NW, e);
    TH1D *t = new TH1D(Form("h_truthB_mu%.0fto%.0f_%s", SB.mLo[m], SB.mHi[m], clsTag[cls]), ";jet p_{T} [GeV];PYTHIA+HYDJET DiJet truth b fraction x (1 - fake)", NW, e);
    for(int w = 0; w < NW; w++){ const Cell &C = SB.c[w][m]; h->SetBinContent(w+1, (1. - C.phi)*rB.par[w*SB.NM + m]); h->SetBinError(w+1, (1. - C.phi)*rB.err[w*SB.NM + m]); t->SetBinContent(w+1, (1. - C.phi)*C.truthB); }
    h->Write(); t->Write();
  }
  if(!fixedNuis) for(int q = 0; q < 4; q++){ TGraph g(NSC, pp[q]->k, pp[q]->d2); g.SetName(Form("g_kappaProfile_%s", TString(pn[q]).ReplaceAll(" ", "_").Data())); g.Write(); }
  TNamed info("info", Form("muon-pT-binned profile-likelihood b purity (profileLikelihoodFit_muPtBins_PF_PbPb.C), %s, muon-pT bins %s, light %s%s; ptRel 0-5 GeV, windows 80-300 GeV together; "
                           "free b fraction per window x muon bin, shared kappa (sigma_x = kappa x 100/pT), delta ~ N(%.3f, %.3f), theta_c ~ N(0,1); Barlow-Beeston lite. "
                           "kappa: incl %.4f +- %.4f [%.4f, %.4f], binned %.4f +- %.4f [%.4f, %.4f]; Asimov incl [%.4f, %.4f], binned [%.4f, %.4f]",
                           clsName[cls], bins.Data(), light.Data(), lightKappa ? "" : " (not smeared by kappa)", delta0, sigmaDelta, rI.par[NW*SI.NM+1], rI.err[NW*SI.NM+1], kl[0], kh[0], rB.par[NW*SB.NM+1], rB.err[NW*SB.NM+1], kl[1], kh[1], kl[2], kh[2], kl[3], kh[3]));
  info.Write(); fo->Close();

  // ---- figure 1: kappa profiles (left) and purity vs kappa (right); not with fixed nuisances
  if(!fixedNuis){
    TCanvas *cv = new TCanvas("cvK", "", 1900, 1100);   // legends in a strip above the panels: the minima move across the whole kappa range
    GridPads g = makeGridPads(cv, 2, 1, 0.075, 0.015, 0.11, 0.30);
    g.at(0, 0)->cd(); gPad->SetRightMargin(0.05);
    TH1F *fr = gPad->DrawFrame(0., 0., 1000.*kappaMax, 20.); for(TAxis *a : {fr->GetXaxis(), fr->GetYaxis()}){ a->SetLabelFont(43); a->SetLabelSize(32); a->SetNdivisions(505); }
    if(kDR >= 0.){ TBox *bx = new TBox(1000.*(kDR - ekDR), 10.5, 1000.*(kDR + ekDR), 20.); bx->SetFillColorAlpha(kGray, 0.6); bx->SetLineWidth(0); bx->Draw(); }
    TLine *l1 = new TLine(0., 1., 1000.*kappaMax, 1.); l1->SetLineStyle(3); l1->SetLineWidth(3); l1->SetLineColor(kGray+2); l1->Draw();
    const char *col[4] = {okabeHex[5], hexData, okabeHex[5], hexData}; const int sty[4] = {1, 1, 7, 7};
    TGraph *gr[4];
    for(int q = 0; q < 4; q++){
      double kx[NSC], yy[NSC]; for(int j = 0; j < NSC; j++){ kx[j] = 1000.*pp[q]->k[j]; yy[j] = TMath::Min(pp[q]->d2[j], 19.9); }
      gr[q] = new TGraph(NSC, kx, yy); gr[q]->SetLineWidth(q < 2 ? 5 : 4); gr[q]->SetLineStyle(sty[q]); gr[q]->SetLineColor(TColor::GetColor(col[q])); gr[q]->Draw("L same");
    }
    gPad->RedrawAxis();
    cv->cd(); TLegend *lk = new TLegend(0.075, 0.705, 0.53, 0.935); lk->SetBorderSize(0); lk->SetFillStyle(0); lk->SetTextFont(43); lk->SetTextSize(28);
    lk->AddEntry(gr[1], Form("data, muon #it{p}_{T} bins (%s)", bins.Data()), "l"); lk->AddEntry(gr[0], "data, one muon #it{p}_{T} bin", "l");
    lk->AddEntry(gr[3], "Asimov, muon #it{p}_{T} bins", "l"); lk->AddEntry(gr[2], "Asimov, one muon #it{p}_{T} bin", "l");
    if(kDR >= 0.){ TBox *lb = new TBox(); lb->SetFillColorAlpha(kGray, 0.6); lb->SetLineWidth(0); lk->AddEntry(lb, "#it{p}_{T}^{rel} + #DeltaR fit (older inputs)", "f"); }
    lk->SetHeader("extra axis smearing #sigma_{x} = #kappa #times 100 GeV / #it{p}_{T}^{jet}"); lk->Draw();
    TLatex a; a.SetNDC(); a.SetTextFont(43); a.SetTextSize(36); a.SetTextAlign(21);
    a.DrawLatex(0.075 + 0.455/2. + 0.02, 0.025, "#kappa #times 10^{3}"); a.SetTextAngle(90); a.DrawLatex(0.03, 0.11 + 0.59/2., "#minus2#Delta ln #it{L}");
    g.at(1, 0)->cd(); gPad->SetLeftMargin(0.22);
    TH1F *f2 = gPad->DrawFrame(0., 0., 1000.*kappaMax, 1.3); for(TAxis *ax : {f2->GetXaxis(), f2->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(32); ax->SetNdivisions(505); }
    const int wc[NW] = {1, 5, 3, 6, 7};
    TLegend *lw = new TLegend(0.60, 0.765, 0.985, 0.925); lw->SetNColumns(3); lw->SetBorderSize(0); lw->SetFillStyle(0); lw->SetTextFont(43); lw->SetTextSize(26);
    for(int w = 0; w < NW; w++) for(int q = 0; q < 2; q++){
      double kx[NSC], yy[NSC]; for(int j = 0; j < NSC; j++){ kx[j] = 1000.*pp[q]->k[j]; yy[j] = pp[q]->pur[j][w]; }
      TGraph *gg = new TGraph(NSC, kx, yy); gg->SetLineWidth(q == 1 ? 5 : 3); gg->SetLineStyle(q == 1 ? 1 : 7); gg->SetLineColor(TColor::GetColor(okabeHex[wc[w]])); gg->Draw("L same");
      const Result &r = q == 1 ? rB : rI; const int nm = q == 1 ? SB.NM : SI.NM;
      TGraph *pt = new TGraph(1); pt->SetPoint(0, 1000.*r.par[NW*nm+1], r.pur[w]); pt->SetMarkerStyle(q == 1 ? markFilledCircle : markOpenCircle); pt->SetMarkerSize(2.2); pt->SetMarkerColor(TColor::GetColor(okabeHex[wc[w]])); pt->Draw("P same");
      if(q == 1) lw->AddEntry(gg, Form("%.0f-%.0f GeV", wLo[w], wHi[w]), "l");
    }
    cv->cd(); lw->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(26); t.SetTextAlign(11);
    t.DrawLatex(0.60, 0.72, "solid: muon #it{p}_{T} bins, dashed: one bin; points: best fit");
    TLatex a2; a2.SetNDC(); a2.SetTextFont(43); a2.SetTextSize(36); a2.SetTextAlign(21); a2.DrawLatex(0.80, 0.025, "#kappa #times 10^{3}");
    a2.SetTextAngle(90); a2.DrawLatex(0.553, 0.11 + 0.59/2., "b purity at fixed #kappa");
    GridPads gh = g; gh.tm = 0.06; gh.cmsLabel(cv, "Internal", Form("PbPb %s (5.02 TeV)", clsName[cls]), 1.15);
    savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/profileFit/muPtBins/kappaProfile_%s.pdf", repo, tag.Data()));
  }
  // ---- figure 2: purity vs jet pT against the references
  {
    TCanvas *cv = new TCanvas("cvP", "", 1300, 1000);
    GridPads g = makeGridPads(cv, 1, 1, 0.13, 0.03, 0.12, 0.08); g.at(0, 0)->cd();
    TH1F *fr = gPad->DrawFrame(75., 0., 305., 1.6); g.styleFrame(fr, 0, 0); for(TAxis *a : {fr->GetXaxis(), fr->GetYaxis()}){ a->SetLabelFont(43); a->SetLabelSize(34); }
    TLegend *lg = new TLegend(0.16, 0.59, 0.95, 0.85); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(28);
    auto fromHist = [&](TFile *f, const char *hn, const char *hlo, const char *hhi, const char *hex, int mark, double size, const char *lab){
      TH1D *h = f ? (TH1D*) f->Get(hn) : nullptr; if(!h) return;
      TH1D *hl = hlo ? (TH1D*) f->Get(hlo) : nullptr, *hh = hhi ? (TH1D*) f->Get(hhi) : nullptr;
      TGraphAsymmErrors *gr = new TGraphAsymmErrors();
      for(int w = 0; w < NW; w++){ const double x = 0.5*(wLo[w] + wHi[w]); const int b = h->FindBin(x); const int n = gr->GetN(); gr->SetPoint(n, x, h->GetBinContent(b));
        if(hl && hh) gr->SetPointError(n, 0., 0., h->GetBinContent(b) - hl->GetBinContent(b), hh->GetBinContent(b) - h->GetBinContent(b)); }
      const int c = TColor::GetColor(hex); gr->SetMarkerColor(c); gr->SetLineColor(c); gr->SetMarkerStyle(mark); gr->SetMarkerSize(size); gr->SetLineWidth(4); gr->Draw("P same");
      lg->AddEntry(gr, lab, hl ? "pe" : "p");
    };
    auto fromRes = [&](const Result &r, const char *hex, int mark, double size, const char *lab){
      TGraphErrors *gr = new TGraphErrors();
      for(int w = 0; w < NW; w++){ gr->SetPoint(w, 0.5*(wLo[w] + wHi[w]), r.pur[w]); gr->SetPointError(w, 0., r.epur[w]); }
      const int c = TColor::GetColor(hex); gr->SetMarkerColor(c); gr->SetLineColor(c); gr->SetMarkerStyle(mark); gr->SetMarkerSize(size); gr->SetLineWidth(4); gr->Draw("P same");
      lg->AddEntry(gr, lab, "pe");
    };
    TFile *fN = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_PFJets_PbPb.root", repo));
    TFile *fC = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2loose.root", repo));
    TFile *fJ = TFile::Open(Form("%s/rootFiles/bPurityResults/profileFit_PF_PbPb_%s.root", repo, clsTag[cls]));
    // MC truth line
    TGraph *gT = new TGraph(); for(int w = 0; w < NW; w++){ double Nw = 0., t = 0.; for(int m = 0; m < SB.NM; m++){ Nw += SB.c[w][m].N; t += SB.c[w][m].N*(1. - SB.c[w][m].phi)*SB.c[w][m].truthB; } gT->SetPoint(w, 0.5*(wLo[w] + wHi[w]), t/Nw); }
    gT->SetLineColor(TColor::GetColor(okabeHex[7])); gT->SetLineWidth(4); gT->SetLineStyle(2); gT->Draw("L same");
    fromHist(fN, Form("h_bPurity_nominal_%s", clsTag[cls]), nullptr, nullptr, "#8C8C8C", markOpenSquare, 2.6, "per-window #it{p}_{T}^{rel} fit (ptRel-only chain)");
    fromHist(fC, Form("h_bPurity_nominal_%s", clsTag[cls]), nullptr, nullptr, okabeHex[3], markCross, 2.8, "CSVv2 > 0.54 + #it{p}_{T}^{rel} (nominal)");
    fromHist(fJ, Form("h_bPurity_joint_%s", clsTag[cls]), Form("h_bPurity_joint_lo_%s", clsTag[cls]), Form("h_bPurity_joint_hi_%s", clsTag[cls]), okabeHex[1], markOpenDiamond, 3.0, "#it{p}_{T}^{rel} + #DeltaR profile fit (older inputs)");
    fromRes(rI, okabeHex[5], markOpenCircle, 2.6, "#it{p}_{T}^{rel} profile fit, one muon #it{p}_{T} bin");
    fromRes(rB, hexData, markFilledCircle, 2.4, Form("#it{p}_{T}^{rel} profile fit, muon #it{p}_{T} bins (%s)", bins.Data()));
    lg->AddEntry(gT, "PYTHIA+HYDJET truth #times (1 #minus fake fraction)", "l");
    lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(34); t.SetTextAlign(13);
    t.DrawLatex(0.17, 0.90, Form("PbPb %s, muon-tagged PF jets, #kappa: %.1f (one bin), %.1f (bins) #times 10^{-3}", clsName[cls], 1000.*rI.par[NW*SI.NM+1], 1000.*rB.par[NW*SB.NM+1]));
    TLatex a; a.SetNDC(); a.SetTextFont(43); a.SetTextSize(40); a.SetTextAlign(21);
    a.DrawLatex(0.13 + 0.84/2., 0.02, "Jet #it{p}_{T} (GeV)"); a.SetTextAngle(90); a.DrawLatex(0.04, 0.12 + 0.80/2., "b purity");
    g.cmsLabel(cv, "Internal", "PbPb (5.02 TeV)", 1.0);
    savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/profileFit/muPtBins/purity_%s.pdf", repo, tag.Data()));
  }
  // ---- figure 3: purity per muon-pT bin vs PYTHIA+HYDJET truth
  {
    TCanvas *cv = new TCanvas("cvM", "", 1300, 1000);
    GridPads g = makeGridPads(cv, 1, 1, 0.13, 0.03, 0.12, 0.08); g.at(0, 0)->cd();
    TH1F *fr = gPad->DrawFrame(75., 0., 305., 1.6); g.styleFrame(fr, 0, 0); for(TAxis *a : {fr->GetXaxis(), fr->GetYaxis()}){ a->SetLabelFont(43); a->SetLabelSize(34); }
    TLegend *lg = new TLegend(0.16, 0.67, 0.95, 0.86); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(28);
    const char *mc[NMMAX] = {okabeHex[5], okabeHex[1], okabeHex[3], okabeHex[6], okabeHex[7], okabeHex[2], hexData, "#8C8C8C"};
    const int mk[NMMAX] = {markFilledCircle, markFilledSquare, markFilledDiamond, markOpenCircle, markOpenSquare, markOpenDiamond, markCross, 34};
    for(int m = 0; m < SB.NM; m++){
      TGraphErrors *gr = new TGraphErrors(); TGraph *gt = new TGraph();
      for(int w = 0; w < NW; w++){ const Cell &C = SB.c[w][m]; const double x = 0.5*(wLo[w] + wHi[w]);
        gr->SetPoint(w, x, (1. - C.phi)*rB.par[w*SB.NM + m]); gr->SetPointError(w, 0., (1. - C.phi)*rB.err[w*SB.NM + m]); gt->SetPoint(w, x, (1. - C.phi)*C.truthB); }
      const int c = TColor::GetColor(mc[m]);
      gt->SetLineColor(c); gt->SetLineWidth(4); gt->SetLineStyle(2); gt->Draw("L same");
      gr->SetMarkerColor(c); gr->SetLineColor(c); gr->SetMarkerStyle(mk[m]); gr->SetMarkerSize(mk[m] == markFilledDiamond ? 3.0 : 2.4); gr->SetLineWidth(4); gr->Draw("P same");
      lg->AddEntry(gr, Form("muon #it{p}_{T} %.0f-%.0f GeV", SB.mLo[m], SB.mHi[m]), "pe");
      if(m == SB.NM - 1){ TGraph *gk = new TGraph(); gk->SetLineColor(kGray+2); gk->SetLineWidth(4); gk->SetLineStyle(2); lg->AddEntry(gk, "dashed: PYTHIA+HYDJET truth #times (1 #minus fake fraction), same colour", "l"); }
    }
    lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(34); t.SetTextAlign(13);
    t.DrawLatex(0.17, 0.90, Form("PbPb %s, binned fit, #kappa = %.1f #times 10^{-3} (shared)", clsName[cls], 1000.*rB.par[NW*SB.NM+1]));
    TLatex a; a.SetNDC(); a.SetTextFont(43); a.SetTextSize(40); a.SetTextAlign(21);
    a.DrawLatex(0.13 + 0.84/2., 0.02, "Jet #it{p}_{T} (GeV)"); a.SetTextAngle(90); a.DrawLatex(0.04, 0.12 + 0.80/2., "b purity in the muon #it{p}_{T} bin");
    g.cmsLabel(cv, "Internal", "PbPb (5.02 TeV)", 1.0);
    savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/profileFit/muPtBins/purityPerMuBin_%s.pdf", repo, tag.Data()));
  }
  // ---- figure 4: data vs fitted model, rows = muon-pT bins, columns = jet-pT windows (unit area per GeV)
  {
    S = &SB;
    TCanvas *cv = new TCanvas("cvF", "", 2000, 300 + 330*SB.NM);
    GridPads g = makeGridPads(cv, NW, SB.NM, 0.07, 0.012, 0.10, 0.13);
    TH1D *lD = nullptr, *lB = nullptr, *lL = nullptr, *lF = nullptr;
    for(int m = 0; m < SB.NM; m++){
      double ymax = 0.;
      for(int w = 0; w < NW; w++) for(int i = 0; i < NPR; i++) ymax = TMath::Max(ymax, (SB.c[w][m].d[i] + sqrt(SB.c[w][m].d[i]))/SB.c[w][m].N/0.5);
      for(int w = 0; w < NW; w++){
        const Cell &C = SB.c[w][m]; double mu[NPR], va[NPR], comp[3][NPR]; expect(C, rB.par[w*SB.NM + m], rB.par, mu, va, comp);
        double sm = 0.; for(int i = 0; i < NPR; i++) sm += mu[i];
        TH1D *hB = new TH1D(Form("fB_%d_%d", w, m), "", NPR, 0., 5.), *hL = (TH1D*) hB->Clone(Form("fL_%d_%d", w, m)), *hF = (TH1D*) hB->Clone(Form("fF_%d_%d", w, m)), *hd = (TH1D*) hB->Clone(Form("fd_%d_%d", w, m));
        for(int i = 0; i < NPR; i++){ hB->SetBinContent(i+1, comp[0][i]/sm/0.5); hL->SetBinContent(i+1, comp[1][i]/sm/0.5); hF->SetBinContent(i+1, comp[2][i]/sm/0.5);
          hd->SetBinContent(i+1, C.d[i]/C.N/0.5); hd->SetBinError(i+1, sqrt(C.d[i])/C.N/0.5); }
        THStack *stk = new THStack(Form("stF_%d_%d", w, m), "");
        const int cF = TColor::GetColor("#8C8C8C"), cL = TColor::GetColor(hexMC), cB = TColor::GetColor(okabeHex[1]);
        for(auto pr : std::vector<std::pair<TH1D*, int>>{{hF, cF}, {hL, cL}, {hB, cB}}){ pr.first->SetFillColorAlpha(pr.second, 0.75); pr.first->SetLineColor(pr.second); pr.first->SetLineWidth(2); stk->Add(pr.first); }
        g.at(w, m)->cd();
        TH1F *fr = gPad->DrawFrame(0., 0., 5., 1.25*ymax); g.styleFrame(fr, w, m);
        for(TAxis *a : {fr->GetXaxis(), fr->GetYaxis()}){ a->SetLabelFont(43); a->SetLabelSize(w == 0 || m == SB.NM - 1 ? 26 : 0); }
        if(w > 0) fr->GetYaxis()->SetLabelSize(0);
        if(m < SB.NM - 1) fr->GetXaxis()->SetLabelSize(0);
        stk->Draw("hist same");
        styleH(hd, hexData, markFilledCircle, 1.6); hd->SetLineWidth(3); hd->Draw("E1 X0 same");
        gPad->RedrawAxis();
        TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(24); la.SetTextAlign(33);
        const double xr = 1. - gPad->GetRightMargin() - 0.04;
        if(m == 0) { la.SetTextSize(28); la.DrawLatex(xr, g.frameTop(m) - 0.05, Form("%.0f-%.0f GeV", wLo[w], wHi[w])); la.SetTextSize(24); }
        if(w == 0) { la.SetTextAlign(13); la.SetTextSize(26); la.DrawLatex(g.frameLeft(w) + 0.05, g.frameTop(m) - 0.05, Form("#mu %.0f-%.0f GeV", SB.mLo[m], SB.mHi[m])); la.SetTextAlign(33); la.SetTextSize(24); }
        const double dv = nllCell(C, rB.par[w*SB.NM + m], rB.par, true);
        la.DrawLatex(xr, g.frameTop(m) - (m == 0 ? 0.20 : 0.07), Form("f_{b} %.2f, dev. %.1f/9", rB.par[w*SB.NM + m], dv));
        if(w == 0 && m == 0){ lD = hd; lB = hB; lL = hL; lF = hF; }
      }
    }
    cv->cd();
    TLegend *lg = new TLegend(0.07, 0.885, 0.62, 0.955); lg->SetNColumns(4); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(30);
    lg->AddEntry(lD, "PbPb data", "pe"); lg->AddEntry(lB, "b", "f"); lg->AddEntry(lL, "light + c", "f"); lg->AddEntry(lF, "fake #mu-jet", "f"); lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(28); t.SetTextAlign(31);
    t.DrawLatex(0.988, 0.93, Form("PbPb %s, #kappa = %.1f #times 10^{-3}, g#rightarrowb#bar{b} shift %+.3f, c weight %.2f", clsName[cls], 1000.*rB.par[NW*SB.NM+1], rB.par[NW*SB.NM], 1. + cMultStep*rB.par[NW*SB.NM+2]));
    TLatex a; a.SetNDC(); a.SetTextFont(43); a.SetTextSize(36); a.SetTextAlign(21);
    a.DrawLatex(0.07 + (1. - 0.07 - 0.012)/2., 0.015, "Muon #it{p}_{T}^{rel} (GeV)"); a.SetTextAngle(90); a.DrawLatex(0.02, 0.10 + (1. - 0.10 - 0.13)/2., "Fraction of jets / GeV");
    const double lsc = 1290./cv->GetWh();   // label sizes are canvas-height fractions: keep them the 3-row size on taller canvases
    GridPads gh = g; gh.tm = 0.055*lsc; gh.cmsLabel(cv, "Internal", "PbPb (5.02 TeV)", lsc);
    savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/profileFit/muPtBins/fits_%s.pdf", repo, tag.Data()));
  }
}
