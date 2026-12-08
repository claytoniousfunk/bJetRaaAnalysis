// Profile-likelihood b-purity fit, PF PbPb, one class at a time (2026-10-21, user; first 0-10%).
//
// Replaces the per-window 2-template fit (doFit: one free b fraction per window, the template
// shapes fixed, a fit range chosen by hand) with ONE binned Poisson likelihood over every
// jet-pT window of the class, 80-300 GeV, built from TWO observables of the same muon-tagged jets:
//
//   ptRel, 0-5 GeV (0.5 GeV bins):
//     mu_wi = N_w [ phi_w F_wi + (1 - phi_w) ( f_w B_wi(delta, kappa) + (1 - f_w) LC_wi(theta_c, kappa) ) ]
//   muon-jet DeltaR, 0-0.30 (0.01 bins; the 0.4 tag-cone edge left out, model renormalised there):
//     the same form with DeltaR templates and the DeltaR fake shape, SAME f_w, delta, theta_c, kappa
//
//   f_w      b fraction of the non-fake jets in window w (FREE, one per window);
//            purity = (1 - phi_w) f_w, b / all tagged jets over 0-5 GeV as the nominal chain
//   phi_w    fake mu-jet fraction, FIXED from the mixed-event T2 + T3 estimate (as nominal; the
//            DeltaR fake shape as in tuneAxisSmear_dR_PF_PbPb.C)
//   B        b template (1 - s) bFC + s bGS, s = natural g->bb share + delta;
//            delta shared by all windows, Gaussian prior N(delta0, sigmaDelta)
//   LC       light + c at the c share scaled by m = 1 + 0.2 theta_c (theta_c ~ N(0, 1), shared)
//   kappa    EXTRA jet-axis smearing of every flavor beyond PYTHIA+HYDJET, sigma_x = kappa x
//            (100 GeV / window centre) (underlying-event fluctuations scale ~ 1/pT), shared,
//            NO prior (kappa in [0, kappaMax]).
//              ptRel:  b and c of PYTHIA+HYDJET toy-smeared by sigma_x (axisSigmaExtraPbPbPF), the
//                      light template's smearing refitted to those b and c as in the nominal build;
//                      common random numbers on the grid (axisToySeedCommon) so the shapes are smooth
//              DeltaR: PYTHIA+HYDJET b, g->bb, c, light DeltaR, the axis offset by an isotropic
//                      Gaussian sigma_x, sampled with fixed draws (smearDR, as the DeltaR tune)
//            the shapes are interpolated bin by bin (cubic, Catmull-Rom) on a kappa grid ("vertical morphing")
//   Barlow-Beeston lite: one multiplicative nuisance per bin for the templates' MC statistics,
//            profiled analytically (Conway, arXiv:1103.0354)
// DeltaR responds to the axis smearing directly and only weakly to the flavor mix, so it pins
// kappa, which ptRel alone cannot separate from the b fraction in central events.
// Minimized with Minuit2; purity intervals from the PROFILE likelihood (-2 Delta lnL = 1, every
// other parameter refitted), Hesse errors printed for comparison.
//
// Configurations (all on the same data and templates):
//   "repro"     ptRel only; delta fixed at delta0, kappa = 0, theta_c = 0, no Barlow-Beeston:
//               must reproduce the per-window 0-5 GeV fit of the purity variant (gsAbs0p175_fit5)
//   "ptRel"     ptRel only, delta, theta_c, kappa profiled, Barlow-Beeston
//   "joint"     ptRel + DeltaR                                         <- the method
//   "joint03"   ptRel 0-3 GeV + DeltaR (edge-stability check: should agree with "joint")
// plus the kappa profile (ptRel only and joint) and a toy closure of "joint" (pseudo-data in both
// observables drawn from the fitted model, refitted: bias and pull of every purity).
//
// Output: rootFiles/bPurityResults/profileFit_PF_PbPb_<C>.root and
//         figures/bPurity/PFJets_PbPb/profileFit/{purity,fits_ptRel,fits_dR,kappaScan_toys}_<C>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'profileLikelihoodFit_PF_PbPb.C(0)'   // 0 = 0-10%
//                                   root -l -b -q 'profileLikelihoodFit_PF_PbPb.C(0,1)' // JER-smeared MC templates
#include "RooMsgService.h"
#include "Math/Minimizer.h"
#include "Math/Factory.h"
#include "Math/Functor.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TLegend.h"
#include "THStack.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include "TRandom3.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"

namespace plf {
const int NWMAX = 20;
int NW = 5;   // set from the binning argument
double wLo[NWMAX] = {80., 100., 120., 150., 200.}, wHi[NWMAX] = {100., 120., 150., 200., 300.};
// binnings (third argument): "nominal" = the chain's purity windows; "split" = the wide windows
// halved (bin-width test: 150-175/175-200, 200-250/250-300); "fine" = 10 GeV from 50 GeV, then
// 120-135-150-175-200-250-300 (how low and how fine); "fine70" / "fine80" the same from 70 / 80 GeV
inline bool setBinning(const TString &b){
  std::vector<double> e;
  if(b == "nominal")    e = {80, 100, 120, 150, 200, 300};
  else if(b == "split") e = {80, 100, 120, 150, 175, 200, 250, 300};
  else if(b == "fine")  e = {50, 60, 70, 80, 90, 100, 110, 120, 135, 150, 175, 200, 250, 300};
  else if(b == "fine70") e = {70, 80, 90, 100, 110, 120, 135, 150, 175, 200, 250, 300};
  else if(b == "fine80") e = {80, 90, 100, 110, 120, 135, 150, 175, 200, 250, 300};
  else return false;
  NW = (int) e.size() - 1;
  for(int w = 0; w < NW; w++){ wLo[w] = e[w]; wHi[w] = e[w+1]; }
  return true;
}
const int NK = 9;
const double kGrid[NK] = {0., 0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.0175, 0.02};   // sigma_x = kappa x 100 / pT
const double kappaMax = 0.02;
double delta0 = 0.175, sigmaDelta = 0.10;    // g->bb prior (absolute shift of the share)
const double cMultStep = 0.20;               // theta_c = 1 <-> c weight x 1.2
const int nToys = 300;
const int dRRebinF = 4;                      // DeltaR 0.0025 -> 0.01
const double dRFitMax = 0.30, dRTagMax = 0.40;
const int NSample = 400;                     // DeltaR smearing draws per bin (as the DeltaR tune)

// one observable of one window
struct Obs {
  TH1D *d = nullptr, *F = nullptr;           // data counts, unit fake shape
  double N = 0., phi = 0.;                   // data count over the full template range, fake fraction
  int nFit = 0;                              // bins entering the likelihood (1..nFit)
  std::vector<TH1D*> bFC, bGS, c, l;         // unit shapes, one per kappa grid point
};
struct Win { Obs pr, dr; double fGSnat = 0., cs = 0., truthB = 0.; double nomP[2] = {0, 0}; };   // truthB: PYTHIA+HYDJET truth b fraction of tagged jets (DiJet, natural g->bb)
Win W[NWMAX];
bool useBB = true, useDR = true, usePR = true;
int prFitBins = 10;                          // 10 = 0-5 GeV, 6 = 0-3 GeV
TH1D *toyPR[NWMAX] = {nullptr}, *toyDR[NWMAX] = {nullptr};

// ---- DeltaR helpers (as tuneAxisSmear_dR_PF_PbPb.C)
struct UnitDraws { double u[NSample], th[NSample], z1[NSample], z2[NSample]; };
UnitDraws makeDraws(){ UnitDraws d; TRandom3 r(4357); for(int s = 0; s < NSample; s++){ d.u[s] = r.Uniform(); d.th[s] = r.Uniform(0., TMath::TwoPi()); d.z1[s] = r.Gaus(); d.z2[s] = r.Gaus(); } return d; }
TH1D* smearDR(TH1D *h, double sigma, const UnitDraws &d, const char *name){
  TH1D *o = (TH1D*) h->Clone(name); o->Reset(); o->SetDirectory(nullptr);
  if(sigma <= 0.){ o->Add(h); return o; }
  std::vector<double> e2(h->GetNbinsX() + 2, 0.);
  for(int i = 1; i <= h->GetNbinsX(); i++){
    double w = h->GetBinContent(i); if(w <= 0.) continue;
    double rel = h->GetBinError(i)/w, lo = h->GetXaxis()->GetBinLowEdge(i), wd = h->GetXaxis()->GetBinWidth(i);
    for(int s = 0; s < NSample; s++){
      double r = lo + d.u[s]*wd, x = r*cos(d.th[s]) + sigma*d.z1[s], y = r*sin(d.th[s]) + sigma*d.z2[s];
      int j = o->FindBin(sqrt(x*x + y*y)); o->AddBinContent(j, w/NSample); e2[j] += pow(rel*w/NSample, 2)*NSample;
    }
  }
  for(int j = 1; j <= o->GetNbinsX(); j++) o->SetBinError(j, sqrt(e2[j]));
  return o;
}
TH1D* dRCls(TFile *f, const char *fmt, int c, double lo, double hi, const char *tag){
  TH1D *s = nullptr;
  const bool ultra = TString(f->GetName()).Contains("ultraFineCentBins");
  const int s0 = ultra ? clsSlice[c][0] : c + 1, s1 = ultra ? clsSlice[c][1] : c + 1;
  for(int sl = s0; sl <= s1; sl++){
    TH2D *H = nullptr; f->GetObject(Form(fmt, sl), H); if(!H) continue;
    TH1D *p = H->ProjectionX(Form("%s_%d", tag, uidP++), H->GetYaxis()->FindBin(lo + 1e-6), H->GetYaxis()->FindBin(hi - 1e-6));
    p->SetDirectory(nullptr); if(!s) s = p; else { s->Add(p); delete p; }
  }
  if(s) s->Rebin(dRRebinF);
  return s;
}
double neff(TH1D *h){ double a = 0, b = 0; for(int i = 1; i <= h->GetNbinsX(); i++){ a += h->GetBinContent(i); b += pow(h->GetBinError(i), 2); } return b > 0 ? a*a/b : 0; }
int gTplIdx = 0;   // PYTHIA+HYDJET variant: 0 nominal, 1 JER-smeared jets (T1), 2/3 JEU up/down
TH1D* dRMC(const PHFiles &ph, std::vector<int> samples, std::vector<const char*> fls, int c, double lo, double hi){
  TH1D *out = nullptr; double nTot = 0.;
  for(int s : samples){
    TH1D *h = nullptr;
    for(const char *fl : fls){ TH1D *p = dRCls(phFile(ph, s, lo), Form("h_muJetDr_recoJetPt_%sJets_C%%dT%d", fl, gTplIdx), c, lo, hi, "mcdr"); if(!p) continue; if(!h) h = p; else { h->Add(p); delete p; } }
    if(!h || h->Integral() <= 0.){ delete h; continue; }
    const double ne = neff(h); h->Scale(ne/h->Integral()); nTot += ne;
    if(!out) out = h; else { out->Add(h); delete h; }
  }
  if(out && nTot > 0.) out->Scale(1./nTot);
  return out;
}
// unit shape over [0, xMax) on the reference binning
TH1D* unitOn(TH1D *h, TH1D *ref, double xMax, const char *name){
  TH1D *o = (TH1D*) ref->Clone(name); o->Reset(); o->SetDirectory(nullptr);
  for(int i = 1; i <= h->GetNbinsX(); i++){
    double x = h->GetBinCenter(i); if(x < 0. || x >= xMax) continue;
    int j = o->FindBin(x);
    o->SetBinContent(j, o->GetBinContent(j) + h->GetBinContent(i));
    o->SetBinError(j, std::hypot(o->GetBinError(j), h->GetBinError(i)));
  }
  double s = o->Integral(1, o->FindBin(xMax - 1e-6)); if(s > 0.) o->Scale(1./s);
  return o;
}

// cubic (Catmull-Rom, C1-continuous) interpolation in kappa, bin by bin: piecewise-linear
// morphing has gradient jumps at the grid points, which the high-statistics DeltaR term turns
// into kinks that stall Minuit (status 3, most toys unconverged)
inline void morph(const std::vector<TH1D*> &g, double kappa, int i, double &v, double &e){
  int k = 0; while(k < NK - 2 && kappa > kGrid[k+1]) k++;
  double t = (kappa - kGrid[k])/(kGrid[k+1] - kGrid[k]); t = TMath::Max(0., TMath::Min(1., t));
  const int km = TMath::Max(0, k - 1), kp = TMath::Min(NK - 1, k + 2);
  auto cr = [&](double p0, double p1, double p2, double p3){
    // grid spacing is not uniform: tangents from the neighbouring slopes, scaled to [k, k+1]
    const double h = kGrid[k+1] - kGrid[k];
    const double m1 = (km < k)  ? (p2 - p0)/(kGrid[k+1] - kGrid[km])*h : (p2 - p1);
    const double m2 = (kp > k+1) ? (p3 - p1)/(kGrid[kp] - kGrid[k])*h  : (p2 - p1);
    const double t2 = t*t, t3 = t2*t;
    return (2*t3 - 3*t2 + 1)*p1 + (t3 - 2*t2 + t)*m1 + (-2*t3 + 3*t2)*p2 + (t3 - t2)*m2;
  };
  v = TMath::Max(0., cr(g[km]->GetBinContent(i), g[k]->GetBinContent(i), g[k+1]->GetBinContent(i), g[kp]->GetBinContent(i)));
  e = (1. - t)*g[k]->GetBinError(i) + t*g[k+1]->GetBinError(i);
}

// parameters: [0..NW-1] f_w, [NW] delta, [NW+1] kappa, [NW+2] theta_c
const int NPMAX = NWMAX + 3;
int NP = 8;   // NW + 3
inline void expect(const Obs &O, double fGSnat, double cs, double f, int i, const double *p, double &mu, double &var){
  const double s = TMath::Max(0., TMath::Min(1., fGSnat + p[NW]));
  const double m = TMath::Max(0., 1. + cMultStep*p[NW+2]);
  const double sc = cs*m/(1. - cs + cs*m);
  double bf, ebf, bg, ebg, cc, ec, ll, el;
  morph(O.bFC, p[NW+1], i, bf, ebf); morph(O.bGS, p[NW+1], i, bg, ebg);
  morph(O.c,   p[NW+1], i, cc, ec);  morph(O.l,   p[NW+1], i, ll, el);
  const double B = (1. - s)*bf + s*bg, LC = (1. - sc)*ll + sc*cc;
  const double Fv = O.F ? O.F->GetBinContent(i) : 0., eF = O.F ? O.F->GetBinError(i) : 0.;
  mu = O.N*(O.phi*Fv + (1. - O.phi)*(f*B + (1. - f)*LC));
  var = O.N*O.N*(pow(O.phi*eF, 2) + pow(1. - O.phi, 2)*(f*f*(pow((1. - s)*ebf, 2) + pow(s*ebg, 2))
                                                        + (1. - f)*(1. - f)*(pow((1. - sc)*el, 2) + pow(sc*ec, 2))));
}
// -lnL of one observable of one window over bins 1..nFit, model renormalised to the in-range data
double nllObs(const Obs &O, TH1D *d, int nFit, double fGSnat, double cs, double f, const double *p){
  double muIn = 0., nIn = 0.; std::vector<double> mu(nFit + 1), va(nFit + 1);
  for(int i = 1; i <= nFit; i++){ expect(O, fGSnat, cs, f, i, p, mu[i], va[i]); muIn += mu[i]; nIn += d->GetBinContent(i); }
  const double sc = muIn > 0. ? nIn/muIn : 1.;
  double L = 0.;
  for(int i = 1; i <= nFit; i++){
    double m = TMath::Max(mu[i]*sc, 1e-9), n = d->GetBinContent(i);
    if(useBB && va[i] > 0.){
      const double s2 = va[i]*sc*sc/(m*m), a = 1. - m*s2, beta = 0.5*(a + sqrt(a*a + 4.*n*s2));
      const double mb = TMath::Max(m*beta, 1e-9);
      L += mb - n*log(mb) + (beta - 1.)*(beta - 1.)/(2.*s2);
    } else L += m - n*log(m);
  }
  return L;
}
double nll(const double *p){
  double L = 0.;
  for(int w = 0; w < NW; w++){
    if(usePR) L += nllObs(W[w].pr, toyPR[w] ? toyPR[w] : W[w].pr.d, prFitBins, W[w].fGSnat, W[w].cs, p[w], p);
    if(useDR) L += nllObs(W[w].dr, toyDR[w] ? toyDR[w] : W[w].dr.d, W[w].dr.nFit, W[w].fGSnat, W[w].cs, p[w], p);
  }
  return L + 0.5*pow((p[NW] - delta0)/sigmaDelta, 2) + 0.5*p[NW+2]*p[NW+2];
}

struct Result { double par[NPMAX], err[NPMAX], pur[NWMAX], epur[NWMAX], lo[NWMAX], hi[NWMAX], nll; int status, hesse; };   // status: Migrad; hesse: Hesse (0 = positive-definite covariance)
Result fit(const double *start, bool fixDelta, bool fixKappa, bool fixC, int fixF = -1, double fVal = 0.){
  ROOT::Math::Minimizer *mn = ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");
  mn->SetPrintLevel(0); mn->SetStrategy(1); mn->SetMaxFunctionCalls(200000);
  mn->SetErrorDef(0.5);    // -lnL: one sigma at Delta(-lnL) = 0.5 (the default 1 is for a chi2)
  mn->SetTolerance(0.1);   // Migrad stops at EDM < 0.002 x 0.1 x 0.5 = 1e-4 in -lnL
  ROOT::Math::Functor fn(&nll, NP); mn->SetFunction(fn);
  for(int w = 0; w < NW; w++){
    if(w == fixF) mn->SetFixedVariable(w, Form("f%d", w), fVal);
    else mn->SetLimitedVariable(w, Form("f%d", w), start[w], 0.02, 0., 1.);
  }
  if(fixDelta) mn->SetFixedVariable(NW, "delta", start[NW]); else mn->SetLimitedVariable(NW, "delta", start[NW], 0.02, -0.3, 0.8);
  if(fixKappa) mn->SetFixedVariable(NW+1, "kappa", start[NW+1]); else mn->SetLimitedVariable(NW+1, "kappa", start[NW+1], 0.002, 0., kappaMax);
  if(fixC) mn->SetFixedVariable(NW+2, "thetaC", start[NW+2]); else mn->SetLimitedVariable(NW+2, "thetaC", start[NW+2], 0.2, -4., 4.);
  mn->Minimize();
  Result r{}; r.status = mn->Status(); r.hesse = -1;
  if(fixF < 0){ mn->Hesse(); r.hesse = mn->Status(); }
  r.nll = mn->MinValue();
  for(int k = 0; k < NP; k++){ r.par[k] = mn->X()[k]; r.err[k] = mn->Errors()[k]; }
  for(int w = 0; w < NW; w++){ r.pur[w] = (1. - W[w].pr.phi)*r.par[w]; r.epur[w] = (1. - W[w].pr.phi)*r.err[w]; r.lo[w] = r.hi[w] = r.pur[w]; }
  delete mn;
  return r;
}
// profile-likelihood interval of each purity: scan f_w, every other parameter refitted
void profileIntervals(Result &r, bool fixDelta, bool fixKappa, bool fixC){
  for(int w = 0; w < NW; w++){
    auto q = [&](double f){ Result s = fit(r.par, fixDelta, fixKappa, fixC, w, f); return 2.*(s.nll - r.nll); };
    const double f0 = r.par[w];
    auto edge = [&](int dir){   // bisection for q = 1 between f0 and the boundary on that side
      double a = f0, b = dir > 0 ? 1. : 0.;
      if(q(b) < 1.) return b;
      for(int it = 0; it < 16; it++){ double m = 0.5*(a + b); if(q(m) < 1.) a = m; else b = m; }
      return 0.5*(a + b);
    };
    r.lo[w] = (1. - W[w].pr.phi)*edge(-1); r.hi[w] = (1. - W[w].pr.phi)*edge(+1);
  }
}
void printResult(const char *name, const Result &r, bool prof = false){
  printf("%-8s migrad %d hesse %d  -lnL %.2f  delta %+.3f +- %.3f  kappa %.4f +- %.4f  theta_c %+.2f +- %.2f\n         purity:",
         name, r.status, r.hesse, r.nll, r.par[NW], r.err[NW], r.par[NW+1], r.err[NW+1], r.par[NW+2], r.err[NW+2]);
  for(int w = 0; w < NW; w++){
    if(prof) printf("  %3.0f-%3.0f %.3f %+.3f/%+.3f", wLo[w], wHi[w], r.pur[w], r.hi[w] - r.pur[w], r.lo[w] - r.pur[w]);
    else     printf("  %3.0f-%3.0f %.3f+-%.3f", wLo[w], wHi[w], r.pur[w], r.epur[w]);
  }
  printf("\n");
}
// deviance against the saturated model, one observable of one window (goodness of fit)
double devObs(const Obs &O, int nFit, double fGSnat, double cs, double f, const double *p, int &ndf){
  double muIn = 0., nIn = 0.; std::vector<double> mu(nFit + 1), va(nFit + 1);
  for(int i = 1; i <= nFit; i++){ expect(O, fGSnat, cs, f, i, p, mu[i], va[i]); muIn += mu[i]; nIn += O.d->GetBinContent(i); }
  const double sc = nIn/muIn; double D = 0.;
  for(int i = 1; i <= nFit; i++){
    double m = mu[i]*sc, n = O.d->GetBinContent(i);
    if(useBB && va[i] > 0.){ double s2 = va[i]*sc*sc/(m*m), a = 1. - m*s2; m *= 0.5*(a + sqrt(a*a + 4.*n*s2)); }
    D += 2.*(m - n + (n > 0. ? n*log(n/m) : 0.)); ndf++;
  }
  ndf -= 1;
  return D;
}
} // namespace plf

// tplIdx: PYTHIA+HYDJET template variant for BOTH observables (buildTemplatesPbPb's tplIdx and the
// DeltaR T<idx> histograms): 0 nominal, 1 JER-smeared jets (+20% resolution, the JER systematic's
// variant), 2 / 3 JEU up / down. Outputs carry _JER / _JEUup / _JEUdown.
void profileLikelihoodFit_PF_PbPb(int cls = 0, int tplIdx = 0, TString binning = "nominal", int nToysArg = 300){
  using namespace plf;
  gTplIdx = tplIdx;
  if(!setBinning(binning)){ printf("ERROR: binning is nominal, split, fine, fine70 or fine80\n"); return; }
  NP = NW + 3;
  const int nToysRun = nToysArg;
  const char *vTag[4] = {"", "_JER", "_JEUup", "_JEUdown"};
  const TString vt = TString(vTag[tplIdx]) + (binning == "nominal" ? "" : "_" + binning);
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL); initPlotStyle();
  const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *fD = TFile::Open(dataPathPbPb), *fF = TFile::Open(fakePtRelPathPF); PHFiles ph;
  if(!fD || !fF || !openPH(ph)){ printf("ERROR: inputs\n"); return; }
  TFile *fNom = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_PFJets_PbPb.root", base));
  TFile *fVar = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_PFJets_PbPb_gsAbs0p175fit5.root", base));
  const UnitDraws ud = makeDraws();
  printf("profile-likelihood purity fit, PF PbPb %s, windows 80-300 GeV, ptRel 0-5 GeV + muon-jet DeltaR 0-%.2f, PYTHIA+HYDJET templates %s\n", clsName[cls], dRFitMax, tplIdx == 0 ? "nominal" : vTag[tplIdx]);

  for(int w = 0; w < NW; w++){
    Win &X = W[w];
    const double pTc = 0.5*(wLo[w] + wHi[w]);
    // ptRel: data, fake shape, templates on the kappa grid
    Obs &P = X.pr;
    P.d = dataWin(fD, cls, wLo[w], wHi[w]); if(!P.d){ printf("ERROR: data\n"); return; }
    P.d->SetName(Form("dataPR_w%d", w));
    P.N = P.d->Integral(1, P.d->GetNbinsX()); P.nFit = prFitBins = P.d->GetNbinsX();
    if(activeFakeTpl){
      P.phi = TMath::Min(0.95, activeFakeTpl->Integral()/P.N);
      TH1D *fpos = (TH1D*) activeFakeTpl->Clone("fpos"); fpos->SetDirectory(nullptr);
      for(int i = 0; i <= fpos->GetNbinsX()+1; i++) if(fpos->GetBinContent(i) < 0.) fpos->SetBinContent(i, 0.);
      P.F = unitOn(fpos, P.d, 5.0, Form("fakePR_w%d", w)); delete fpos;
    }
    axisToySeedCommon = true;
    for(int k = 0; k < NK; k++){
      axisSigmaExtraPbPbPF = kGrid[k]*100./pTc;
      Tpl t = buildTemplatesPbPb(ph, cls, wLo[w], wHi[w], 1.0, tplIdx);
      if(k == 0){ X.fGSnat = t.fGSnat; X.cs = cShareOfLC(t); X.truthB = t.truthB; }
      P.bFC.push_back(unitOn(t.bFC, P.d, 5.0, Form("prbFC_w%d_k%d", w, k)));
      P.bGS.push_back(unitOn(t.bGS, P.d, 5.0, Form("prbGS_w%d_k%d", w, k)));
      P.c.push_back(unitOn(t.c, P.d, 5.0, Form("prc_w%d_k%d", w, k)));
      P.l.push_back(unitOn(t.l, P.d, 5.0, Form("prl_w%d_k%d", w, k)));
    }
    axisSigmaExtraPbPbPF = 0.; axisToySeedCommon = false;
    // DeltaR: data, fakes (normalised as dataWin), PYTHIA+HYDJET flavors smeared on the grid
    Obs &R = X.dr;
    TH1D *dd = dRCls(fD, "h_muJetDr_recoJetPt_C%d", cls, wLo[w], wHi[w], "ddr");
    if(!dd){ printf("ERROR: data DeltaR\n"); return; }
    R.d = (TH1D*) dd->Clone(Form("dataDR_w%d", w)); R.d->SetDirectory(nullptr);
    for(int i = 0; i <= R.d->GetNbinsX() + 1; i++) if(i == 0 || i > R.d->GetNbinsX() || R.d->GetBinCenter(i) >= dRTagMax){ R.d->SetBinContent(i, 0.); R.d->SetBinError(i, 0.); }
    R.N = R.d->Integral(1, R.d->FindBin(dRTagMax - 1e-6)); R.nFit = R.d->FindBin(dRFitMax - 1e-6);
    const double nTrigD = classEvents(fD, "h_vz_triggerOn", cls), nAllF = classEvents(fF, "h_vz", cls), nTrigF = classEvents(fF, "h_vz_triggerOn", cls);
    TH1D *fk = dRCls(fF, "h_injMuonDR_donorJetPt_inject_C%d", cls, wLo[w], wHi[w], "fk2"), *fk3 = dRCls(fF, "h_fastJetMuonDR_fastJetPt_PF_bkgSub_RC_C%d", cls, wLo[w], wHi[w], "fk3");
    fk->Scale(nTrigD/nAllF); fk3->Scale(nTrigD/nTrigF); fk->Add(fk3); delete fk3;
    for(int i = 0; i <= fk->GetNbinsX() + 1; i++) if(fk->GetBinContent(i) < 0.) fk->SetBinContent(i, 0.);
    R.phi = TMath::Min(0.95, fk->Integral(1, fk->FindBin(dRTagMax - 1e-6))/R.N);
    R.F = unitOn(fk, R.d, dRTagMax, Form("fakeDR_w%d", w)); delete fk;
    TH1D *mFC = dRMC(ph, {kDiJet, kBJet, kMuJet}, {"b"}, cls, wLo[w], wHi[w]), *mGS = dRMC(ph, {kDiJet, kBJet, kMuJet}, {"bGS"}, cls, wLo[w], wHi[w]);
    TH1D *mC = dRMC(ph, {kDiJet, kMuJet}, {"c"}, cls, wLo[w], wHi[w]), *mL = dRMC(ph, {kDiJet, kBJet, kMuJet}, {"u", "d", "s", "g"}, cls, wLo[w], wHi[w]);
    if(!mFC || !mGS || !mC || !mL){ printf("ERROR: PYTHIA+HYDJET DeltaR missing\n"); return; }
    for(int k = 0; k < NK; k++){
      const double sx = kGrid[k]*100./pTc;
      TH1D *a = smearDR(mFC, sx, ud, "sa"), *b = smearDR(mGS, sx, ud, "sb"), *c = smearDR(mC, sx, ud, "sc"), *l = smearDR(mL, sx, ud, "sl");
      R.bFC.push_back(unitOn(a, R.d, dRTagMax, Form("drbFC_w%d_k%d", w, k))); R.bGS.push_back(unitOn(b, R.d, dRTagMax, Form("drbGS_w%d_k%d", w, k)));
      R.c.push_back(unitOn(c, R.d, dRTagMax, Form("drc_w%d_k%d", w, k)));     R.l.push_back(unitOn(l, R.d, dRTagMax, Form("drl_w%d_k%d", w, k)));
      delete a; delete b; delete c; delete l;
    }
    delete mFC; delete mGS; delete mC; delete mL; delete dd;
    // stored purities for comparison
    TH1D *hn = fNom ? (TH1D*) fNom->Get(Form("h_bPurity_nominal_%s", clsTag[cls])) : nullptr, *hv = fVar ? (TH1D*) fVar->Get(Form("h_bPurity_nominal_%s", clsTag[cls])) : nullptr;
    if(hn) X.nomP[0] = hn->GetBinContent(hn->FindBin(pTc));
    if(hv) X.nomP[1] = hv->GetBinContent(hv->FindBin(pTc));
    printf("  %3.0f-%3.0f GeV  ptRel %6.0f jets (fake %.3f)  DeltaR %6.0f jets (fake %.3f)  natural g->bb %.3f  c share of light+c %.3f  MC truth b fraction %.3f\n",
           wLo[w], wHi[w], P.N, P.phi, R.N, R.phi, X.fGSnat, X.cs, X.truthB);
  }
  const int prAll = W[0].pr.d->GetNbinsX(), pr03 = W[0].pr.d->FindBin(3. - 1e-6);

  // ---- fits
  double st[NPMAX]; for(int w = 0; w < NW; w++) st[w] = 0.6; st[NW] = delta0; st[NW+1] = 0.; st[NW+2] = 0.;
  printf("\n");
  useDR = false; useBB = false; Result rRepro = fit(st, true, true, true); printResult("repro", rRepro);
  printf("         stored variant (per window, 0-5 GeV, +0.175):"); for(int w = 0; w < NW; w++) printf("  %.3f", W[w].nomP[1]); printf("\n");
  useBB = true;
  auto best = [&](bool dr){   // global minimum: start from kappa = 0 and from mid-range
    useDR = dr; double s1[NPMAX]; for(int k = 0; k < NP; k++) s1[k] = st[k]; s1[NW+1] = 0.008;
    Result a = fit(st, false, false, false), b = fit(s1, false, false, false);
    return (b.nll < a.nll - 1e-4) ? b : a;
  };
  Result rPR = best(false); profileIntervals(rPR, false, false, false); printResult("ptRel", rPR, true);
  Result rJ  = best(true);  profileIntervals(rJ,  false, false, false); printResult("joint", rJ, true);
  printf("         (Hesse)"); for(int w = 0; w < NW; w++) printf("  %.3f+-%.3f", rJ.pur[w], rJ.epur[w]); printf("\n");
  int ndP = 0, ndR = 0; double dvP = 0., dvR = 0.;
  for(int w = 0; w < NW; w++){ dvP += devObs(W[w].pr, prAll, W[w].fGSnat, W[w].cs, rJ.par[w], rJ.par, ndP); dvR += devObs(W[w].dr, W[w].dr.nFit, W[w].fGSnat, W[w].cs, rJ.par[w], rJ.par, ndR); }
  printf("goodness of fit, joint (deviance / bins - normalisations): ptRel %.1f / %d, DeltaR %.1f / %d  (%d free parameters)\n", dvP, ndP, dvR, ndR, NP);
  prFitBins = pr03; Result rJ03 = best(true); profileIntervals(rJ03, false, false, false); printResult("joint03", rJ03, true); prFitBins = prAll;

  // ---- kappa profiles
  const int NS = 21; double ks[NS], d2P[NS], d2J[NS];
  for(int j = 0; j < NS; j++){
    ks[j] = kappaMax*j/(NS - 1.);
    double s[NPMAX];
    useDR = false; for(int k = 0; k < NP; k++) s[k] = rPR.par[k]; s[NW+1] = ks[j]; d2P[j] = 2.*(fit(s, false, true, false).nll - rPR.nll);
    useDR = true;  for(int k = 0; k < NP; k++) s[k] = rJ.par[k];  s[NW+1] = ks[j]; d2J[j] = 2.*(fit(s, false, true, false).nll - rJ.nll);
  }
  printf("kappa profile -2 Delta lnL (ptRel only | joint):"); for(int j = 0; j < NS; j++) printf(" %.3f:%.1f|%.1f", ks[j], d2P[j], d2J[j]); printf("\n");

  // ---- toy closure of "joint"
  useDR = true;
  TRandom3 rnd(20261021);
  std::vector<double> pull[NWMAX], bias[NWMAX];
  auto toyFrom = [&](const Obs &O, int nFit, double fGSnat, double cs, double f, TH1D *&t, const char *nm){
    double muIn = 0.; std::vector<double> mu(nFit + 1), va(nFit + 1);
    for(int i = 1; i <= nFit; i++){ expect(O, fGSnat, cs, f, i, rJ.par, mu[i], va[i]); muIn += mu[i]; }
    const double nIn = O.d->Integral(1, nFit);
    delete t; t = (TH1D*) O.d->Clone(nm); t->SetDirectory(nullptr); t->Reset();
    for(int i = 1; i <= nFit; i++) t->SetBinContent(i, rnd.Poisson(mu[i]*nIn/muIn));
  };
  int nOK = 0;
  for(int it = 0; it < nToysRun; it++){
    for(int w = 0; w < NW; w++){ toyFrom(W[w].pr, prAll, W[w].fGSnat, W[w].cs, rJ.par[w], toyPR[w], Form("tpr%d", w)); toyFrom(W[w].dr, W[w].dr.nFit, W[w].fGSnat, W[w].cs, rJ.par[w], toyDR[w], Form("tdr%d", w)); }
    Result r = fit(rJ.par, false, false, false);
    if(r.status > 1) continue;   // Migrad failed
    nOK++;
    for(int w = 0; w < NW; w++){ bias[w].push_back(r.pur[w] - rJ.pur[w]); if(r.hesse == 0 && r.epur[w] > 0.) pull[w].push_back((r.pur[w] - rJ.pur[w])/r.epur[w]); }
  }
  for(int w = 0; w < NW; w++){ delete toyPR[w]; delete toyDR[w]; toyPR[w] = toyDR[w] = nullptr; }
  printf("toy closure of joint (%d/%d toys: Migrad converged; pulls from the %d with a positive-definite Hesse): window  mean bias (rel.)  RMS (rel.)  pull mean  pull width\n", nOK, nToysRun, (int) pull[0].size());
  double bm[NWMAX], br[NWMAX], pm[NWMAX], pw[NWMAX];
  for(int w = 0; w < NW; w++){
    double sb = 0., sp = 0., sp2 = 0.; for(double x : bias[w]) sb += x; for(double x : pull[w]){ sp += x; sp2 += x*x; }
    const int nb = TMath::Max(1, (int) bias[w].size()), np = TMath::Max(1, (int) pull[w].size());
    bm[w] = sb/nb; pm[w] = sp/np; pw[w] = sqrt(TMath::Max(0., sp2/np - pm[w]*pm[w])); br[w] = bm[w]/rJ.pur[w];
    double sb2 = 0.; for(double x : bias[w]) sb2 += (x - bm[w])*(x - bm[w]); const double rms = sqrt(sb2/nb);
    printf("  %3.0f-%3.0f  %+.4f (%+.1f%%)  %.4f (%.1f%%)  %+.2f  %.2f    profile interval half-width %.4f\n", wLo[w], wHi[w], bm[w], 100.*br[w], rms, 100.*rms/rJ.pur[w], pm[w], pw[w], 0.5*(rJ.hi[w] - rJ.lo[w]));
  }

  // ---- output file
  gSystem->mkdir(Form("%s/figures/bPurity/PFJets_PbPb/profileFit", base), true);
  TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/profileFit_PF_PbPb_%s%s.root", base, clsTag[cls], vt.Data()), "recreate");
  const char *cfgName[4] = {"repro", "ptRel", "joint", "joint03"}; Result *cfg[4] = {&rRepro, &rPR, &rJ, &rJ03};
  double e[NWMAX+1]; for(int w = 0; w < NW; w++) e[w] = wLo[w]; e[NW] = wHi[NW-1];
  for(int k = 0; k < 4; k++){
    TH1D *h = new TH1D(Form("h_bPurity_%s_%s", cfgName[k], clsTag[cls]), ";jet p_{T} [GeV];b purity (error: symmetrised profile interval)", NW, e);
    TH1D *hl = new TH1D(Form("h_bPurity_%s_lo_%s", cfgName[k], clsTag[cls]), ";jet p_{T} [GeV];lower edge, -2 Delta lnL = 1", NW, e);
    TH1D *hh = new TH1D(Form("h_bPurity_%s_hi_%s", cfgName[k], clsTag[cls]), ";jet p_{T} [GeV];upper edge, -2 Delta lnL = 1", NW, e);
    for(int w = 0; w < NW; w++){
      const double er = (k == 0) ? cfg[k]->epur[w] : 0.5*(cfg[k]->hi[w] - cfg[k]->lo[w]);
      h->SetBinContent(w+1, cfg[k]->pur[w]); h->SetBinError(w+1, er); hl->SetBinContent(w+1, cfg[k]->lo[w]); hh->SetBinContent(w+1, cfg[k]->hi[w]);
    }
    h->Write(); hl->Write(); hh->Write();
  }
  { TH1D *ht = new TH1D(Form("h_truthB_%s", clsTag[cls]), ";jet p_{T} [GeV];PYTHIA+HYDJET truth b fraction of tagged jets (DiJet, natural g->bb)", NW, e);
    for(int w = 0; w < NW; w++) ht->SetBinContent(w+1, W[w].truthB); ht->Write(); }
  TNamed info("info", Form("profile-likelihood b purity (profileLikelihoodFit_PF_PbPb.C), %s: windows 80-300 GeV fitted together, ptRel 0-5 GeV + muon-jet DeltaR 0-%.2f, Poisson likelihood, Barlow-Beeston lite; "
                           "nuisances g->bb shift delta ~ N(%.3f, %.3f) (absolute), c weight 1 + 0.2 theta_c (theta_c ~ N(0,1)), extra axis smearing kappa x 100/pT for every flavor (kappa in [0, %.3f], no prior); fake fractions fixed. "
                           "joint: delta %.3f +- %.3f, kappa %.4f +- %.4f, theta_c %.2f +- %.2f", clsName[cls], dRFitMax, delta0, sigmaDelta, kappaMax,
                           rJ.par[NW], rJ.err[NW], rJ.par[NW+1], rJ.err[NW+1], rJ.par[NW+2], rJ.err[NW+2]));
  info.Write(); fo->Close();

  // ---- figure 1: purity vs jet pT
  {
    TCanvas *cv = new TCanvas("cvP", "", 1300, 1000);
    GridPads g = makeGridPads(cv, 1, 1, 0.13, 0.03, 0.12, 0.08); g.at(0, 0)->cd();
    const double xF0 = TMath::Min(80., wLo[0] - 5.);
    TH1F *fr = gPad->DrawFrame(xF0, 0., 300., 1.55);
    g.styleFrame(fr, 0, 0); for(TAxis *a : {fr->GetXaxis(), fr->GetYaxis()}){ a->SetLabelFont(43); a->SetLabelSize(34); }
    auto graph = [&](const Result *r, const double *v, const char *hex, int mark, double size){
      TGraphAsymmErrors *gr = new TGraphAsymmErrors();
      for(int w = 0; w < NW; w++){ int n = gr->GetN(); gr->SetPoint(n, 0.5*(wLo[w] + wHi[w]), r ? r->pur[w] : v[w]);
        if(r) gr->SetPointError(n, 0., 0., r->pur[w] - r->lo[w], r->hi[w] - r->pur[w]); }
      int c = TColor::GetColor(hex); gr->SetMarkerColor(c); gr->SetLineColor(c); gr->SetMarkerStyle(mark); gr->SetMarkerSize(size); gr->SetLineWidth(4);
      gr->Draw("P same"); return gr;
    };
    double vNom[NWMAX], vVar[NWMAX]; for(int w = 0; w < NW; w++){ vNom[w] = W[w].nomP[0]; vVar[w] = W[w].nomP[1]; }
    auto *g0 = graph(nullptr, vNom, "#8C8C8C", markOpenSquare, 2.6);
    auto *g1 = graph(nullptr, vVar, okabeHex[1], markOpenDiamond, 3.0);
    auto *g2 = graph(&rPR, nullptr, okabeHex[5], markOpenCircle, 2.6);
    auto *g4 = graph(&rJ03, nullptr, okabeHex[3], markCross, 2.6);
    double vTr[NWMAX]; for(int w = 0; w < NW; w++) vTr[w] = W[w].truthB*(1. - W[w].pr.phi);
    auto *gT = graph(nullptr, vTr, okabeHex[7], markOpenCircle, 2.0); gT->SetLineStyle(2); gT->Draw("L same");
    auto *g3 = graph(&rJ, nullptr, hexData, markFilledCircle, 2.4);
    TLegend *lg = new TLegend(0.16, 0.48, 0.95, 0.80); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(29);
    lg->AddEntry(g3, "Profile likelihood, #it{p}_{T}^{rel} 0-5 GeV + #DeltaR(#mu, jet)", "pe");
    lg->AddEntry(g4, "Profile likelihood, #it{p}_{T}^{rel} 0-3 GeV + #DeltaR(#mu, jet)", "pe");
    lg->AddEntry(g2, "Profile likelihood, #it{p}_{T}^{rel} 0-5 GeV only", "pe");
    lg->AddEntry(g1, "Per-window fit, 0-5 GeV, g#rightarrowb#bar{b} share +0.175", "p");
    lg->AddEntry(g0, "Per-window fit, 0-3 GeV, natural g#rightarrowb#bar{b} share (nominal)", "p");
    lg->AddEntry(gT, "PYTHIA+HYDJET truth b fraction #times (1 #minus fake fraction)", "lp");
    lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(36); t.SetTextAlign(13);
    t.DrawLatex(0.17, 0.90, Form("PbPb %s, muon-tagged anti-#it{k}_{T} #it{R} = 0.4 PF jets", clsName[cls]));
    t.SetTextSize(30); t.DrawLatex(0.17, 0.845, "b purity = b jets / all muon-tagged jets; bars: #minus2#Delta ln #it{L} = 1");
    TLatex a; a.SetNDC(); a.SetTextFont(43); a.SetTextSize(40); a.SetTextAlign(21);
    a.DrawLatex(0.13 + 0.84/2., 0.02, "Jet #it{p}_{T} (GeV)"); a.SetTextAngle(90); a.DrawLatex(0.04, 0.12 + 0.80/2., "b purity");
    g.cmsLabel(cv, "Internal", "PbPb (5.02 TeV)", 1.0);
    savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/profileFit/purity_%s%s.pdf", base, clsTag[cls], vt.Data()));
  }
  // ---- figures 2, 3: data vs fitted model ("joint") per window, ptRel and DeltaR
  // pages of at most 7 windows
  for(int obs = 0; obs < 2; obs++) for(int w0 = 0; w0 < NW; w0 += 7){
    const int nCol = TMath::Min(7, NW - w0);
    TCanvas *cv = new TCanvas(Form("cvF%d_%d", obs, w0), "", 2000, 1000);
    GridPads g = makeGridPads(cv, nCol, 2, 0.075, 0.012, 0.12, 0.17);
    TH1D *lD = nullptr, *lB = nullptr, *lL = nullptr, *lF = nullptr;
    const double xMax = obs == 0 ? 5.0 : dRFitMax;
    for(int w = w0; w < w0 + nCol; w++){
      const int col = w - w0;
      const Win &X = W[w]; const Obs &O = obs == 0 ? X.pr : X.dr; const double *p = rJ.par;
      const int nF = obs == 0 ? prAll : O.nFit;
      TH1D *hB = (TH1D*) O.d->Clone(Form("mB%d_%d", obs, w)), *hL = (TH1D*) O.d->Clone(Form("mL%d_%d", obs, w)), *hF = (TH1D*) O.d->Clone(Form("mF%d_%d", obs, w));
      hB->Reset(); hL->Reset(); hF->Reset();
      const double s = TMath::Max(0., TMath::Min(1., X.fGSnat + p[NW])), m = 1. + cMultStep*p[NW+2], sc = X.cs*m/(1. - X.cs + X.cs*m);
      double muIn = 0.;
      for(int i = 1; i <= nF; i++){
        double bf, e, bg, cc, ll; morph(O.bFC, p[NW+1], i, bf, e); morph(O.bGS, p[NW+1], i, bg, e); morph(O.c, p[NW+1], i, cc, e); morph(O.l, p[NW+1], i, ll, e);
        hF->SetBinContent(i, O.N*O.phi*(O.F ? O.F->GetBinContent(i) : 0.));
        hL->SetBinContent(i, O.N*(1. - O.phi)*(1. - p[w])*((1. - sc)*ll + sc*cc));
        hB->SetBinContent(i, O.N*(1. - O.phi)*p[w]*((1. - s)*bf + s*bg));
        muIn += hF->GetBinContent(i) + hL->GetBinContent(i) + hB->GetBinContent(i);
      }
      const double nIn = O.d->Integral(1, nF);
      for(TH1D *h : {hB, hL, hF}){ h->Scale(nIn/muIn); for(int i = 1; i <= h->GetNbinsX(); i++){ if(i > nF) h->SetBinContent(i, 0.); else h->SetBinContent(i, h->GetBinContent(i)/O.d->GetBinWidth(i)); } }
      THStack *stk = new THStack(Form("st%d_%d", obs, w), "");
      int cF = TColor::GetColor("#8C8C8C"), cL = TColor::GetColor(hexMC), cBb = TColor::GetColor(okabeHex[1]);
      for(auto pr : std::vector<std::pair<TH1D*, int>>{{hF, cF}, {hL, cL}, {hB, cBb}}){ pr.first->SetFillColorAlpha(pr.second, 0.75); pr.first->SetLineColor(pr.second); pr.first->SetLineWidth(2); stk->Add(pr.first); }
      TH1D *tot = (TH1D*) hB->Clone(Form("tot%d_%d", obs, w)); tot->Add(hL); tot->Add(hF);
      TH1D *dd = (TH1D*) O.d->Clone(Form("dd%d_%d", obs, w)); dd->Scale(1., "width");
      for(int i = nF + 1; i <= dd->GetNbinsX(); i++){ dd->SetBinContent(i, -999.); dd->SetBinError(i, 0.); }
      double ymax = 0.; for(int i = 1; i <= nF; i++) ymax = TMath::Max(ymax, dd->GetBinContent(i) + dd->GetBinError(i));
      g.at(col, 0)->cd();
      TH1F *fr = gPad->DrawFrame(0., 0., xMax, 1.35*ymax); g.styleFrame(fr, col, 0);
      for(TAxis *a : {fr->GetXaxis(), fr->GetYaxis()}) a->SetLabelFont(43);
      fr->GetYaxis()->SetLabelSize(col == 0 ? 28 : 0); fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetMaxDigits(3);
      stk->Draw("hist same");
      styleH(dd, hexData, markFilledCircle, obs == 0 ? 2.0 : 1.3); dd->SetLineWidth(3); dd->Draw("E1 X0 same");
      gPad->RedrawAxis();
      TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(32); la.SetTextAlign(33);
      la.DrawLatex(1. - gPad->GetRightMargin() - 0.05, g.frameTop(0) - 0.05, Form("%.0f-%.0f GeV", wLo[w], wHi[w]));
      la.SetTextSize(28); la.DrawLatex(1. - gPad->GetRightMargin() - 0.05, g.frameTop(0) - 0.16, Form("purity %.2f^{%+.2f}_{%+.2f}", rJ.pur[w], rJ.hi[w] - rJ.pur[w], rJ.lo[w] - rJ.pur[w]));
      if(col == 0){ lD = dd; lB = hB; lL = hL; lF = hF; }
      g.at(col, 1)->cd();
      TH1F *fb = gPad->DrawFrame(0., 0.5, xMax, 1.5); g.styleFrame(fb, col, 1);
      for(TAxis *a : {fb->GetXaxis(), fb->GetYaxis()}){ a->SetLabelFont(43); a->SetLabelSize(28); }
      if(col > 0) fb->GetYaxis()->SetLabelSize(0);
      TLine *one = new TLine(0., 1., xMax, 1.); one->SetLineStyle(3); one->SetLineWidth(3); one->SetLineColor(kGray+1); one->Draw();
      TH1D *r = (TH1D*) O.d->Clone(Form("rr%d_%d", obs, w)); r->Scale(1., "width"); r->Divide(tot);
      for(int i = nF + 1; i <= r->GetNbinsX(); i++){ r->SetBinContent(i, -999.); r->SetBinError(i, 0.); }
      styleH(r, hexData, markFilledCircle, obs == 0 ? 2.0 : 1.3); r->SetLineWidth(3); r->Draw("E1 X0 same");
    }
    cv->cd();
    TLegend *lg = new TLegend(0.075, 0.855, 0.60, 0.945); lg->SetNColumns(2); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(32);
    lg->AddEntry(lD, "PbPb data", "pe"); lg->AddEntry(lB, "b", "f"); lg->AddEntry(lL, "light + c", "f"); lg->AddEntry(lF, "fake #mu-jet pairs", "f"); lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(30); t.SetTextAlign(31);
    t.DrawLatex(0.988, 0.925, Form("PbPb %s, joint #it{p}_{T}^{rel} + #DeltaR fit%s", clsName[cls], tplIdx == 1 ? ", MC jets JER-smeared" : ""));
    t.DrawLatex(0.988, 0.890, Form("g#rightarrowb#bar{b} shift %+.3f, c weight %.2f", rJ.par[NW], 1. + cMultStep*rJ.par[NW+2]));
    t.DrawLatex(0.988, 0.855, Form("extra axis smearing #kappa = %.4f", rJ.par[NW+1]));
    TLatex a; a.SetNDC(); a.SetTextFont(43); a.SetTextSize(40); a.SetTextAlign(21);
    a.DrawLatex(0.075 + (1. - 0.075 - 0.012)/2., 0.015, obs == 0 ? "Muon #it{p}_{T}^{rel} (GeV)" : "#DeltaR(muon, jet axis)");
    a.SetTextAngle(90); const double ih = (1. - 0.12 - 0.17)/2.;
    a.DrawLatex(0.022, 1. - 0.17 - 0.5*ih, obs == 0 ? "Muon-tagged jets / GeV" : "Muon-tagged jets / unit #DeltaR"); a.DrawLatex(0.022, 0.12 + 0.5*ih, "Data / fit");
    GridPads gh = g; gh.tm = 0.06; gh.cmsLabel(cv, "Internal", "PbPb (5.02 TeV)", 1.05);
    savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/profileFit/fits_%s_%s%s%s.pdf", base, obs == 0 ? "ptRel" : "dR", clsTag[cls], vt.Data(), NW > 7 ? Form("_page%d", w0/7 + 1) : ""));
  }
  // ---- figure 4: kappa profiles and toy closure
  {
    TCanvas *cv = new TCanvas("cvK", "", 1800, 800);
    GridPads g = makeGridPads(cv, 2, 1, 0.08, 0.02, 0.15, 0.10);
    g.at(0, 0)->cd(); gPad->SetRightMargin(0.04);
    TH1F *fr = gPad->DrawFrame(0., 0., 1000.*kappaMax, 30.); for(TAxis *a : {fr->GetXaxis(), fr->GetYaxis()}){ a->SetLabelFont(43); a->SetLabelSize(30); a->SetNdivisions(505); }
    double k3[NS]; for(int j = 0; j < NS; j++) k3[j] = 1000.*ks[j];
    TGraph *gP = new TGraph(NS, k3, d2P), *gJ = new TGraph(NS, k3, d2J);
    gP->SetLineWidth(5); gP->SetLineStyle(7); gP->SetLineColor(TColor::GetColor(okabeHex[5])); gP->Draw("L same");
    gJ->SetLineWidth(5); gJ->SetLineColor(TColor::GetColor(hexData)); gJ->Draw("L same");
    TLine *l1 = new TLine(0., 1., 1000.*kappaMax, 1.); l1->SetLineStyle(3); l1->SetLineWidth(3); l1->SetLineColor(kGray+1); l1->Draw();
    TLegend *lk = new TLegend(g.frameLeft(0) + 0.04, 0.62, 0.95, 0.80); lk->SetBorderSize(0); lk->SetFillStyle(0); lk->SetTextFont(43); lk->SetTextSize(28);
    lk->AddEntry(gJ, Form("#it{p}_{T}^{rel} + #DeltaR: #kappa = (%.1f #pm %.1f) #times 10^{-3}", 1000.*rJ.par[NW+1], 1000.*rJ.err[NW+1]), "l");
    lk->AddEntry(gP, Form("#it{p}_{T}^{rel} only: #kappa = (%.1f #pm %.1f) #times 10^{-3}", 1000.*rPR.par[NW+1], 1000.*rPR.err[NW+1]), "l"); lk->Draw();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(28); t.SetTextAlign(13);
    t.DrawLatex(g.frameLeft(0) + 0.05, 0.86, "extra axis smearing #sigma_{x} = #kappa #times 100 GeV / #it{p}_{T}^{jet}");
    TLatex a; a.SetNDC(); a.SetTextFont(43); a.SetTextSize(36); a.SetTextAlign(21);
    a.DrawLatex(0.30, 0.03, "#kappa #times 10^{3}"); a.SetTextAngle(90); a.DrawLatex(0.035, 0.15 + 0.75/2., "#minus2#Delta ln #it{L}");
    g.at(1, 0)->cd(); gPad->SetLeftMargin(0.12);
    TH1F *f2 = gPad->DrawFrame(70., -1.5, 310., 3.0); for(TAxis *ax : {f2->GetXaxis(), f2->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(30); }
    TGraphErrors *gm = new TGraphErrors(), *gb = new TGraphErrors();
    for(int w = 0; w < NW; w++){ double x = 0.5*(wLo[w] + wHi[w]); gm->SetPoint(w, x, pm[w]); gm->SetPointError(w, 0., pw[w]); gb->SetPoint(w, x, 10.*br[w]); }
    gm->SetMarkerStyle(markFilledCircle); gm->SetMarkerSize(2.4); gm->SetLineWidth(4); gm->SetMarkerColor(TColor::GetColor(hexData)); gm->SetLineColor(TColor::GetColor(hexData)); gm->Draw("P same");
    gb->SetMarkerStyle(markOpenDiamond); gb->SetMarkerSize(3.0); gb->SetMarkerColor(TColor::GetColor(okabeHex[6])); gb->Draw("P same");
    TLine *l0 = new TLine(70., 0., 310., 0.); l0->SetLineStyle(3); l0->SetLineWidth(3); l0->SetLineColor(kGray+1); l0->Draw();
    TLegend *lg = new TLegend(0.14, 0.74, 0.95, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(28);
    lg->AddEntry(gm, Form("purity pull (Hesse): mean, bar = width (%d toys)", (int) pull[0].size()), "pe"); lg->AddEntry(gb, "relative purity bias #times 10", "p"); lg->Draw();
    TLatex a2; a2.SetNDC(); a2.SetTextFont(43); a2.SetTextSize(36); a2.SetTextAlign(21); a2.DrawLatex(0.75, 0.03, "Jet #it{p}_{T} (GeV)");
    g.cmsLabel(cv, "Internal", Form("PbPb %s (5.02 TeV)", clsName[cls]), 1.2);
    savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/profileFit/kappaScan_toys_%s%s.pdf", base, clsTag[cls], vt.Data()));
  }
}
