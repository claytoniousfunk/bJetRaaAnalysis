// pp CALO-jet b-purity template fits: inputs and template construction. The
// fit, windows and helpers are in caloJetBPurityFitCore.h. Used by
//   src/plots/bPurity/plotBPurity_caloJets_pp.C        (fit figures)
//   src/systematics/systematics_bGS_caloJets_pp.C      (bGS-share systematic)
// so both see exactly the same templates and fit.
//
// Calo data with calo templates only -- never mix with PF.
#pragma once
#include "caloJetBPurityFitCore.h"
#include "TRandom3.h"

// Inputs follow the jet collection (jetCollectionInputs.h, setJetCollection):
// dataPath = ppDataPath, mcPath = ppMCPath (calo: the axis-smear scan, so
// nominal, smeared and JEU/JER templates come from one sample), ppRespFiles.
const char *dataPath = ppDataPath;
const char *mcPath = ppMCPath;
const char *hName = "h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn";

// Jet-axis smearing of the templates, sigma in eta and in phi. PYTHIA's calo
// jet axis is sharper than the data's: sigma from the muon-jet DeltaR shape,
// PYTHIA b and light+c mixed at the data-fitted purity, summed over 80-500 GeV
// (plotAxisSmearTune_caloJets_pp.C, 2026-10-05: 0.0062 +- 0.0007; per window
// ~0.009 at 80-120 GeV, 0.003-0.006 above). The 2025 PF-jet value was 0.005.
// -1 turns it off. caloMatchedPF: -1, no smeared-template scan exists.
const double axisSigmaNominalCalo = 0.0062;
// PFJets: tuned 2026-10-07 the same way on the plain-PF pp data (muon-jet DeltR
// shape, 80-300 GeV, MC flavors mixed at the fitted purity): summed chi2 minimum
// between 0.005 and 0.0075, parabola 0.0062. No smeared-template scan exists for
// PF, so the templates are smeared with the toy below (axisSmearToy).
// Nominal 0.0062, the DeltaR-tune optimum (user, 2026-10-07; 0.010 was tried and
// over-smeared: peripheral (b/incl) PbPb/pp ~1.3, pp b fraction 3.3-3.8%).
// 2026-10-09 (user): 0.010 tried with the fixed 3 GeV upper fit edge (pp purity
// -11% to -31%, fit chi2 worse above 120 GeV, peripheral b R_Z rising to 1.1).
// Then (user, 2026-10-09) PER WINDOW from the DeltaR tune, below: the nominal
// sigma for PFJets is axisSigmaPPPFFor(lo, hi), applied wherever buildTemplates()
// gets axisSigmaNominal (its default). 0.0062 stays the label of "nominal".
const double axisSigmaNominalPF = 0.0062;
double axisSigmaNominal = axisSigmaNominalCalo;
// Per-window PF sigma: tuneAxisSmear_dR_PF_pp.C (2026-10-09), muon-jet DeltaR
// shape, data vs PYTHIA b and light+c mixed at the purity fitted at each sigma,
// parabola minimum (fit errors 0.0002-0.0009, before scaling by chi2/ndf ~ 2-8).
// Below 80 GeV the 80-100 value, above 300 the 200-300 value.
bool axisSigmaPerWindow = false;   // set by the collection hook: PFJets only
const int axSigPPNWin = 5;
const double axSigPPEdges[axSigPPNWin + 1] = {80, 100, 120, 150, 200, 300};
const double axSigPP[axSigPPNWin] = {0.0059, 0.0077, 0.0057, 0.0034, 0.0025};
inline double axisSigmaPPPFFor(double lo, double hi)
{
  const double m = 0.5*(lo + hi);
  for(int i = 0; i < axSigPPNWin; i++) if(m < axSigPPEdges[i+1]) return axSigPP[i];
  return axSigPP[axSigPPNWin - 1];
}

static const bool ppCollHookRegistered = (jetCollHooks().push_back([]{
  dataPath = ppDataPath; mcPath = ppMCPath;
  axisSigmaNominal = jetColl == kCaloJets ? axisSigmaNominalCalo : jetColl == kPFJets ? axisSigmaNominalPF : -1.;
  axisSigmaPerWindow = jetColl == kPFJets;
}), true);

// The pp SingleMuon calo data has NO jets below 70 GeV: that forest stores
// calo jets only above ~35 GeV raw (MinBias: ~20), which the calo JEC maps to
// ~65-70 GeV at |eta| < 1.6. 50-60 and 60-70 therefore cannot be fitted from
// this data (see fittable()), and 70-80 sits on the threshold turn-on.

// One flavor's ptRel in [lo, hi] from the axis-smeared templates at sigma,
// linear in sigma between the grid points of the scan. The grid points are
// the same jets with the same unit offsets, so the counts are interpolated
// directly and the flavor fractions stay those of the sample.
TH1D* projWinAxisSmear(const char *fl, double lo, double hi, double sigma)
{
  sigma = TMath::Min(TMath::Max(sigma, axisSmearSigmaPP[0]), axisSmearSigmaPP[NAxisSmearPP-1]);
  int k = 0; while(k < NAxisSmearPP-2 && sigma > axisSmearSigmaPP[k+1]) k++;
  double fr = (sigma - axisSmearSigmaPP[k])/(axisSmearSigmaPP[k+1] - axisSmearSigmaPP[k]);
  TH1D *a = projWin(ppSmearFile(), Form("%s_%sJets_axisSmear%d", hName, fl, k), lo, hi);
  TH1D *b = projWin(ppSmearFile(), Form("%s_%sJets_axisSmear%d", hName, fl, k+1), lo, hi);
  a->Scale(1. - fr); a->Add(b, fr); delete b;
  return a;
}

// One flavor's template: jet-pT variant tplIdx with the axis smeared by
// axisSigma (< 0: unsmeared). The scan smears the axis at nominal jet pT only,
// so a JEU/JER variant gets the smearing as the per-bin shift it makes at
// nominal pT, T_k + (smeared - T0); variant minus nominal then measures the
// jet-pT variation alone, as without smearing.
// Toy jet-axis smearing for collections without a smeared-template scan (PFJets).
// For a muon at small angle ptRel ~ pT_mu x DeltaR, so each toy draws ptRel from
// the template and pT_mu from the same flavor's muon-pT template in the window
// (h_mupt_recoJetPt_..., redrawn while DeltaR = ptRel/pT_mu > 0.4), sets
// DeltaR = ptRel/pT_mu at a random azimuth, shifts the axis by Gaussian
// (sigma, sigma) in (eta, phi), drops muons that leave the 0.4 cone, and fills
// pT_mu x DeltaR'. Validated 2026-10-07 on the 2025 PF pair (unsmeared vs the
// sigma = 0.005 axisSmear scan): <ptRel> shifts reproduced to 0.005 GeV for b
// and light in 80-200 GeV. Fixed seed per flavor / window / variant / sigma, so
// every macro rebuilds the same nominal templates. Each bin keeps the
// relative statistical error of the unsmeared template (the toy itself is
// high-statistics; the MC statistics are the template's).
TH1D* axisSmearToy(TFile *fM, const char *fl, double lo, double hi, int tplIdx, double sigma)
{
  TH1D *pr = projWin(fM, Form("%s_%sJets_T%d", hName, fl, tplIdx), lo, hi);
  TString mn = TString(hName).ReplaceAll("h_muptrel_", "h_mupt_");
  TH1D *mp = projWin(fM, Form("%s_%sJets_T%d", mn.Data(), fl, tplIdx), lo, hi);
  if(!pr || !mp || pr->Integral() <= 0. || mp->Integral() <= 0.){ delete mp; return pr; }
  // same seed as before the toy moved to the core header (lo, variant, sigma, flavor)
  unsigned seed = 1000003u*(unsigned)(lo + 0.5) + 10007u*(unsigned)tplIdx + 101u*(unsigned)(1e5*sigma + 0.5);
  for(const char *c = fl; *c; c++) seed = seed*31u + (unsigned)*c;
  TH1D *o = axisSmearToyHist(pr, mp, sigma, seed);
  delete pr; delete mp;
  return o;
}

TH1D* projTpl(TFile *fM, const char *fl, double lo, double hi, int tplIdx, double axisSigma)
{
  if(axisSigma < 0.) return projWin(fM, Form("%s_%sJets_T%d", hName, fl, tplIdx), lo, hi);
  if(jetColl == kPFJets) return axisSmearToy(fM, fl, lo, hi, tplIdx, axisSigma);
  TH1D *s = projWinAxisSmear(fl, lo, hi, axisSigma);
  if(tplIdx == 0) return s;
  TH1D *v = projWin(fM, Form("%s_%sJets_T%d", hName, fl, tplIdx), lo, hi);
  TH1D *n = projWin(ppSmearFile(), Form("%s_%sJets_T0", hName, fl), lo, hi);
  v->Add(s); v->Add(n, -1.); delete s; delete n;
  for(int i = 0; i <= v->GetNbinsX()+1; i++) if(v->GetBinContent(i) < 0.) v->SetBinContent(i, 0.);
  return v;
}

// cMult scales the c weight inside the light+c template relative to its MC
// truth, as c_multiplier does in templateFitter() (1.0 = MC truth).
// tplIdx picks the MC jet-pT variant the templates are binned in
// (templateIndexNames: 0 nominal, 1 JER smear, 2 JEU up, 3 JEU down).
// axisSigma: jet-axis smearing (default axisSigmaNominal; < 0 unsmeared).
// fM must be mcPath (ppSmearFile) whenever axisSigma >= 0 and tplIdx != 0.
Tpl buildTemplates(TFile *fM, double lo, double hi, double cMult = 1.0, int tplIdx = 0,
                   double axisSigma = axisSigmaNominal)
{
  if(axisSigmaPerWindow && axisSigma == axisSigmaNominal) axisSigma = axisSigmaPPPFFor(lo, hi);
  auto T = [&](const char *fl){ return projTpl(fM, fl, lo, hi, tplIdx, axisSigma); };
  TH1D *b = T("b"), *g = T("bGS"), *c = T("c"), *l = T("u");
  l->Add(T("d")); l->Add(T("s")); l->Add(T("g"));

  Tpl t;
  const int iHi = b->FindBin(fitHi - 1e-6);   // the fit domain (nominal 0-5 GeV: bins 1-50 of the 0.1 GeV scan axis)
  double nb = b->Integral(1,iHi), ng = g->Integral(1,iHi), nc = c->Integral(1,iHi), nl = l->Integral(1,iHi);
  t.truthB = (nb + ng)/(nb + ng + nc + nl);
  t.fGSnat = ng/(nb + ng);

  // c folded into light at cMult x its MC-truth weight relative to light
  TH1D *lc = range05(l, Form("lc%d", uidP++)); lc->Scale(nl/lc->Integral());
  TH1D *cc = range05(c, Form("cc%d", uidP++)); cc->Scale(cMult*nc/cc->Integral());
  lc->Add(cc);

  t.c = range05(c, Form("c%d", uidP++)); t.c->Scale(1./t.c->Integral());
  t.l = range05(l, Form("l%d", uidP++)); t.l->Scale(1./t.l->Integral());
  t.bFC = range05(b, Form("bfc%d", uidP++));
  t.bGS = range05(g, Form("bgs%d", uidP++));
  t.lc  = lc;
  t.bFC->Scale(1./t.bFC->Integral()); t.bGS->Scale(1./t.bGS->Integral()); t.lc->Scale(1./t.lc->Integral());
  return t;
}

