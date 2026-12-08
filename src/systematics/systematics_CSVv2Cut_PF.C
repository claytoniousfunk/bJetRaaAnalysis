// b-purity systematics of the CSVv2-cut ptRel fit, PF pp and the four PbPb classes (2026-10-28, user:
// "csvv2 (loose) + ptrel fit = the nominal b-purity method, csvv2 (medium) + ptrel = an alternative for
// systematic variation"). Before this the chain's CSVv2 purity files (makeCSVv2PurityFile_*.C) BORROWED
// the relative sources of the ptRel-only fit of all jets; here each source is re-derived with the CSVv2 fit
// itself, the purity of all muon-tagged jets P = P_tag f_pass / eps_b(MC)
// (fitPtRelCSVv2Cut_pp_PF.C / fitPtRelCSVv2Cut_PF_PbPb.C, included; same data, templates, likelihood).
//
// Sources, per system and window 80-300 GeV, max |P_var / P_nom - 1| over the variations:
//   bGS           g->bb share of the b template = natural x 1.175 x (1 -+ 0.2), i.e. x 0.94 and x 1.41 (nominal natural x 1.175,
//                 RELATIVE, after the CMS b-jet shapes paper PLB 844 (2023) 137849, whose +-20% variation this is; 2026-11-09, user.
//                 2026-11-02 to 2026-11-09: natural + 0.175 absolute, varied + 0.15 / + 0.20)
//   cMult         c yield in the templates x 0.8, 0.9, 1.1, 1.2           (moves the c share of the
//                 non-b tagged jets and nothing else)
//   (no light-yield source since 2026-11-02, user: the light yield x 0.5, 1.5 variation was removed)
//   fitRangeHigh  upper fit edge 5 -> 4.5 GeV (the nominal convention -/+ 0.5, capped at 5); the edge drops by at least
//                 0.5 GeV: 4.4 GeV at the nominal 0.2 GeV bins (since 2026-11-12), 4.5 at 0.5 GeV
//                 (a fit range shorter than 0-5 GeV drops the edge by 10% of the range instead: 0-2 GeV -> 1.8 GeV)
//   (no axis-smearing source: no template is smeared since 2026-11-02, user)
//   tplStat       MC statistics of eps_b (binomial with the effective entries) in quadrature with the
//                 template part of the fit error is NOT added: Barlow-Beeston lite puts the template
//                 statistics into the fit (statistical) error already
//   JEU, JER      DERIVED with this fit since 2026-11-01 (user; borrowed from the ptRel-only files before, those
//                 values are still printed as "old"). The CSVv2 maps have no shifted copies, so every template bin
//                 is scaled by T_var / T_0 per flavor and 0.5 GeV ptRel bin of the ptRel x jet pT maps of the SAME
//                 scan (T1 JER smeared, T2 / T3 JEU up / down; the same events, so the ratio carries the migration
//                 into the window, yields included), and the fit is redone. JEU = max(|up|, |down|), JER = |dev.|.
//                 Assumes the migration does not depend on the CSVv2 category: eps_b stays at its nominal value
//                 (it is flat in jet pT: 0.89 at the loose cut over 80-200 GeV)
//   fakeMuJet     PbPb only (2026-11-09, user): the nominal fit subtracts the uncorrelated muon-jet pairs per event
//                 (applyFakeSub, fitPtRelCSVv2Cut_PF_PbPb.C); the source is |P without / P with - 1|. pp: 0
// Total = quadrature. Also written (2026-10-28, user): signed h_varRel_<src>_<k> of bGS / cMult, which
// bJetsPerZSys_PF_PbPb.C propagates CORRELATED between pp and PbPb, and h_sysRel_uncorr = the other five (six with fakeMuJet) in
// quadrature, propagated uncorrelated. NOT a source here: the data / MC b-tag efficiency scale factor. The working-point
// variation (medium vs loose) is propagated at the chain level, bJetsPerZSys_PF_PbPb.C altWPChainTag.
//
// Outputs (the chain's purity files for BJET_PURITY_VARIANT=csvV2_<wp>; were written by the makers):
//   rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2<wp>.root   h_bPurity_nominal, h_sysRel_<src>, h_sysRel_total, h_sysAbs_total, h_bPurity_sysAbs
//   rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2<wp>.root       the same with _C1.._C4
//   chain bins 50-80 and 300-500 (unfolding buffers, no CSVv2 fit): purity = nominal x the edge-window
//   ratio as before, every relative source = the edge window's
//   figures/systematics/bPurity/CSVv2/bPuritySys_CSVv2_<wp>.pdf (per source, pp + classes)
// Usage, from src/systematics/:  root -l -b -q 'systematics_CSVv2Cut_PF.C(0.54)'   (then 0.84)
#include "../plots/bPurity/fitPtRelCSVv2Cut_PF_PbPb.C"

namespace csys {
using namespace p2d; using namespace pcut; using namespace pbc;
const int NSY = 5;                                  // pp, C1..C4
const char *syTag[NSY] = {"pp", "C1", "C2", "C3", "C4"}, *syName[NSY] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};
const int NSRC = 7;
const char *srcKey[NSRC] = {"bGS", "cMult", "fitRangeHigh", "tplStat", "JEU", "JER", "fakeMuJet"};
const char *srcLab[NSRC] = {"g#rightarrowb#bar{b} share", "c fraction", "fit range (upper edge)", "#varepsilon_{b} MC stat.", "JES", "JER", "uncorrelated #mu-jet pairs"};
TFile *fDpp = nullptr, *fMpp = nullptr, *fDAA = nullptr;
void scaleFl(Win &X, int F, double m){
  X.t[F].tot = 0.;
  for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ X.t[F].n[k][j] *= m; X.t[F].e2[k][j] *= m*m; X.t[F].tot += X.t[F].n[k][j]; }
  X.truthB = X.t[0].tot/(X.t[0].tot + X.t[1].tot + X.t[2].tot); X.rc = X.t[1].tot/(X.t[1].tot + X.t[2].tot);
}
bool build(int sy, int w, Win &X){
  if(sy == 0){ if(!buildWindows(fDpp, fMpp)) return false; X = W[w]; return true; }
  double nEffB = 0.; return buildCls(fDAA, sy - 1, w, X, nEffB);
}
struct Pc { double p = 0., e = 0., eps = 0., epsRel = 0.; };
Pc pcorr(Win X){
  Win P = passWin(X);
  Result r = fitWin(models[0], P, P.d);
  Pc o; o.eps = X.t[0].eps[1];
  o.p = r.pur*(P.nData/X.nData)/o.eps; o.e = r.epur*(P.nData/X.nData)/o.eps;
  double nt = 0., et = 0., nu = 0., eu = 0.;
  for(int j = 0; j < nPR; j++){ nt += X.t[0].n[1][j]; et += X.t[0].e2[1][j]; nu += X.t[0].n[0][j]; eu += X.t[0].e2[0][j]; }
  const double e = nt/(nt + nu);
  o.epsRel = sqrt((1. - e)*(1. - e)*et + e*e*eu)/(nt + nu)/e;
  return o;
}
// T_var / T_0 of flavor F per 0.5 GeV ptRel bin, in the jet-pT window: pp the PYTHIA map; PbPb the samples and yields
// of buildCls (shapes weighted by effective entries, flavor groups at their DiJet yields)
bool slot(TFile *f, TString nm, double lo, double hi, double *a, double *e2){
  TH2 *h = nullptr; f->GetObject(nm, h);
  if(!h){ printf("ERROR: missing %s\n", nm.Data()); return false; }
  const int y1 = h->GetYaxis()->FindBin(lo + 1e-6), y2 = h->GetYaxis()->FindBin(hi - 1e-6);
  for(int ix = 1; ix <= h->GetNbinsX(); ix++){
    const double x = h->GetXaxis()->GetBinCenter(ix); if(x >= 5.) continue;
    const int j = (int)(x/ptRelBW);
    for(int iy = y1; iy <= y2; iy++){ a[j] += h->GetBinContent(ix, iy); if(e2) e2[j] += pow(h->GetBinError(ix, iy), 2); }
  }
  return true;
}
bool tRatio(int sy, int w, int F, int T, double *R){
  double v[NPR] = {}, u[NPR] = {};
  if(sy == 0){
    for(const char *fl : flMembers[F]){
      if(!slot(fMpp, Form("%s_%s_T%d", h2, fl, T), wLo[w], wHi[w], v, nullptr)) return false;
      if(!slot(fMpp, Form("%s_%s_T0", h2, fl), wLo[w], wHi[w], u, nullptr)) return false;
    }
  } else {
    const int c = sy - 1;
    const std::vector<int> grp = F == 0 ? std::vector<int>{0, 1} : F == 1 ? std::vector<int>{2} : std::vector<int>{3};
    for(int G : grp){
      double yG = 0.;   // DiJet yield of the group
      for(int s : gSamples[G]){
        double n0[NPR] = {}, nE[NPR] = {};
        for(const char *fl : gMembers[G]) for(int i = slc[c][0]; i <= slc[c][1]; i++) if(!slot(fS[s], Form("%s_%s_C%dT0", h2, fl, i), wLo[w], wHi[w], n0, nE)) return false;
        if(s == 0) for(int j = 0; j < nPR; j++) yG += n0[j];
      }
      double ws = 0.; double mv[NPR] = {}, mu[NPR] = {};
      for(int s : gSamples[G]){
        double n0[NPR] = {}, nE[NPR] = {}, nv[NPR] = {};
        for(const char *fl : gMembers[G]) for(int i = slc[c][0]; i <= slc[c][1]; i++){
          if(!slot(fS[s], Form("%s_%s_C%dT0", h2, fl, i), wLo[w], wHi[w], n0, nE)) return false;
          if(!slot(fS[s], Form("%s_%s_C%dT%d", h2, fl, i, T), wLo[w], wHi[w], nv, nullptr)) return false;
        }
        double tt = 0., ee = 0.; for(int j = 0; j < nPR; j++){ tt += n0[j]; ee += nE[j]; }
        if(tt <= 0. || ee <= 0.) continue;
        const double ne = tt*tt/ee; ws += ne;
        for(int j = 0; j < nPR; j++){ mv[j] += ne*nv[j]/tt; mu[j] += ne*n0[j]/tt; }
      }
      if(ws > 0.) for(int j = 0; j < nPR; j++){ v[j] += yG*mv[j]/ws; u[j] += yG*mu[j]/ws; }
    }
  }
  for(int j = 0; j < nPR; j++) R[j] = u[j] > 0. ? v[j]/u[j] : 1.;
  return true;
}
// P with the templates at T_var: eps_b stays nominal (scaleFl leaves eps alone too)
bool shifted(int sy, int w, const Win &X, int T, double &p){
  Win Y = X;
  for(int F = 0; F < NF; F++){
    double R[NPR]; if(!tRatio(sy, w, F, T, R)) return false;
    Y.t[F].tot = 0.;
    for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ Y.t[F].n[k][j] *= R[j]; Y.t[F].e2[k][j] *= R[j]*R[j]; Y.t[F].tot += Y.t[F].n[k][j]; }
  }
  Y.truthB = Y.t[0].tot/(Y.t[0].tot + Y.t[1].tot + Y.t[2].tot); Y.rc = Y.t[1].tot/(Y.t[1].tot + Y.t[2].tot);
  p = pcorr(Y).p;
  return true;
}
} // namespace csys

// outTag (2026-11-12): appended to the output purity files and the figure after fitEngineTag(); empty with fitMax != 5
// gives "_fit<fitMax>", so a shorter fit range never overwrites the 0-5 GeV files (chain: BJET_PURITY_VARIANT=csvV2_<wp>_fit2)
void systematics_CSVv2Cut_PF(double wp = 0.54, double fitMax = 5.0, TString outTag = ""){
  using namespace csys;
  if(outTag == "" && fabs(fitMax - 5.) > 1e-6) outTag = Form("_fit%g", fitMax);
  const char *wpN = wp < 0.6 ? "loose" : wp < 0.88 ? "medium" : wp < 0.93 ? "shapes" : "tight";
  setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  fDpp = TFile::Open(Form("%s/%s", repo, dataName)); fMpp = TFile::Open(Form("%s/%s", repo, mcName)); fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  TFile *fNpp = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_total_PFJets_pp.root", repo)), *fNAA = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_PFJets_PbPb.root", repo));
  if(!fDpp || !fMpp || !fDAA || !fS[0] || !fS[1] || !fS[2] || !fNpp || !fNAA){ printf("ERROR: inputs\n"); return; }
  const int nNom = (int)(fitMax/ptRelBW + 0.5);
  // fitRangeHigh edge drop: 0.5 GeV for the 0-5 GeV fit; 10% of the range for a shorter one (2026-11-12, user: 0-2 GeV -> 1.8)
  const double edgeDrop = fitMax > 5. - 1e-6 ? 0.5 : 0.1*fitMax;

  double P[NSY][NW], E[NSY][NW], S[NSY][NSRC][NW] = {};
  double V[NSY][3][4][NW] = {};   // signed P_var / P_nom - 1 of the pp-PbPb correlated sources (bGS, cMult) per variation
  for(int sy = 0; sy < NSY; sy++){
    printf("\n==== %s, CSVv2 > %.2f (%s), fit 0-%.1f GeV: relative systematic (%%) of P = P_tag f_pass / eps_b\n", syName[sy], wp, wpN, fitMax);
    printf("  window    P_nom         "); for(int s = 0; s < NSRC; s++) printf(" %12s", srcKey[s]); printf("  total\n");
    for(int w = 0; w < NW; w++){
      auto dev = [&](double v){ return fabs(v/P[sy][w] - 1.); };
      nFit = nNom; gsMult = 1.175;
      Win X; if(!build(sy, w, X)) return;
      Pc n = pcorr(X); P[sy][w] = n.p; E[sy][w] = n.e;
      { int k = 0; for(double g : {0.94, 1.41}){ gsMult = g; Win Y; if(!build(sy, w, Y)) return; const double p = pcorr(Y).p; V[sy][0][k++][w] = p/P[sy][w] - 1.; S[sy][0][w] = TMath::Max(S[sy][0][w], dev(p)); } }
      gsMult = 1.175;
      { int k = 0; for(double m : {0.8, 0.9, 1.1, 1.2}){ Win Y = X; scaleFl(Y, 1, m); const double p = pcorr(Y).p; V[sy][1][k++][w] = p/P[sy][w] - 1.; S[sy][1][w] = TMath::Max(S[sy][1][w], dev(p)); } }
      nFit = nNom - (int)ceil(edgeDrop/ptRelBW - 1e-9); S[sy][2][w] = dev(pcorr(X).p); nFit = nNom;
      S[sy][3][w] = n.epsRel;
      const double c = 0.5*(wLo[w] + wHi[w]);
      double old[2] = {};
      for(int s = 4; s < 6; s++){
        TH1 *h = sy == 0 ? (TH1*) fNpp->Get(Form("h_sysRel_%s", srcKey[s])) : (TH1*) fNAA->Get(Form("h_sysRel_%s_%s", srcKey[s], syTag[sy]));
        if(!h){ printf("ERROR: ptRel-only %s missing\n", srcKey[s]); return; }
        old[s-4] = h->GetBinContent(h->FindBin(c));
      }
      for(int T : {2, 3}){ double p; if(!shifted(sy, w, X, T, p)) return; S[sy][4][w] = TMath::Max(S[sy][4][w], dev(p)); }
      { double p; if(!shifted(sy, w, X, 1, p)) return; S[sy][5][w] = dev(p); }
      if(sy > 0){ fakeSubPerEvt = false; Win Y; if(!build(sy, w, Y)){ fakeSubPerEvt = true; return; } S[sy][6][w] = dev(pcorr(Y).p); fakeSubPerEvt = true;
        build(sy, w, Y); printf("    (%s %3.0f-%3.0f: uncorrelated muon-jet pairs %.2f%% of the muon-tagged jets removed)\n", syName[sy], wLo[w], wHi[w], 100.*lastFakeFrac); }
      double t = 0.; for(int s = 0; s < NSRC; s++) t += S[sy][s][w]*S[sy][s][w];
      printf("  %3.0f-%3.0f   %.3f +- %.3f", wLo[w], wHi[w], n.p, n.e); for(int s = 0; s < NSRC; s++) printf(" %12.1f", 100*S[sy][s][w]); printf("  %5.1f   (old JEU %.1f, JER %.1f)\n", 100*sqrt(t), 100*old[0], 100*old[1]);
    }
    // A fit at the P = 0 limit (e.g. medium, fit 0-2 GeV, 50-80% 200-300 GeV) has no relative uncertainty: every
    // source is inf / nan there and the nan reaches every unfolded bin and the results figure. Such a window takes
    // the sources of the nearest window with a finite purity (2026-11-12).
    for(int w = 0; w < NW; w++){
      bool bad = !(P[sy][w] > 0.); for(int q = 0; q < NSRC; q++) if(!std::isfinite(S[sy][q][w])) bad = true;
      if(!bad) continue;
      int u = -1; for(int d = 1; d < NW && u < 0; d++) for(int k : {w - d, w + d}) if(u < 0 && k >= 0 && k < NW && P[sy][k] > 0.){
        bool ok = true; for(int q = 0; q < NSRC; q++) if(!std::isfinite(S[sy][q][k])) ok = false; if(ok) u = k; }
      if(u < 0){ printf("ERROR: %s: no window with a finite purity\n", syName[sy]); return; }
      printf("  NOTE: %s %3.0f-%3.0f GeV purity %.3f at the fit limit: sources taken from %3.0f-%3.0f GeV\n", syName[sy], wLo[w], wHi[w], P[sy][w], wLo[u], wHi[u]);
      for(int q = 0; q < NSRC; q++) S[sy][q][w] = S[sy][q][u];
      for(int cc = 0; cc < 3; cc++) for(int k = 0; k < 4; k++) V[sy][cc][k][w] = V[sy][cc][k][u];
    }
  }

  // ---- the chain's purity files
  const TString base = Form("%s/rootFiles/systematics/", repo);
  for(int sy = 0; sy < NSY; sy++){
    const bool pp = sy == 0;
    const TString sfx = pp ? "" : Form("_%s", syTag[sy]);
    TFile *fN = pp ? fNpp : fNAA;
    TH1D *pN = (TH1D*) fN->Get("h_bPurity_nominal" + sfx);
    if(!pN){ printf("ERROR: nominal purity %s\n", syTag[sy]); return; }
    TH1D *p = (TH1D*) pN->Clone("h_bPurity_nominal" + sfx); p->SetDirectory(nullptr);
    TH1D *tot = (TH1D*) pN->Clone("h_sysRel_total" + sfx); tot->SetDirectory(nullptr); tot->Reset();
    TH1D *src[NSRC]; for(int s = 0; s < NSRC; s++){ src[s] = (TH1D*) tot->Clone(Form("h_sysRel_%s%s", srcKey[s], sfx.Data())); src[s]->SetDirectory(nullptr); src[s]->SetTitle(srcLab[s]); }
    for(int i = 1; i <= p->GetNbinsX(); i++){
      const double c = p->GetBinCenter(i);
      const int w = c < wLo[0] ? 0 : c > wHi[NW-1] ? NW - 1 : [&]{ int k = 0; while(k < NW - 1 && c > wHi[k]) k++; return k; }();
      const bool inside = c > wLo[0] && c < wHi[NW-1];
      const double r = P[sy][w]/pN->GetBinContent(pN->FindBin(0.5*(wLo[w] + wHi[w])));
      if(inside){ p->SetBinContent(i, P[sy][w]); p->SetBinError(i, E[sy][w]); }
      else { p->SetBinContent(i, pN->GetBinContent(i)*r); p->SetBinError(i, pN->GetBinError(i)*r); }
      double t = 0.; for(int s = 0; s < NSRC; s++){ src[s]->SetBinContent(i, S[sy][s][w]); t += S[sy][s][w]*S[sy][s][w]; }
      tot->SetBinContent(i, sqrt(t));
    }
    // 2026-10-28 (user): bGS, cMult correlated between pp and PbPb -> signed per variation
    // h_varRel_<src>_<k>; the rest (fitRangeHigh, tplStat, JEU, JER, fakeMuJet) in quadrature as h_sysRel_uncorr
    const int nVar[2] = {2, 4};
    TH1D *unc = (TH1D*) tot->Clone("h_sysRel_uncorr" + sfx); unc->SetTitle("uncorrelated purity sources (fitRangeHigh, tplStat, JEU, JER, fakeMuJet)");
    std::vector<TH1D*> vr;
    for(int c = 0; c < 2; c++) for(int k = 0; k < nVar[c]; k++){ TH1D *h = (TH1D*) tot->Clone(Form("h_varRel_%s_%d%s", srcKey[c], k, sfx.Data())); h->SetDirectory(nullptr); h->SetTitle(Form("%s variation %d: P_var / P_nom - 1 (signed)", srcKey[c], k)); vr.push_back(h); }
    for(int i = 1; i <= p->GetNbinsX(); i++){
      const double c = p->GetBinCenter(i);
      const int w = c < wLo[0] ? 0 : c > wHi[NW-1] ? NW - 1 : [&]{ int k = 0; while(k < NW - 1 && c > wHi[k]) k++; return k; }();
      double t = 0.; for(int q = 2; q < NSRC; q++) t += S[sy][q][w]*S[sy][q][w];
      unc->SetBinContent(i, sqrt(t));
      int n = 0; for(int cc = 0; cc < 2; cc++) for(int k = 0; k < nVar[cc]; k++) vr[n++]->SetBinContent(i, V[sy][cc][k][w]);
    }
    TH1D *abs = (TH1D*) tot->Clone("h_sysAbs_total" + sfx), *pa = (TH1D*) p->Clone("h_bPurity_sysAbs" + sfx);
    for(int i = 1; i <= p->GetNbinsX(); i++){ const double a = tot->GetBinContent(i)*p->GetBinContent(i); abs->SetBinContent(i, a); abs->SetBinError(i, 0.); pa->SetBinError(i, a); }
    const TString outName = pp ? base + Form("bPuritySys_total_PFJets_pp_csvV2%s%s.root", wpN, (fitEngineTag() + outTag).Data()) : base + Form("bPuritySys_PFJets_PbPb_csvV2%s%s.root", wpN, (fitEngineTag() + outTag).Data());
    TFile *fo = TFile::Open(outName, pp || sy == 1 ? "RECREATE" : "UPDATE");
    p->Write(); for(int s = 0; s < NSRC; s++) src[s]->Write(); tot->Write(); abs->Write(); pa->Write(); unc->Write(); for(TH1D *h : vr) h->Write();
    if(pp || sy == 1){
      TNamed info("info", Form("%s PF b purity from the CSVv2 > %.2f ptRel fit (P_tag f_pass / eps_b(MC), fit 0-%.1f GeV), 80-300 GeV; buffer bins = nominal x the edge-window ratio. "
                               "Systematics from systematics_CSVv2Cut_PF.C: bGS, cMult, fitRangeHigh, tplStat (eps_b MC stat.), JEU, JER (template ptRel scaled by T_var / T_0, eps_b nominal) derived with the CSVv2 fit; PbPb: uncorrelated muon-jet pairs subtracted per event (forest-CS mixed events), fakeMuJet = |without / with - 1|.",
                               pp ? "pp" : "PbPb (C1..C4)", wp, fitMax));
      info.Write();
    }
    fo->Close();
    printf("wrote %s (%s)\n", outName.Data(), syTag[sy]);
  }

  // ---- figure: relative systematic per source, pp then peripheral to central
  const TString figDir = Form("%s/figures/systematics/bPurity/CSVv2/", repo); gSystem->mkdir(figDir, true);
  TCanvas *cv = new TCanvas("cvS", "", 2200, 650);
  GridPads g = makeGridPads(cv, NSY, 1, 0.055, 0.01, 0.17, 0.10);
  const int order[NSY] = {0, 4, 3, 2, 1};
  const char *hexS[NSRC] = {okabeHex[1], okabeHex[2], okabeHex[5], okabeHex[7], "#8C8C8C", "#B0B0B0", okabeHex[6]};
  const int styS[NSRC] = {1, 1, 1, 1, 7, 3, 1};
  // drawn over the reported 80-200 GeV only (2026-11-05, user; the 200-300 GeV window set the y scale);
  // the same figure without refitting: plotBPuritySys_CSVv2_PF.C
  double ymax = 0.; for(int sy = 0; sy < NSY; sy++) for(int w = 0; w < NW && ptEdges[w + 3] < 200. - 1e-6; w++){ double t = 0; for(int s = 0; s < NSRC; s++) t += S[sy][s][w]*S[sy][s][w]; ymax = TMath::Max(ymax, 100*sqrt(t)); }
  ymax = TMath::Min(1.35*ymax, 100.);
  TLegend *lg = nullptr;
  for(int ix = 0; ix < NSY; ix++){
    const int sy = order[ix];
    g.at(ix, 0)->cd();
    TH1F *fr = gPad->DrawFrame(80., 0., 200., ymax); g.styleFrame(fr, ix, 0, 0.055);
    TH1D *ht = new TH1D(Form("ht%d", sy), "", NW, ptEdges + 3); ht->SetDirectory(nullptr);
    for(int w = 0; w < NW; w++){ double t = 0; for(int s = 0; s < NSRC; s++) t += S[sy][s][w]*S[sy][s][w]; ht->SetBinContent(w + 1, 100*sqrt(t)); }
    ht->SetFillColorAlpha(kGray, 0.6); ht->SetLineColor(kBlack); ht->SetLineWidth(3); ht->Draw("HIST SAME");
    if(ix == 0){ lg = makeLegend(0.34, 0.40, 0.98, 0.86, 0.050); lg->AddEntry(ht, "total", "f"); }
    for(int s = 0; s < NSRC; s++){
      if(s == 4 && sy != 0) continue;
      if(s == 6 && sy == 0){ if(ix == 0){ TH1D *d = new TH1D(Form("hsd%d", s), "", 1, 0., 1.); styleLine(d, hexS[s], 4); lg->AddEntry(d, srcLab[s], "l"); } continue; }   // PbPb only
      TH1D *h = new TH1D(Form("hs%d_%d", sy, s), "", NW, ptEdges + 3); h->SetDirectory(nullptr);
      for(int w = 0; w < NW; w++) h->SetBinContent(w + 1, 100*S[sy][s][w]);
      styleLine(h, hexS[s], 4); h->SetLineStyle(styS[s]); h->Draw("HIST SAME");
      if(ix == 0) lg->AddEntry(h, srcLab[s], "l");
    }
    gPad->RedrawAxis();
    g.text(ix, 0, 0.08, syName[sy], 0.06, 62);
  }
  if(lg){ g.at(0, 0)->cd(); lg->Draw(); }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "relative uncertainty of the b purity (%)", 0.05, 0.02, 0.02);
  g.cmsLabel(cv, "Internal", Form("CSVv2 > %.2f + #it{p}_{T}^{rel} fit, PF jets", wp));
  savePdfTight(cv, figDir + Form("bPuritySys_CSVv2_%s%s.pdf", wpN, (fitEngineTag() + outTag).Data()));
}
