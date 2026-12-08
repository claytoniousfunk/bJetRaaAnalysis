// b-purity JES / JER as a REFIT with templates whose jets are MOVED BETWEEN JET-pT BINS, data fixed (2026-11-19, user:
// "The only thing that should change are which templates go into which jet pt bin. Keep the data fixed. Take the jet pt
// bins from the smeared values, get the templates, and refit to the same data. The difference is the systematic").
//
// Same idea as refitPurityJESJER_PF.C (refit with the varied-jet templates), but the varied templates are built OFFLINE
// from the nominal (T0) muon ptRel x jet pT x CSVv2 maps, so
//   - it works for PbPb with the existing 2026-10-26 PYTHIA+HYDJET template scans (no T1-T3 CSVv2 maps there yet), and
//   - the JER is the EXPECTED smearing (each jet spread over the jet-pT bins with its Gaussian probabilities), not one
//     random draw per jet, which in the scanned T1 maps moved a few heavy jets across window edges (the noise of the
//     refit study and of the template-ratio method).
// Migration: the content of jet-pT bin i (every ptRel x CSVv2 cell alike: a jet keeps its ptRel and CSVv2) goes to bin j
// with the fraction f_ij = int_i dens(x) P(x -> j) dx / int_i dens(x) dx; dens = jeuShift.h's log-log density model of
// the map's own all-flavor jet-pT spectrum (same file, same slice); 40 sub-points per source bin.
//   JES: x -> x (1 +- u(x)), u = the AK4PF JEC uncertainty averaged over |eta| < 1.6 (jeuShift.h jeuDelta, the chain's)
//   JER: x -> Gaus(x, k x JER(x) x), JER(x) = the scans' own resolution functions (PYTHIA_scan.C pp,
//        PYTHIAHYDJET_scan.C per class), k = jerSmear::varExtra() = sqrt(1.15^2 - 1) = 0.568 (the nominal scheme since
//        2026-11-19); kJER argument overrides (0.663 = the scans' T1 width, for the pp comparison with the scanned maps)
// The data (and their fake-pair subtraction) are untouched. Fit = the nominal 2D fit (csys2d::pcorr, HistFactory, 4
// CSVv2 categories, MC tagger shapes, c / light at MC, g->bb natural x 1.175); shift = P(var) / P(T0) - 1, where P(T0)
// is the nominal fit (the migration with f = identity reproduces it exactly, checked). JES = max(|up|, |down|).
// pp check: the same refit with the SCANNED T2 / T3 maps of the 2026-11-17 PYTHIA scan (per-jet shift with the jet's
// own eta), printed beside the offline JES.
// Usage, from src/plots/bPurity/:
//   root -l -b -q -e '#define BJET_PT_7BINS 1' refitPurityJESJER_migrate_PF.C      (7-bin windows, the nominal)
//   root -l -b -q refitPurityJESJER_migrate_PF.C                                    (4 bins)
//   2nd argument nToy > 0: template toys (each cell w x Poisson(N_eff), the SAME fluctuated maps for the nominal and the
//   three variants of a toy), toy RMS of every shift printed and stored as h_toyRMS_<JESup|JESdn|JESanti|JER>_<sys>; ~50 s per toy
// Output: rootFiles/bPurityResults/purityJESJER_migrate_PF[_7bins][_kJER<k>].root, h_shift_<JESup|JESdn|JER>_<sys>,
//         h_sysRel_<JEU|JER>_<sys> (assigned), h_assigned_<JEU|JER>_<sys> (the current chain values); printout
// PURITY_FIT_SURFACE (2026-11-22, user: "i want the simple surface fit to be the nominal method"): with
//   -e '#define PURITY_FIT_SURFACE 1' every refit here (and in refitPurityCMult_PF.C, which includes this file) is the
//   SIMPLE SURFACE FIT (ssurf::psimple: 25 CSVv2 x 25 ptRel cells, f_b free, c / light at MC, Poisson + Barlow-Beeston
//   lite) instead of the 4-category HistFactory fit; outputs carry _surf.
#ifdef PURITY_FIT_SURFACE
#include "../../systematics/systematics_simpleSurface_PF.C"
#else
#include "../../systematics/systematics_CSVv2_2D_PF.C"
#endif
#include "../../../headers/functions/jeuShift.h"
#include "../../../headers/functions/jerSmear.h"
#include "TMemFile.h"
#include "TKey.h"
#include <map>

namespace pmig {
// the purity fit used by every refit: 4-category HistFactory (csys2d::pcorr) or the simple surface fit
struct PE { double p = 0., e = 0.; };
inline PE pfit(const csys2d::Win &X){
#ifdef PURITY_FIT_SURFACE
  const ssurf::Fit f = ssurf::psimple(X); PE o; o.p = f.p; o.e = f.e; return o;
#else
  const csys2d::Pc r = csys2d::pcorr(X); PE o; o.p = r.p; o.e = r.e; return o;
#endif
}
inline bool setFitCats(){
#ifdef PURITY_FIT_SURFACE
  ssurf::setUniform(); return true;
#else
  return csys2d::setCats("4cat");
#endif
}
#ifdef PURITY_FIT_SURFACE
const TString fitTag = TString("_surf") + (ssurf::tvfEng ? "_tvf" : "");   // _tvf: BJET_SS_ENGINE=tvf (TVirtualFitter chi2, nominal since 2026-11-30)
#else
const TString fitTag = "";
#endif
const char *mcVarName = "rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-11-17.root";
// resolution functions of the scans (sqrt(a^2 + b^2/x + c^2/x^2)): PYTHIA_scan.C, PYTHIAHYDJET_scan.C (index = class C1..C4)
const double jerPP[3] = {1.26585e-01, -9.72986e-01, 3.67352e-04};
const double jerAA[5][3] = {{0.0640995, 0.917851, -0.00211695}, {0.0598659, 1.30631, -16.893}, {0.0547384, 1.306, -11.1249},
                            {0.0576787, 1.1762, -5.67268}, {0.0606347, 1.08087, -0.374138}};
const char *flAll[] = {"allJets", "dJets", "uJets", "sJets", "cJets", "bJets", "bGSJets", "gJets", "xJets"};
double jerOf(const double *p, double x){ x = TMath::Max(30., x); return sqrt(p[0]*p[0] + p[1]*p[1]/x + p[2]*p[2]/(x*x)); }
std::vector<double> dPP, dAA;
double uOf(const std::vector<double> &d, double x){ const int i = TMath::Max(1, TMath::Min(700, (int)(x + 0.5))); return d[i]; }

// migration matrix f[i][j] over the map's jet-pT bins (0 = underflow ... n+1 = overflow kept in place)
// mode: +1 JES up, -1 JES down, 2 JER (resolution params p, width factor k)
std::vector<std::vector<double>> matrix(TAxis *ax, TH1D *spec, int mode, const std::vector<double> &d, const double *p, double k){
  const int n = ax->GetNbins();
  std::vector<std::vector<double>> f(n + 2, std::vector<double>(n + 2, 0.));
  f[0][0] = 1.; f[n + 1][n + 1] = 1.;
  if(mode == 0){ for(int i = 1; i <= n; i++) f[i][i] = 1.; return f; }
  DensModel dm = densModel(spec);
  for(int i = 1; i <= n; i++){
    const double a = ax->GetBinLowEdge(i), b = ax->GetBinUpEdge(i); const int NSUB = 40; double wsum = 0.;
    for(int s = 0; s < NSUB; s++){
      const double x = a + (s + 0.5)*(b - a)/NSUB; double w = densAt(dm, x); if(!(w > 0.)) w = 1e-12; wsum += w;
      if(mode == 1 || mode == -1){ const double y = x*(1. + mode*uOf(d, x)); f[i][ax->FindBin(y)] += w; }
      else {
        const double sg = k*jerOf(p, x)*x;
        for(int j = 0; j <= n + 1; j++){
          const double lo = j == 0 ? -1e9 : ax->GetBinLowEdge(j), hi = j == n + 1 ? 1e9 : ax->GetBinUpEdge(j);
          f[i][j] += w*0.5*(TMath::Erf((hi - x)/(sqrt(2.)*sg)) - TMath::Erf((lo - x)/(sqrt(2.)*sg)));
        }
      }
    }
    for(int j = 0; j <= n + 1; j++) f[i][j] /= wsum;
  }
  return f;
}
// apply f to a TH3 (x ptRel, y jet pT, z CSVv2); errors^2 scale with f^2
TH3D* migrate(TH3 *h, const std::vector<std::vector<double>> &f, const char *name){
  TH3D *o = (TH3D*) h->Clone(name); o->Reset(); o->SetDirectory(nullptr);
  const int nx = h->GetNbinsX() + 1, ny = h->GetNbinsY() + 1, nz = h->GetNbinsZ() + 1;
  for(int iy = 0; iy <= ny; iy++) for(int jy = 0; jy <= ny; jy++){
    const double fr = f[iy][jy]; if(fr <= 0.) continue;
    for(int ix = 0; ix <= nx; ix++) for(int iz = 0; iz <= nz; iz++){
      const double c = h->GetBinContent(ix, iy, iz); if(c == 0.) continue; const double e = h->GetBinError(ix, iy, iz);
      const int b = o->GetBin(ix, jy, iz);
      o->SetBinContent(b, o->GetBinContent(b) + fr*c); o->SetBinError(b, sqrt(pow(o->GetBinError(b), 2) + fr*fr*e*e));
    }
  }
  return o;
}
// template toy: every cell c with error e becomes w x Poisson(c^2 / e^2), w = e^2 / c (its effective entries
// fluctuated at their mean weight); the RNG is seeded by the toy and the map name, so the SAME fluctuated map enters
// the nominal and every variant of one toy. toy = 0: no fluctuation
TH3D* fluct(TH3 *h, int toy, const TString &nm){
  TH3D *o = (TH3D*) h->Clone(Form("%s_fl", nm.Data())); o->SetDirectory(nullptr); if(toy <= 0) return o;
  TRandom3 r(1000003u*(unsigned)toy + (unsigned)(nm.Hash() % 1000003u));
  for(int i = 0; i < o->GetNcells(); i++){ const double c = o->GetBinContent(i), e = o->GetBinError(i); if(c <= 0. || e <= 0.) continue;
    const double ne = c*c/(e*e), w = e*e/c; o->SetBinContent(i, w*r.Poisson(ne)); }
  return o;
}
// a copy of file f with every template map (name h3_<...>) migrated; maps of one PbPb slice share the slice's spectrum,
// pp maps the allJets spectrum; other objects the builders read (pp axisSmear 2D maps) copied unchanged
TMemFile* migVariant(TFile *f, bool pp, int mode, double k, int uid, int toy = 0){
  lightOutliers::apply(f);
  TMemFile *m = new TMemFile(Form("pmig_%d", uid), "RECREATE");
  const TString b3 = Form("%s_", p2d::h3);
  std::map<TString, TH1D*> spec;   // slice suffix -> all-flavor jet-pT spectrum
  std::vector<TString> maps;
  TIter it(f->GetListOfKeys()); TKey *key;
  while((key = (TKey*) it())){
    TString nm = key->GetName();
    if(nm.BeginsWith(b3) && TString(key->GetClassName()).BeginsWith("TH3")){
      // nominal maps only: pp "<h3>_<fl>", PbPb "<h3>_<fl>_C<i>" (no T / even / variant suffix)
      if(nm.Contains("_T") || nm.EndsWith("_even")) continue;
      maps.push_back(nm);
      const TString sl = pp ? TString("") : TString(nm(nm.Last('_'), nm.Length()));   // "_C<i>"
      if(!pp && !sl.BeginsWith("_C")) continue;
      if(pp && !nm.EndsWith("_allJets")) continue;
      TH3 *h = (TH3*) f->Get(nm); TH1D *py = h->ProjectionY(Form("py_%d_%s", uid, nm.Data()), 0, -1, 0, -1); py->SetDirectory(nullptr);
      if(spec.count(sl)) spec[sl]->Add(py); else spec[sl] = py;   // density from the unfluctuated spectrum (smooth)
    } else if(pp && nm.Contains("axisSmear")){ TObject *o = f->Get(nm); m->cd(); o->Clone(nm)->Write(nm); }
  }
  for(const TString &nm : maps){
    const TString sl = pp ? TString("") : TString(nm(nm.Last('_'), nm.Length()));
    if(!spec.count(sl)){ printf("ERROR: no spectrum for %s\n", nm.Data()); return nullptr; }
    TH3D *h = fluct((TH3*) f->Get(nm), toy, nm);
    int cls = 0; if(!pp){ const int s = TString(sl(2, 3)).Atoi(); for(int c = 0; c < 4; c++) if(s >= pbc::slc[c][0] && s <= pbc::slc[c][1]) cls = c + 1; }
    const double *p = pp ? jerPP : jerAA[cls];
    const auto F = matrix(h->GetYaxis(), spec[sl], mode, pp ? dPP : dAA, p, k);
    TH3D *o = migrate(h, F, nm); m->cd(); o->Write(nm); delete o; delete h;
  }
  return m;
}
}

void refitPurityJESJER_migrate_PF(double kJER = -1., int nToy = 0){
  using namespace csys2d; using namespace pmig;
  RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);
  setvbuf(stdout, nullptr, _IOLBF, 0);
  if(!setFitCats()){ printf("ERROR: categories\n"); return; }
  setJetCollection("PFJets"); initPlotStyle();
  nFit = (int)(5./ptRelBW + 0.5); gsMult = 1.175;
  const double k = kJER > 0. ? kJER : jerSmear::varExtra();
  printf("JER width factor k = %.3f (%s)\n", k, kJER > 0. ? "argument" : jerSmear::tagText());
  dPP = jeuDelta("/home/clayton/Analysis/code/bJetRaaAnalysis/JetEnergyCorrections/Spring18_ppRef5TeV_V6_MC_Uncertainty_AK4PF.txt");
  dAA = jeuDelta("/home/clayton/Analysis/code/bJetRaaAnalysis/JetEnergyCorrections/Autumn18_HI_V8_MC_Uncertainty_AK4PF.txt");
  fDpp = TFile::Open(Form("%s/%s", repo, dataName)); fMpp = TFile::Open(Form("%s/%s", repo, mcName)); fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  TFile *fS0[NS]; for(int s = 0; s < NS; s++){ fS0[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s]))); fS[s] = fS0[s]; }
  TFile *fMv = TFile::Open(Form("%s/%s", repo, mcVarName));
  if(!fDpp || !fMpp || !fDAA || !fS0[0] || !fS0[1] || !fS0[2] || !fMv){ printf("ERROR: inputs\n"); return; }
  const bool b7 = NW == 8;
  const TString binTag = TString(b7 ? "_7bins" : "") + (kJER > 0. ? Form("_kJER%.0f", 1000*kJER) : "") + (nToy > 0 ? Form("_toys%d", nToy) : "") + fitTag;
  TFile *fPpp = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2_2D%s.root", repo, b7 ? "7bins" : ""));
  TFile *fPAA = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2_2D%s.root", repo, b7 ? "7bins" : ""));

  // nominal and the three variants; P[v][sy][w]
  const int NV = 4; const char *vName[NV] = {"nominal", "JESup", "JESdn", "JER"}; const int vMode[NV] = {0, 1, -1, 2};
  double P[NV][NSY][NW] = {}, E[NSY][NW] = {};
  for(int v = 0; v < NV; v++){
    TMemFile *mpp = nullptr, *mAA[NS] = {};
    if(v > 0){
      printf("building %s templates ...\n", vName[v]);
      mpp = migVariant(fMpp, true, vMode[v], k, 10*v); if(!mpp) return;
      for(int s = 0; s < NS; s++){ mAA[s] = migVariant(fS0[s], false, vMode[v], k, 10*v + s + 1); if(!mAA[s]) return; }
      fMpp = mpp; for(int s = 0; s < NS; s++) fS[s] = mAA[s];
    }
    for(int sy = 0; sy < NSY; sy++) for(int w = 0; w < NW; w++){
      Win X; if(!build(sy, w, X)) return;
      const PE r = pfit(X); P[v][sy][w] = r.p; if(v == 0) E[sy][w] = r.e;
    }
    if(v > 0){ fMpp = TFile::Open(Form("%s/%s", repo, mcName)); for(int s = 0; s < NS; s++) fS[s] = fS0[s]; mpp->Close(); for(int s = 0; s < NS; s++) mAA[s]->Close(); }
  }
  // template toys: the same fluctuated maps for the nominal and the three variants; shift spread over toys
  std::vector<double> tS[NV][NSY][NW];   // tS[v][sy][w]: toy shifts (v = 1..3); v = 0 unused
  TFile *fMpp0 = fMpp;
  for(int t = 1; t <= nToy; t++){
    double Pt[NV][NSY][NW] = {};
    for(int v = 0; v < NV; v++){
      TMemFile *mpp = migVariant(fMpp0, true, vMode[v], k, 1000*t + 10*v, t); if(!mpp) return;
      TMemFile *mAA[NS]; for(int s = 0; s < NS; s++){ mAA[s] = migVariant(fS0[s], false, vMode[v], k, 1000*t + 10*v + s + 1, t); if(!mAA[s]) return; }
      fMpp = mpp; for(int s = 0; s < NS; s++) fS[s] = mAA[s];
      for(int sy = 0; sy < NSY; sy++) for(int w = 0; w < NW; w++){ Win X; if(!build(sy, w, X)) return; Pt[v][sy][w] = pfit(X).p; }
      fMpp = fMpp0; for(int s = 0; s < NS; s++) fS[s] = fS0[s]; mpp->Close(); delete mpp; for(int s = 0; s < NS; s++){ mAA[s]->Close(); delete mAA[s]; }
    }
    for(int v = 1; v < NV; v++) for(int sy = 0; sy < NSY; sy++) for(int w = 0; w < NW; w++) tS[v][sy][w].push_back(Pt[v][sy][w]/Pt[0][sy][w] - 1.);
    printf("toy %d / %d done\n", t, nToy);
  }
  auto rms = [](const std::vector<double> &x, double &mean){ mean = 0.; if(x.empty()) return 0.; for(double a : x) mean += a; mean /= x.size(); double s = 0.; for(double a : x) s += (a - mean)*(a - mean); return x.size() > 1 ? sqrt(s/(x.size() - 1)) : 0.; };
  // pp check against the scanned per-jet JES maps (T2 / T3)
  double Pscan[3][NW] = {};
  { const char *sfx[3] = {"", "_T2", "_T3"};
    for(int v = 0; v < 3; v++){
      TMemFile *m = new TMemFile(Form("pmig_scan%d", v), "RECREATE");
      for(const char *fl : flAll){ TH3 *h = nullptr; fMv->GetObject(Form("%s_%s%s", p2d::h3, fl, sfx[v]), h); if(!h){ printf("ERROR: scanned map %s_%s%s\n", p2d::h3, fl, sfx[v]); return; }
        m->cd(); h->Clone(Form("%s_%s", p2d::h3, fl))->Write(Form("%s_%s", p2d::h3, fl));
        for(int a = 0; a < 2; a++){ TH2 *s2 = nullptr; fMv->GetObject(Form("%s_%s_axisSmear%d", p2d::h2, fl, a), s2); if(s2){ m->cd(); s2->Clone()->Write(); } } }
      if(!buildWindows(fDpp, m)) return;
      for(int w = 0; w < NW; w++) Pscan[v][w] = pfit(W[w]).p;
      m->Close();
    }
    buildWindows(fDpp, fMpp); }

  // output and printout
  const char *sysName[NSY] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};   // display order below
  const int order[NSY] = {0, 4, 3, 2, 1};   // sy index: 0 pp, 1..4 = C1..C4 (C1 = 0-10%)
  TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/purityJESJER_migrate_PF%s.root", repo, binTag.Data()), "RECREATE");
  std::vector<double> ed; for(int w = 0; w < NW; w++) ed.push_back(wLo[w]); ed.push_back(wHi[NW - 1]);
  printf("\nb purity (nominal 2D fit) refitted with jets MOVED between jet-pT bins, data fixed; shifts P(var)/P(nom) - 1 in %%, JER k = %.3f\n", k);
  printf("  system   window   P(nom)   JES+    JES-    JER  | assigned new: JES  JER | current chain: JES  JER\n");
  for(int q = 0; q < NSY; q++){
    const int sy = order[q]; const TString tag = sy == 0 ? TString("pp") : TString(Form("C%d", sy));
    TH1D *hs[3], *ha[2], *hc[2];
    for(int v = 1; v < NV; v++){ hs[v-1] = new TH1D(Form("h_shift_%s_%s", vName[v], tag.Data()), ";jet p_{T} (GeV);P_{var} / P_{nom} - 1", NW, ed.data()); }
    const char *src[2] = {"JEU", "JER"};
    for(int a = 0; a < 2; a++){ ha[a] = new TH1D(Form("h_sysRel_%s_%s", src[a], tag.Data()), ";jet p_{T} (GeV);relative", NW, ed.data());
      hc[a] = new TH1D(Form("h_assigned_%s_%s", src[a], tag.Data()), ";jet p_{T} (GeV);relative (current chain)", NW, ed.data()); }
    TH1 *cur[2] = {nullptr, nullptr};
    for(int a = 0; a < 2; a++){ TFile *fp = sy == 0 ? fPpp : fPAA; if(fp) cur[a] = (TH1*) fp->Get(sy == 0 ? Form("h_sysRel_%s", src[a]) : Form("h_sysRel_%s_%s", src[a], tag.Data())); }
    for(int w = 0; w < NW; w++){
      const double p0 = P[0][sy][w], d1 = P[1][sy][w]/p0 - 1., d2 = P[2][sy][w]/p0 - 1., d3 = P[3][sy][w]/p0 - 1.;
      const double jes = TMath::Max(fabs(d1), fabs(d2)), jer = fabs(d3), xc = 0.5*(wLo[w] + wHi[w]);
      const double c0 = cur[0] ? cur[0]->GetBinContent(cur[0]->FindBin(xc)) : -1., c1 = cur[1] ? cur[1]->GetBinContent(cur[1]->FindBin(xc)) : -1.;
      hs[0]->SetBinContent(w + 1, d1); hs[1]->SetBinContent(w + 1, d2); hs[2]->SetBinContent(w + 1, d3);
      ha[0]->SetBinContent(w + 1, jes); ha[1]->SetBinContent(w + 1, jer); hc[0]->SetBinContent(w + 1, c0); hc[1]->SetBinContent(w + 1, c1);
      printf("  %-7s %3.0f-%3.0f  %.4f  %+6.2f  %+6.2f  %+6.2f |  %5.2f %5.2f | %5.1f %5.1f\n", q == 0 || w == 0 ? sysName[q] : "", wLo[w], wHi[w], p0,
             100*d1, 100*d2, 100*d3, 100*jes, 100*jer, 100*c0, 100*c1);
    }
  }
  if(nToy > 0){
    printf("\nTEMPLATE TOYS (%d): shift (toy mean) +- toy RMS in %%; JES_anti = (up - down)/2 with its toy RMS; |shift| / RMS\n", nToy);
    printf("  system   window     JES+                JES-                JES_anti            JER\n");
    for(int q = 0; q < NSY; q++){
      const int sy = order[q]; const TString tag = sy == 0 ? TString("pp") : TString(Form("C%d", sy));
      TH1D *hr[4]; const char *rn[4] = {"JESup", "JESdn", "JESanti", "JER"};
      for(int a = 0; a < 4; a++){ hr[a] = new TH1D(Form("h_toyRMS_%s_%s", rn[a], tag.Data()), ";jet p_{T} (GeV);toy RMS of the shift", NW, ed.data()); hr[a]->SetDirectory(fo); }
      for(int w = 0; w < NW; w++){
        double m1, m2, m3; const double r1 = rms(tS[1][sy][w], m1), r2 = rms(tS[2][sy][w], m2), r3 = rms(tS[3][sy][w], m3);
        std::vector<double> an; for(size_t i = 0; i < tS[1][sy][w].size(); i++) an.push_back(0.5*(tS[1][sy][w][i] - tS[2][sy][w][i]));
        double ma; const double ra = rms(an, ma);
        const double p0 = P[0][sy][w], d1 = P[1][sy][w]/p0 - 1., d2 = P[2][sy][w]/p0 - 1., d3 = P[3][sy][w]/p0 - 1., da = 0.5*(d1 - d2);
        hr[0]->SetBinContent(w + 1, r1); hr[1]->SetBinContent(w + 1, r2); hr[2]->SetBinContent(w + 1, ra); hr[3]->SetBinContent(w + 1, r3);
        printf("  %-7s %3.0f-%3.0f  %+6.2f(%+5.1f)+-%4.1f  %+6.2f(%+5.1f)+-%4.1f  %+6.2f(%+5.1f)+-%4.1f  %+6.2f(%+5.1f)+-%4.1f   %4.1f %4.1f %4.1f %4.1f\n",
               w == 0 ? sysName[q] : "", wLo[w], wHi[w], 100*d1, 100*m1, 100*r1, 100*d2, 100*m2, 100*r2, 100*da, 100*ma, 100*ra, 100*d3, 100*m3, 100*r3,
               r1 > 0 ? fabs(d1)/r1 : 0., r2 > 0 ? fabs(d2)/r2 : 0., ra > 0 ? fabs(da)/ra : 0., r3 > 0 ? fabs(d3)/r3 : 0.);
      }
    }
  }
  printf("\npp check, JES from the SCANNED per-jet maps (2026-11-17 PYTHIA, own eta) vs offline migration, %%:\n  window   scan JES+  JES-  | offline JES+  JES-   (scan T0 P = %s)\n", "");
  for(int w = 0; w < NW; w++) printf("  %3.0f-%3.0f   %+6.2f %+6.2f  |  %+6.2f %+6.2f   (P scanT0 %.4f, nominal %.4f)\n", wLo[w], wHi[w],
         100*(Pscan[1][w]/Pscan[0][w] - 1.), 100*(Pscan[2][w]/Pscan[0][w] - 1.), 100*(P[1][0][w]/P[0][0][w] - 1.), 100*(P[2][0][w]/P[0][0][w] - 1.), Pscan[0][w], P[0][0][w]);
  fo->Write(); fo->Close();
}
