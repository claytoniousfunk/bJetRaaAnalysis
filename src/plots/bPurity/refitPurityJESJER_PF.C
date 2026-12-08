// b-purity JES / JER as a REFIT with templates built from the varied jets (2026-11-17, user: "JER for the purity should
// only change which jets fill the templates in MC. Then we do the same ptrel x csvv2 fit and measure the difference from
// the regular templates"). Replaces the method of systematics_CSVv2_2D_PF.C (2D templates x the 1D ratio T_var / T0 per
// flavor), whose central JER is set by the thin template ratio (studyPurityJER_PF.C).
//
// Per window the NOMINAL 2D fit (p2d::buildWindows + p2dhf::fitHF via csys2d::pcorr: 4 CSVv2 categories, HistFactory,
// MC tagger shapes, c / light at MC, g->bb natural x 1.175) is redone with the template maps of the varied jet pT, all
// from ONE scan (doCSVv2JetVarMaps, doCSVv2EvenOdd), so the scan generation does not enter:
//   T1 JER-smeared jet pT, T2 / T3 JES up / down;  shift = P(T_var) / P(T0) - 1
// Statistical size of the JER shift from the even / odd halves (odd = full - even, errors subtracted in quadrature):
//   d_even = P(T1 even) / P(T0 even) - 1, d_odd likewise; the full-sample shift is their mean up to the half statistics,
//   so sigma(full) ~ |d_even - d_odd| / 2 (one pair, a rough estimate)
//   cross: P(T1 even) / P(T0 odd) - 1 = the shift if T1 and T0 were independent samples (what a ratio of thin templates
//   does); it is NOT the systematic, only a scale for the noise the old method could carry
// The varied maps are copied under the nominal map names into an in-memory file, so the nominal builder reads them
// unchanged; the 2D axisSmear maps are copied too (axis smearing is off, the builder divides map 0 by itself).
// pp only so far: the PYTHIA+HYDJET rescans with these maps are not back yet.
// Argument kOutlier > 0: empty template cells with N_eff < 3 and w_eff > kOutlier x median (prf::cleanCells), outputs _wOut<k>.
// Usage, from src/plots/bPurity/:
//   root -l -b -q refitPurityJESJER_PF.C                                   (nominal 4 bins)
//   root -l -b -q -e '#define BJET_PT_7BINS 1' refitPurityJESJER_PF.C       (7-bin windows, the AN nominal)
// Output: printout; rootFiles/bPurityResults/purityJESJER_refit_PF_pp[_7bins].root (h_shift_<T1|T2|T3|T1even|T1odd|T1cross>_pp)
#include "../../systematics/systematics_CSVv2_2D_PF.C"

namespace prf {
// the 2026-11-17 PYTHIA DiJet rescan; its T0 map is identical to the 2026-10-24 template scan of the nominal fit
const char *mcVarName = "rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-11-17.root";
const char *flAll[] = {"allJets", "dJets", "uJets", "sJets", "cJets", "bJets", "bGSJets", "gJets", "xJets"};
// weight-outlier cleaning (removeWeightOutliers.h rule on the 3D cells): a cell with fewer than 3 effective entries and a
// mean weight w_eff = err^2 / content above kOut x the median w_eff of the populated 60-300 GeV cells of that map is
// emptied; applied to every template set alike (the nominal T0 too). 0 = off.
double kOut = 0.;
int cleanCells(TH3D *o){
  if(kOut <= 0.) return 0;
  std::vector<double> w;
  for(int iy = 1; iy <= o->GetNbinsY(); iy++){ const double lo = o->GetYaxis()->GetBinLowEdge(iy); if(lo < 60. || lo >= 300.) continue;
    for(int ix = 0; ix <= o->GetNbinsX() + 1; ix++) for(int iz = 0; iz <= o->GetNbinsZ() + 1; iz++){
      const double c = o->GetBinContent(ix, iy, iz), e = o->GetBinError(ix, iy, iz); if(c > 0. && e > 0.) w.push_back(e*e/c); } }
  if(w.size() < 3) return 0;
  std::nth_element(w.begin(), w.begin() + w.size()/2, w.end()); const double med = w[w.size()/2];
  int n = 0;
  for(int i = 0; i < o->GetNcells(); i++){ const double c = o->GetBinContent(i), e = o->GetBinError(i);
    if(c > 0. && e > 0. && c*c/(e*e) < 3. && e*e/c > kOut*med){ o->SetBinContent(i, 0.); o->SetBinError(i, 0.); n++; } }
  return n;
}
// variant: map suffix of the full sample ("" = T0, "_T1" ...), half: 0 full, 1 even, 2 odd
TMemFile *makeVariant(TFile *fM, TString sfx, int half, int uid){
  TMemFile *m = new TMemFile(Form("prf_var%d", uid), "RECREATE");
  for(const char *fl : flAll){
    TH3D *hf = nullptr; fM->GetObject(Form("%s_%s%s", p2d::h3, fl, sfx.Data()), hf);
    if(!hf){ printf("ERROR: missing %s_%s%s\n", p2d::h3, fl, sfx.Data()); return nullptr; }
    TH3D *o = (TH3D*) hf->Clone(Form("%s_%s", p2d::h3, fl)); o->SetDirectory(m);
    if(half > 0){
      const TString t = sfx == "" ? "_T0" : sfx;
      TH3D *he = nullptr; fM->GetObject(Form("%s_%s%s_even", p2d::h3, fl, t.Data()), he);
      if(!he){ printf("ERROR: missing %s_%s%s_even\n", p2d::h3, fl, t.Data()); return nullptr; }
      for(int i = 0; i < o->GetNcells(); i++){
        const double ce = he->GetBinContent(i), ee = pow(he->GetBinError(i), 2);
        if(half == 1){ o->SetBinContent(i, ce); o->SetBinError(i, sqrt(ee)); }
        else { const double cf = hf->GetBinContent(i), ef = pow(hf->GetBinError(i), 2);
               o->SetBinContent(i, cf - ce); o->SetBinError(i, sqrt(TMath::Max(0., ef - ee))); }
      }
    }
    cleanCells(o);
    for(int k = 0; k < 2; k++){
      TH2 *a = nullptr; fM->GetObject(Form("%s_%s_axisSmear%d", p2d::h2, fl, k), a);
      if(a){ TH2 *c = (TH2*) a->Clone(); c->SetDirectory(m); }
    }
  }
  return m;
}
} // namespace prf

void refitPurityJESJER_PF(double kOutlier = 0.){
  using namespace csys2d;
  RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);
  if(!setCats("4cat")){ printf("ERROR: categories\n"); return; }
  setJetCollection("PFJets");
  nFit = (int)(5./ptRelBW + 0.5); gsMult = 1.175;
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, prf::mcVarName)), *fOld = TFile::Open(Form("%s/%s", repo, mcName));
  if(!fD || !fM || !fOld){ printf("ERROR: inputs\n"); return; }
  const TString binTag = TString(NW == 8 ? "_7bins" : "") + (kOutlier > 0. ? Form("_wOut%.0f", kOutlier) : "");
  TFile *fPur = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_total_PFJets_pp_csvV2_2D%s.root", repo, NW == 8 ? "7bins" : ""));
  TH1 *hJEU = fPur ? (TH1*) fPur->Get("h_sysRel_JEU") : nullptr, *hJER = fPur ? (TH1*) fPur->Get("h_sysRel_JER") : nullptr;

  // P per window for each template set
  enum { V0, V1, V2, V3, V0e, V0o, V1e, V1o, NV };
  const char *vSfx[NV] = {"", "_T1", "_T2", "_T3", "", "", "_T1", "_T1"};
  const int vHalf[NV] = {0, 0, 0, 0, 1, 2, 1, 2};
  double P[NV][NW], E[NV][NW], Pold[NW];
  prf::kOut = kOutlier;
  if(!buildWindows(fD, fOld)) return;
  for(int w = 0; w < NW; w++) Pold[w] = pcorr(W[w]).p;
  for(int v = 0; v < NV; v++){
    TMemFile *m = prf::makeVariant(fM, vSfx[v], vHalf[v], v); if(!m) return;
    if(!buildWindows(fD, m)) return;
    for(int w = 0; w < NW; w++){ Pc r = pcorr(W[w]); P[v][w] = r.p; E[v][w] = r.e; }
    m->Close();
  }

  TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/purityJESJER_refit_PF_pp%s.root", repo, binTag.Data()), "RECREATE");
  std::vector<double> ed; for(int w = 0; w < NW; w++) ed.push_back(wLo[w]); ed.push_back(wHi[NW - 1]);
  auto mk = [&](const char *n){ TH1D *h = new TH1D(Form("h_shift_%s_pp", n), Form("%s;jet p_{T} (GeV);P_{var} / P_{nom} - 1", n), NW, ed.data()); return h; };
  TH1D *hT1 = mk("T1"), *hT2 = mk("T2"), *hT3 = mk("T3"), *hE = mk("T1even"), *hO = mk("T1odd"), *hX = mk("T1cross"), *hP = mk("P0");
  printf("\npp b purity, 2D fit, templates from the varied jets (refit)%s; shifts in %%\n", kOutlier > 0. ? Form(", weight outliers > %.0f x median removed", kOutlier) : "");
  printf("  window     P(T0)  [old scan]   JER(T1)  JES+(T2)  JES-(T3) | JER even  odd  ~sigma  cross(T1e/T0o) | assigned now: JES  JER\n");
  for(int w = 0; w < NW; w++){
    const double d1 = P[V1][w]/P[V0][w] - 1., d2 = P[V2][w]/P[V0][w] - 1., d3 = P[V3][w]/P[V0][w] - 1.;
    const double de = P[V1e][w]/P[V0e][w] - 1., dO = P[V1o][w]/P[V0o][w] - 1., dx = P[V1e][w]/P[V0o][w] - 1.;
    const double xc = 0.5*(wLo[w] + wHi[w]);
    const double aJEU = hJEU ? hJEU->GetBinContent(hJEU->FindBin(xc)) : -1., aJER = hJER ? hJER->GetBinContent(hJER->FindBin(xc)) : -1.;
    printf("  %3.0f-%3.0f   %.4f [%.4f]   %+6.2f   %+6.2f   %+6.2f   | %+6.2f %+6.2f  %5.2f   %+6.2f        | %5.1f %5.1f\n",
           wLo[w], wHi[w], P[V0][w], Pold[w], 100*d1, 100*d2, 100*d3, 100*de, 100*dO, 100*0.5*fabs(de - dO), 100*dx, 100*aJEU, 100*aJER);
    hT1->SetBinContent(w + 1, d1); hT2->SetBinContent(w + 1, d2); hT3->SetBinContent(w + 1, d3);
    hE->SetBinContent(w + 1, de); hO->SetBinContent(w + 1, dO); hX->SetBinContent(w + 1, dx);
    hP->SetBinContent(w + 1, P[V0][w]); hP->SetBinError(w + 1, E[V0][w]);
  }
  fo->Write(); fo->Close();
}
