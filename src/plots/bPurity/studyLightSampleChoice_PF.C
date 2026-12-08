// STUDY (2026-12-07, user: light jets of the enriched samples should lack the in-flight-decay muons that make up the
// dijet sample's light jets). PbPb surface purity fit (ssurf::psimple, nominal settings) with the light template from
//   all three samples (nominal), the dijet sample only, dijet + b-enriched,
// plus c from all three samples; and the light-jet shapes sample by sample: mean ptRel and the fraction with
// CSVv2 > 0.56. Nothing is written to the chain.
// Usage (from src/plots/bPurity/):  root -l -b -q -e '#define BJET_PT_7BINS 1' studyLightSampleChoice_PF.C
#include "../../systematics/systematics_simpleSurface_PF.C"
#include "fitPtRelCSVv2Cut_lowPt_PF.C"

void studyLightSampleChoice_PF(){
  using namespace ssurf;
  setvbuf(stdout, nullptr, _IOLBF, 0);
  setUniform(); nFit = nPR; gsMult = 1.175;
  setJetCollection("PFJets");
  fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDAA || !fS[0] || !fS[1] || !fS[2] || tvfEng){ printf("ERROR: inputs (or BJET_SS_ENGINE set)\n"); return; }
  const char *cn[4] = {"0-10%", "10-30%", "30-50%", "50-80%"}, *ct[4] = {"C1", "C2", "C3", "C4"};
  auto &gs = pbc::gSamples;
  // "nom" here = all three samples for light, the nominal until 2026-12-07 (dijet only since)
  const std::vector<std::vector<int>> nom = {{0, 1, 2}, {0, 1, 2}, {0, 2}, {0, 1, 2}};
  gs = nom;
  TFile *fn = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_PFJets_PbPb_csvV2_2D7bins.root", repo));

  printf("\nLIGHT-JET SHAPES by sample (muon-tagged u+d+s+g): <ptRel> (GeV) and fraction with CSVv2 > 0.56\n");
  const double e[4] = {80., 120., 200., 300.};
  for(int c = 3; c >= 0; c--) for(int w = 0; w < 3; w++){
    printf("  %-6s %3.0f-%3.0f", cn[c], e[w], e[w + 1]);
    for(int s = 0; s < NS; s++){
      pbc::Arr a; pbc::fillArr(fS[s], pbc::names(h3, pbc::gMembers[3], c), e[w], e[w + 1], a);
      double t = 0., m = 0., hiT = 0., v = 0., m2 = 0.;
      for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ const double x = (j + 0.5)*ptRelBW; t += a.n[k][j]; v += a.e2[k][j]; m += x*a.n[k][j]; m2 += x*x*a.n[k][j]; if(k >= 14) hiT += a.n[k][j]; }
      const double neff = v > 0. ? t*t/v : 0., mean = t > 0. ? m/t : 0., rms = t > 0. ? sqrt(std::max(0., m2/t - mean*mean)) : 0., f = t > 0. ? hiT/t : 0.;
      printf("  | %-5s %.2f+-%.2f  %.2f+-%.2f", sName[s], mean, neff > 0. ? rms/sqrt(neff) : 0., f, neff > 0. ? sqrt(f*(1. - f)/neff) : 0.);
    }
    printf("\n");
  }

  const int NV = 4; const char *vn[NV] = {"nominal", "light DiJet", "light DiJet+BJet", "c all three"};
  printf("\nPURITY: nominal, then variant - nominal (absolute)\n  class  window  | in chain | nominal +- stat | light DiJet | light DiJet+BJet | c all three\n");
  for(int c = 3; c >= 0; c--){
    TH1 *h = (TH1*) fn->Get(Form("h_bPurity_nominal_%s", ct[c]));
    for(int w = 0; w < 8; w++){
      const double edges[9] = {80., 90., 100., 110., 120., 135., 150., 200., 300.};
      Fit f[NV];
      for(int v = 0; v < NV; v++){
        gs = nom;
        if(v == 1) gs[3] = {0};
        if(v == 2) gs[3] = {0, 1};
        if(v == 3) gs[2] = {0, 1, 2};
        static Win X; double nb = 0., nl = 0.;
        if(!plow::buildPb(fDAA, c, edges[w], edges[w + 1], X, nb, nl)) return;
        f[v] = psimple(X);
      }
      gs = nom;
      printf("  %-6s %3.0f-%3.0f |  %.3f   | %.3f +- %.3f  |   %+.3f    |     %+.3f       |   %+.3f\n", cn[c], edges[w], edges[w + 1],
             h->GetBinContent(h->FindBin(0.5*(edges[w] + edges[w + 1]))), f[0].p, f[0].e, f[1].p - f[0].p, f[2].p - f[0].p, f[3].p - f[0].p);
    }
  }
}
