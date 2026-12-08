// STUDY (2026-12-07, user: erroneous entries in the light templates near CSVv2 = 1). PbPb DiJet P+H: single simulated
// jets with a weight far above the rest sit in the light template. Part 1: weight quantiles of the light cells per class
// and the heaviest entries. Part 2: the surface purity fit with those cells removed from the DiJet maps (N_eff < 3 and
// mean weight > k x the median cell weight of the class and window; k = 100, 30, 10), for the light flavors and for all
// flavors. Nothing is written to the chain.
// Usage (from src/plots/bPurity/):  root -l -b -q -e '#define BJET_PT_7BINS 1' studyLightTemplateOutliers_PF.C
#include "../../systematics/systematics_simpleSurface_PF.C"
#include "fitPtRelCSVv2Cut_lowPt_PF.C"

namespace lto {
const double edges[9] = {80., 90., 100., 110., 120., 135., 150., 200., 300.};
// visit every filled cell of the maps of these flavors in one class and jet-pT window
template<class F> void cells(TFile *f, const std::vector<const char*> &fls, int c, int w, F fn){
  for(const TString &nm : pbc::names(ssurf::h3, fls, c)){
    TH3D *h = nullptr; f->GetObject(nm, h); if(!h){ printf("ERROR: %s\n", nm.Data()); return; }
    const int y1 = h->GetYaxis()->FindBin(edges[w] + 1e-6), y2 = h->GetYaxis()->FindBin(edges[w + 1] - 1e-6);
    for(int ix = 1; ix <= h->GetNbinsX(); ix++){ if(h->GetXaxis()->GetBinCenter(ix) >= 5.) continue;
      for(int iy = y1; iy <= y2; iy++) for(int iz = 1; iz <= h->GetNbinsZ(); iz++) if(h->GetBinContent(ix, iy, iz) > 0.) fn(h, ix, iy, iz); }
  }
}
double medianW(TFile *f, const std::vector<const char*> &fls, int c, int w){
  std::vector<double> v; cells(f, fls, c, w, [&](TH3D *h, int i, int j, int k){ v.push_back(pow(h->GetBinError(i, j, k), 2)/h->GetBinContent(i, j, k)); });
  if(v.empty()) return 0.; std::nth_element(v.begin(), v.begin() + v.size()/2, v.end()); return v[v.size()/2];
}
}

void studyLightTemplateOutliers_PF(){
  using namespace ssurf; using namespace lto;
  setvbuf(stdout, nullptr, _IOLBF, 0);
  gSystem->Setenv("BJET_PH_LIGHT_OUTLIERS", "keep");   // this study starts from the uncleaned maps
  setUniform(); nFit = nPR; gsMult = 1.175; setJetCollection("PFJets");
  fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  auto open = [&](){ for(int s = 0; s < NS; s++){ if(fS[s]) delete fS[s]; fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s]))); } };
  open();
  const char *cn[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};
  const std::vector<const char*> light = pbc::gMembers[3], allFl = {"bJets", "bGSJets", "cJets", "uJets", "dJets", "sJets", "gJets"};

  printf("\nDiJet light cells: weight / median weight\n  class  window  | cells | max ratio | cells > 10x, 30x, 100x | share of the light template in cells with N_eff < 3 and > 30x\n");
  for(int c = 3; c >= 0; c--) for(int w = 0; w < 8; w++){
    const double med = medianW(fS[0], light, c, w);
    int n = 0, n10 = 0, n30 = 0, n100 = 0; double mx = 0., sum = 0., bad = 0.;
    cells(fS[0], light, c, w, [&](TH3D *h, int i, int j, int k){
      const double v = h->GetBinContent(i, j, k), e = h->GetBinError(i, j, k), r = e*e/v/med;
      n++; sum += v; mx = std::max(mx, r); if(r > 10.) n10++; if(r > 30.) n30++; if(r > 100.) n100++; if(r > 30. && v*v/(e*e) < 3.) bad += v; });
    printf("  %-6s %3.0f-%3.0f | %5d | %9.0f | %4d %4d %4d | %5.1f%%\n", cn[c], edges[w], edges[w + 1], n, mx, n10, n30, n100, sum > 0. ? 100.*bad/sum : 0.);
  }

  const int NV = 7; const double kCut[NV] = {0., 100., 30., 10., 100., 30., 10.}; const bool allF[NV] = {false, false, false, false, true, true, true};
  static double pur[NV][4][8], chi[NV][4][8], err[4][8];
  for(int v = 0; v < NV; v++) for(int c = 0; c < 4; c++){
    for(int w = 0; w < 8; w++){
      open();
      if(kCut[v] > 0.) for(const auto &grp : allF[v] ? std::vector<std::vector<const char*>>{{"bJets"}, {"bGSJets"}, {"cJets"}, light} : std::vector<std::vector<const char*>>{light}){
        const double med = medianW(fS[0], grp, c, w);
        cells(fS[0], grp, c, w, [&](TH3D *h, int i, int j, int k){
          const double x = h->GetBinContent(i, j, k), e = h->GetBinError(i, j, k);
          if(x*x/(e*e) < 3. && e*e/x > kCut[v]*med){ h->SetBinContent(i, j, k, 0.); h->SetBinError(i, j, k, 0.); } });
      }
      static Win X; double nb = 0., nl = 0.;
      if(!plow::buildPb(fDAA, c, edges[w], edges[w + 1], X, nb, nl)) return;
      const Fit f = psimple(X, true);
      pur[v][c][w] = f.p; chi[v][c][w] = f.chi2; if(v == 0) err[c][w] = f.e;
    }
  }
  printf("\nPURITY: nominal, then (cells removed - nominal), and chi2 nominal -> light removed at 30x\n  class  window  | nominal +- stat | light only: k=100   k=30    k=10  | all flavors: k=100   k=30    k=10  | chi2\n");
  for(int c = 3; c >= 0; c--) for(int w = 0; w < 8; w++)
    printf("  %-6s %3.0f-%3.0f | %.3f +- %.3f  |    %+.3f  %+.3f  %+.3f |    %+.3f  %+.3f  %+.3f | %6.0f -> %6.0f\n", cn[c], edges[w], edges[w + 1], pur[0][c][w], err[c][w],
           pur[1][c][w] - pur[0][c][w], pur[2][c][w] - pur[0][c][w], pur[3][c][w] - pur[0][c][w],
           pur[4][c][w] - pur[0][c][w], pur[5][c][w] - pur[0][c][w], pur[6][c][w] - pur[0][c][w], chi[0][c][w], chi[2][c][w]);
}
