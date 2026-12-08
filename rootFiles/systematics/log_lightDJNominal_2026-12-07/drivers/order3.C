#include "/home/clayton/Analysis/code/bJetRaaAnalysis/headers/functions/jeuShift.h"
void order3(){
  TFile *f = TFile::Open("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch.root");
  TH1D *m = (TH1D*) f->Get("h_bJEU_measNom_C1");
  for(int ord : {3, 4}){
    const std::vector<double> p = jeuFitSpectrum(m, ord);
    TF1 g("g", [&](double *x, double *){ double L = std::log(x[0]/100.), s = 0., t = 1.; for(int k = 0; k <= ord; k++){ s += p[k]*t; t *= L; } return std::exp(s); }, 40., 520., 0);
    double chi = 0.; int n = 0;
    for(int j = 1; j <= m->GetNbinsX(); j++){ double a = m->GetBinLowEdge(j), b = m->GetXaxis()->GetBinUpEdge(j), c = m->GetBinContent(j), e = m->GetBinError(j); if(a < 50. - 1e-6 || c <= 0 || e <= 0) continue;
      const double v = g.Integral(a, b); chi += (c - v)*(c - v)/(e*e); n++; if(a > 149) printf("order %d  %.0f-%.0f data/fit %.2f\n", ord, a, b, c/v); }
    printf("order %d  chi2 %.1f / %d  (n par %zu)\n", ord, chi, n - ord - 1, p.size());
  }
}
