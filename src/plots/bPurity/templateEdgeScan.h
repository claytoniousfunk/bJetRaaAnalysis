#pragma once
// Shared row of the upper-fit-edge scan (2026-10-09): include AFTER the pp or PbPb
// fit header. For one window: purity and chi2/ndf at upper edges 3.0 .. 5.0 GeV
// (0.5 GeV steps, the PF fit binning) and at the nominal edge (light+c 0.98).
#include <cstdio>
const int NEdgeScan = 5; const double edgeScan[NEdgeScan] = {3.0, 3.5, 4.0, 4.5, 5.0};
inline void edgeScanRow(const char *tag, double lo, double hi, TH1D *d, const Tpl &t, double gsShift, double keep, TH1D **hp, TH1D **hc, int bin)
{
  TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + gsShift));
  const double eN = lightTailEdge(t);
  printf("%-4s %3.0f-%3.0f %6.0f  nom %.1f |", tag, lo, hi, d->Integral(), eN);
  for(int k = 0; k < NEdgeScan; k++){
    std::vector<TH1D*> v; FitRes r = fitNominal(d, b, t, fitLo, edgeScan[k], &v);
    double er, p = purityFull(r, v, 1, d, fitLo, edgeScan[k], &er); p *= keep; er *= keep;
    const double cn = r.ndf > 0 ? r.chi2/r.ndf : 0.;
    printf(" %.3f(%4.2f)%s", p, cn, fabs(edgeScan[k] - eN) < 1e-6 ? "*" : " ");
    if(hp){ hp[k]->SetBinContent(bin, p); hp[k]->SetBinError(bin, er); hc[k]->SetBinContent(bin, cn); }
  }
  printf("\n");
  delete b;
}
inline void edgeScanHeader(){ printf("purity (chi2/ndf) per upper fit edge [GeV]; * = the nominal edge (light+c 0.98)\nsys  window   Ndata  nominal |"); for(int k = 0; k < NEdgeScan; k++) printf("    %.1f      ", edgeScan[k]); printf("\n"); }
