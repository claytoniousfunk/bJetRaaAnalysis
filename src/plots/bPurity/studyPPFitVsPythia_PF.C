// Why does the pp PF b purity (and so the pp inclusive b fraction) not match
// PYTHIA? (2026-10-09 study, user.) Per jet-pT window, with the nominal fit:
//   A. PYTHIA bookkeeping from h_inclRecoJetPt[_inclRecoMuonTag_triggerOn]_flavor:
//      inclusive b fraction (b + bGS over ALL reco jets, incl. no-flavor x),
//      tagged b purity with x in the denominator vs the fit's truthB (x left out),
//      x share of tagged jets, b muon-tag frequency (tagged b / all b)
//   B. data purity (nominal fit) vs PYTHIA truth
//   C. ptRel shape, data vs the PYTHIA mix at the TRUTH and at the FITTED b
//      fraction (templates as the fit, per-window axis smearing): data/model in
//      ptRel ranges and chi2 over 0-5 GeV (outside the 0-3 GeV fit range too)
//   D. muon pT shape (not used by the fit), data vs the PYTHIA flavor mix at the
//      truth and the fitted b fraction: <pT_mu> and chi2/ndf over 15-80 GeV
//   E. unmatched (no gen muon) share of tagged light / c / b in PYTHIA
// Usage, from src/plots/bPurity/:  root -l -b -q studyPPFitVsPythia_PF.C
#include "RooMsgService.h"
#include "../../../headers/functions/caloJetBPurityFit_pp.h"

namespace spp {
double flavSum(TH2 *h, double lo, double hi, std::vector<int> fl){
  const int x1 = h->GetXaxis()->FindBin(lo + 1e-6), x2 = h->GetXaxis()->FindBin(hi - 1e-6); double s = 0;
  for(int f : fl){ int y = h->GetYaxis()->FindBin(f + 0.5 - 0.5 + 1e-3); s += h->Integral(x1, x2, y, y); }
  return s;
}
double allSum(TH2 *h, double lo, double hi){ return h->Integral(h->GetXaxis()->FindBin(lo + 1e-6), h->GetXaxis()->FindBin(hi - 1e-6), 0, h->GetNbinsY() + 1); }
TH1D* sumFl(TFile *f, const char *pat, std::vector<const char*> fls, double lo, double hi){
  TH1D *s = nullptr; for(auto fl : fls){ TH1D *p = projWin(f, Form(pat, fl), lo, hi); if(!p) return nullptr; if(!s) s = p; else { s->Add(p); delete p; } } return s;
}
double meanIn(TH1D *h, double a, double b){ double s = 0, w = 0; for(int i = h->FindBin(a + 1e-6); i <= h->FindBin(b - 1e-6); i++){ s += h->GetBinCenter(i)*h->GetBinContent(i); w += h->GetBinContent(i); } return w > 0 ? s/w : 0; }
// shape chi2 of data vs model (both normalized over [a,b]), data + model errors
double shapeChi2(TH1D *d, TH1D *m, double a, double b, int &ndf){
  const int i1 = d->FindBin(a + 1e-6), i2 = d->FindBin(b - 1e-6); const double nd = d->Integral(i1, i2), nm = m->Integral(i1, i2); double c = 0; ndf = 0;
  for(int i = i1; i <= i2; i++){ double e2 = pow(d->GetBinError(i)/nd, 2) + pow(m->GetBinError(i)/nm, 2); if(e2 <= 0) continue; c += pow(d->GetBinContent(i)/nd - m->GetBinContent(i)/nm, 2)/e2; ndf++; }
  ndf -= 1; return c;
}
} // namespace spp
using namespace spp;

// mcOverride: another PYTHIA template file (full path) in place of the collection's
void studyPPFitVsPythia_PF(const char *mcOverride = ""){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  if(mcOverride[0]){ mcPath = mcOverride; printf("templates: %s\n", gSystem->BaseName(mcPath)); }
  TFile *fD = TFile::Open(dataPath), *fM = TFile::Open(mcPath);
  TH2 *hAll = (TH2*) fM->Get("h_inclRecoJetPt_flavor"), *hTag = (TH2*) fM->Get("h_inclRecoJetPt_inclRecoMuonTag_triggerOn_flavor");
  if(!hAll || !hTag){ printf("ERROR: flavor histograms missing\n"); return; }
  const std::vector<int> B = {5, -5, 17}, X = {0};
  const double win[][2] = {{80,100},{100,120},{120,150},{150,200},{200,300}};
  const std::vector<const char*> flB = {"b", "bGS"}, flL = {"c", "u", "d", "s", "g"}, flLight = {"u", "d", "s", "g"};
  const char *mpPat = "h_mupt_recoJetPt_inclRecoMuonTag_triggerOn_%sJets_T0";

  printf("A/B. PYTHIA bookkeeping vs the data fit\n window | PYTHIA incl b frac | tag freq b | tagged x share | truth purity (fit def / incl x) | data fit purity  data/PYTHIA\n");
  for(auto &w : win){
    const double lo = w[0], hi = w[1];
    const double bAll = flavSum(hAll, lo, hi, B), nAll = allSum(hAll, lo, hi), bTag = flavSum(hTag, lo, hi, B), nTag = allSum(hTag, lo, hi), xTag = flavSum(hTag, lo, hi, X);
    TH1D *d = range05(projWin(fD, hName, lo, hi), "d"); Tpl t = buildTemplates(fM, lo, hi); TH1D *b = bWithGS(t, t.fGSnat); const double e = lightTailEdge(t);
    std::vector<TH1D*> v; FitRes r = fitNominal(d, b, t, fitLo, e, &v); const double p = purityFull(r, v, 1, d, fitLo, e);
    printf(" %3.0f-%-3.0f |      %.4f       |   %.4f   |     %.3f      |        %.3f / %.3f          |     %.3f        %.2f\n", lo, hi, bAll/nAll, bTag/bAll, xTag/nTag, t.truthB, bTag/nTag, p, p/t.truthB);
    delete d; delete b;
  }

  printf("\nC. ptRel shape: data / PYTHIA mix (normalized 0-5 GeV), at the truth and the fitted b fraction\n window  f_b      0-0.5  0.5-1  1-1.5  1.5-2  2-3   3-4   4-5  | chi2/ndf 0-5\n");
  for(auto &w : win){
    const double lo = w[0], hi = w[1];
    TH1D *d = range05(projWin(fD, hName, lo, hi), "d"); Tpl t = buildTemplates(fM, lo, hi); TH1D *b = bWithGS(t, t.fGSnat); const double e = lightTailEdge(t);
    std::vector<TH1D*> v; FitRes r = fitNominal(d, b, t, fitLo, e, &v); const double pf = purityFull(r, v, 1, d, fitLo, e);
    for(int k = 0; k < 2; k++){
      const double fb = k == 0 ? t.truthB : pf;
      TH1D *m = (TH1D*) b->Clone("m"); m->Scale(fb/m->Integral()); m->Add(t.lc, (1 - fb)/t.lc->Integral());
      const double nd = d->Integral(), nm = m->Integral();
      printf(" %3.0f-%-3.0f %s %.3f ", lo, hi, k == 0 ? "truth" : "fit  ", fb);
      const double rg[8] = {0, 0.5, 1, 1.5, 2, 3, 4, 5};
      for(int j = 0; j < 7; j++){ int i1 = d->FindBin(rg[j] + 1e-6), i2 = d->FindBin(rg[j+1] - 1e-6); double dn = d->Integral(i1, i2)/nd, mn = m->Integral(i1, i2)/nm; printf("  %5.3f", mn > 0 ? dn/mn : 0.); }
      int ndf; double c = shapeChi2(d, m, 0., 5., ndf); printf(" | %6.1f/%d\n", c, ndf); delete m;
    }
    delete d; delete b;
  }

  printf("\nD. muon pT shape (not in the fit): data vs PYTHIA flavor mix, 15-80 GeV\n window | <pT_mu> data  b  l+c | mix@truth <pT> chi2/ndf | mix@fit <pT> chi2/ndf | f_b preferred by <pT_mu>\n");
  for(auto &w : win){
    const double lo = w[0], hi = w[1];
    TH1D *d = projWin(fD, "h_mupt_recoJetPt_inclRecoMuonTag_triggerOn", lo, hi), *mb = sumFl(fM, mpPat, flB, lo, hi), *ml = sumFl(fM, mpPat, flL, lo, hi);
    if(!d || !mb || !ml) return;
    for(TH1D *h : {d, mb, ml}) h->Rebin(5);
    TH1D *dd = range05(projWin(fD, hName, lo, hi), "d"); Tpl t = buildTemplates(fM, lo, hi); TH1D *b = bWithGS(t, t.fGSnat); const double e = lightTailEdge(t);
    std::vector<TH1D*> v; FitRes r = fitNominal(dd, b, t, fitLo, e, &v); const double pf = purityFull(r, v, 1, dd, fitLo, e);
    const double mD = meanIn(d, 15, 80), mB = meanIn(mb, 15, 80), mL = meanIn(ml, 15, 80);
    printf(" %3.0f-%-3.0f |   %.2f  %.2f %.2f |", lo, hi, mD, mB, mL);
    for(double fb : {t.truthB, pf}){
      TH1D *m = (TH1D*) mb->Clone("mm"); m->Scale(fb/mb->Integral(mb->FindBin(15.001), mb->FindBin(79.999))); m->Add(ml, (1 - fb)/ml->Integral(ml->FindBin(15.001), ml->FindBin(79.999)));
      int ndf; double c = shapeChi2(d, m, 15., 80., ndf); printf("   %.2f  %6.1f/%d    |", meanIn(m, 15, 80), c, ndf); delete m;
    }
    printf("   %.3f\n", (mD - mL)/(mB - mL));
    delete d; delete mb; delete ml; delete dd; delete b;
  }

  printf("\nE. PYTHIA: share of tagged jets whose reco muon has no gen-muon match (fakes, punch-through), 0-5 GeV ptRel\n window    b      c      light(udsg)\n");
  for(auto &w : win){
    const double lo = w[0], hi = w[1]; printf(" %3.0f-%-3.0f", lo, hi);
    for(auto fls : {flB, std::vector<const char*>{"c"}, flLight}){
      TH1D *u = sumFl(fM, "h_muptrel_recoJetPt_unmatchedRecoMuonTag_triggerOn_%sJets_T0", fls, lo, hi), *a = sumFl(fM, "h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn_%sJets_T0", fls, lo, hi);
      printf("  %.3f", u && a && a->Integral() > 0 ? u->Integral()/a->Integral() : -1.); delete u; delete a;
    }
    printf("\n");
  }
}
