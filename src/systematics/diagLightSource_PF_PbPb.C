// scratch diagnostic (2026-10-08): b-purity fit per class / window with the
// smeared-pp light (nominal) and the PYTHIA+HYDJET light, with template stats
#include "RooMsgService.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/caloJetBPurityFit_PbPb.h"
double meanIn(TH1D *h, double hi){ double s = 0, w = 0; for(int i = 1; i <= h->GetNbinsX(); i++){ double x = h->GetBinCenter(i); if(x > hi) break; s += x*h->GetBinContent(i); w += h->GetBinContent(i); } return w > 0 ? s/w : 0; }
double neffOf(TH1D *h){ double a = 0, b = 0; for(int i = 1; i <= h->GetNbinsX(); i++){ a += h->GetBinContent(i); b += pow(h->GetBinError(i), 2); } return b > 0 ? a*a/b : 0; }
void diagLightSource_PF_PbPb(){
  setJetCollection("PFJets");
  RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL);
  TFile *fD = TFile::Open(dataPathPbPb); PHFiles ph; if(!openPH(ph)) return;
  TFile *fpp = TFile::Open(ppMCPathPFJets);
  const double W[4][2] = {{80,100},{120,150},{150,200},{200,300}};
  printf("class  window   Ndata  fake%%  MCtruthB | smeared-pp light: sigma  NeffPP  hiEdge  purity  chi2/ndf  <l> | PH light: NeffPH  hiEdge  purity  chi2/ndf  <l> | <data> <b>\n");
  for(int c = 0; c < 4; c++) for(auto &w : W){
    const double lo = w[0], hi = w[1];
    TH1D *d = dataWin(fD, c, lo, hi); if(!d || !fittable(d)){ printf("%s %3.0f-%3.0f not fittable\n", clsTag[c], lo, hi); continue; }
    const double keep = fakeKeepFrac();
    // smeared pp light
    lightSource = kLightSmearedPP;
    AxisSigmaFit sf = fitAxisSigmaFull(ph, c, lo, hi);
    Tpl tS = buildTemplatesPbPb(ph, c, lo, hi);
    double hS = lightTailEdge(tS);
    TH1D *bS = bWithGS(tS, TMath::Min(1., tS.fGSnat + bGSShiftNominal()));
    std::vector<TH1D*> vS; FitRes rS = fitNominal(d, bS, tS, fitLo, hS, &vS); double pS = purityFull(rS, vS, 1, d, fitLo, hS)*keep;
    double nPP = 0; { TH1D *s = nullptr; for(const char *fl : {"u","d","s","g"}){ TH1D *p = projWin(fpp, Form("%s_%sJets_T0", hNamePbPb, fl), lo, hi); if(!s) s = p; else { s->Add(p); delete p; } } nPP = neffOf(s); delete s; }
    // PYTHIA+HYDJET light, own window
    lightSource = kLightPH;
    Tpl tP = buildTemplatesPbPb(ph, c, lo, hi);
    double hP = lightTailEdge(tP), nPH; delete lightShape(ph, c, lo, hi, 0, nPH);
    TH1D *bP = bWithGS(tP, TMath::Min(1., tP.fGSnat + bGSShiftNominal()));
    std::vector<TH1D*> vP; FitRes rP = fitNominal(d, bP, tP, fitLo, hP, &vP); double pP = purityFull(rP, vP, 1, d, fitLo, hP)*keep;
    lightSource = kLightSmearedPP;
    printf("%-5s %3.0f-%3.0f  %5.0f  %4.1f   %.3f   |   %.4f  %7.0f  %.1f   %.3f   %5.1f/%-3d  %.2f |  %7.1f   %.1f   %.3f   %5.1f/%-3d  %.2f | %.2f  %.2f\n",
           clsTag[c], lo, hi, d->Integral(), 100*(1 - keep), tS.truthB, sf.sigma, nPP, hS, pS, rS.chi2, rS.ndf, meanIn(tS.l, hS),
           nPH, hP, pP, rP.chi2, rP.ndf, meanIn(tP.l, hP), meanIn(d, hS), meanIn(bS, hS));
  }
}
