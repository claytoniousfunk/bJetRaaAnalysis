// "Optimal smear" of the PbPb PF light template from an MC CLOSURE FIT (2026-10-21,
// user's proposal). The nominal light template is pp PYTHIA light smeared by the axis
// sigma fitted to the PYTHIA+HYDJET b and c SHAPES (fitAxisSigmaFull,
// caloJetBPurityFit_PbPb.h); light never enters that fit. Here sigma_L is chosen so the
// fit returns the truth purity when the pp light stands in for the PYTHIA+HYDJET light:
//   pseudo-data  ASIMOV: f_b B + f_c C + f_l L_PH, per class and jet-pT window, where
//                B, C   = the fit's own stat-enhanced templates (b: DiJet + BJet + MuJet
//                         at the natural g->bb share, c: DiJet + MuJet; combinedShape),
//                L_PH   = the stat-enhanced PYTHIA+HYDJET light (DiJet + BJet + MuJet in
//                         5 GeV slices, lightShape), reco level, no extra smearing,
//                f_b,c,l = the DiJet truth fractions over 0-5 GeV (pThat-15 / -30 by
//                         window, as the nominal);
//                scaled to 1e6 entries, no fluctuation
//   fit          the nominal one (fitNominal: b + light+c at the DiJet c/light ratio, edge
//                fitEdgeFixed, PF binning fitBinPF), light = pp PYTHIA light smeared by
//                sigma_L (ppSmearedLight), no fake-ptRel component (none in MC)
//   sigma*       sigma_L where the fitted purity equals f_b, scan 0 .. 0.10 in 0.005,
//                linear interpolation. B and C are identical in pseudo-data and fit, so
//                the closure isolates the light: sigma* is the smearing at which the pp
//                light does for the purity what the P+H light does.
//   error        toys (default 40): L_PH fluctuated bin by bin within its errors (its
//                effective entries), sigma* refound; the RMS. The b and c statistics cancel.
// An earlier version used the real DiJet muon sample as pseudo-data: its b and c
// fluctuate independently of the templates, which swamped the light effect (sigma* moved
// by ~ +-0.015 window to window, and 7 of 20 windows did not close at any sigma_L).
// Printed per class / window: truth f_b; the b + c sigma and the Asimov purity bias it
// gives (the nominal light template's effect on the purity, light statistics aside);
// sigma* +- toy RMS; the DATA purity nominal and with the light at sigma*.
// Figure: figures/bPurity/PFJets_PbPb/lightSigmaClosure/lightSigmaClosure[_bin..].pdf
//   page 1 sigma vs jet pT per class (b + c shape fit vs closure sigma*), page 2 the
//   Asimov purity bias of the nominal light vs jet pT, page 3 data purity nominal vs at
//   sigma*. Classes peripheral to central.
// Usage, from src/plots/bPurity/:  root -l -b -q 'studyLightSigmaClosure_PF_PbPb.C(3.0, 0.5)'
//   args: fit edge (nominal 3), PF fit bin width (nominal 0.5), number of toys (40)
#include "RooMsgService.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TRandom3.h"
#include "TGaxis.h"
#include "TGraphErrors.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"

namespace lsc {
const double win[][2] = {{80,100},{100,120},{120,150},{150,200},{200,300}};
const int nWin = 5;
const int nS = 21;   // sigma_L = 0 .. 0.10 in 0.005
const char *outDir = "../../../figures/bPurity/PFJets_PbPb/lightSigmaClosure";
int uid = 0;
// first crossing of y(x) = target, linear between scan points; -1 if none
double crossing(const double *x, const double *y, int n, double target){
  for(int i = 0; i + 1 < n; i++){ const double a = y[i] - target, b = y[i+1] - target; if(a == 0.) return x[i]; if(a*b < 0.) return x[i] + (x[i+1] - x[i])*a/(a - b); }
  return -1.;
}
// unit-area copy
TH1D* unit(TH1D *h, const char *name){ TH1D *u = (TH1D*) h->Clone(name); u->SetDirectory(nullptr); u->Scale(1./u->Integral()); return u; }
}
using namespace lsc;

void studyLightSigmaClosure_PF_PbPb(double fitEdge = 3.0, double fitBin = 0.5, int nToy = 40){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL); initPlotStyle(); gStyle->SetEndErrorSize(0);
  fitEdgeFixed = fitEdge; setFitBinPF(fitBin);
  if(lightSource != kLightSmearedPP){ printf("ERROR: the nominal light source is not the smeared pp light\n"); return; }
  TFile *fD = TFile::Open(dataPathPbPb); PHFiles ph;
  if(!fD || !openPH(ph)){ printf("ERROR: inputs\n"); return; }
  gSystem->mkdir(outDir, kTRUE);
  TRandom3 rnd(20261021);
  printf("fit range 0-%.1f GeV; Asimov pseudo-data f_b B + f_c C + f_l L_PH (B, C = the fit's templates); light template = pp light at sigma_L; %d toys\n", lightTailEdge(Tpl()), nToy);

  double sg[nS]; for(int i = 0; i < nS; i++) sg[i] = 0.005*i;
  double sBC[NCls][nWin], eBC[NCls][nWin], sOpt[NCls][nWin], eOpt[NCls][nWin], truth[NCls][nWin], bias[NCls][nWin], lNeff[NCls][nWin];
  double pD0[NCls][nWin], ePD0[NCls][nWin], pDS[NCls][nWin], ePDS[NCls][nWin]; bool ok[NCls][nWin];
  for(int c = 0; c < nCls; c++){
    printf("\n%s  window  truth | P+H light Neff | b+c sigma        Asimov purity bias | sigma* +- toy RMS (toys closing) | DATA nominal   at sigma*\n", clsName[c]);
    for(int k = 0; k < nWin; k++){
      const double lo = win[k][0], hi = win[k][1]; ok[c][k] = false;
      delete activeFakeTpl; activeFakeTpl = nullptr;   // MC: no fake-ptRel component
      double lLo, lHi; Tpl t = buildTemplatesPbPb(ph, c, lo, hi, 1.0, 0, lightNeffMinNominal, &lLo, &lHi);
      const AxisSigmaFit af = fitAxisSigmaFull(ph, c, lo, hi);
      TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + bGSShiftNominal())); const double e = lightTailEdge(t);
      // DiJet truth fractions (over 0-5 GeV) and the c/light ratio the fit uses
      TFile *fDJ = phFile(ph, kDiJet, lo);
      TH1D *nB = tplOneSample(fDJ, {"b", "bGS"}, c, lo, hi, 0), *nC = tplOneSample(fDJ, {"c"}, c, lo, hi, 0), *nL = tplOneSample(fDJ, {"u", "d", "s", "g"}, c, lo, hi, 0);
      const double IB = nB->Integral(), IC = nC->Integral(), IL = nL->Integral(), IT = IB + IC + IL; delete nB; delete nC; delete nL;
      if(IT <= 0.){ delete b; continue; }
      const double fb = IB/IT, fc = IC/IT, fl = IL/IT;
      TH1D *cW = tplOneSample(fDJ, {"c"}, c, lLo, lHi, 0), *lW = tplOneSample(fDJ, {"u", "d", "s", "g"}, c, lLo, lHi, 0);
      const double rCL = lW->Integral() > 0. ? cW->Integral()/lW->Integral() : 0.; delete cW; delete lW;
      double ne = 0.; TH1D *lPHraw = lightShape(ph, c, lo, hi, 0, ne);
      if(!lPHraw || ne <= 0.){ delete b; continue; }
      TH1D *LPH = range05(lPHraw, Form("lph%d", uid++)); delete lPHraw;
      TH1D *Bu = unit(b, Form("bu%d", uid++)), *Cu = unit(t.c, Form("cu%d", uid++));
      // the light and light+c templates on the sigma grid (shared by every fit of this window)
      TH1D *lG[nS], *lcG[nS];
      for(int i = 0; i < nS; i++){ lG[i] = ppSmearedLight(lo, hi, sg[i]); lG[i]->Scale(1./lG[i]->Integral());
        lcG[i] = (TH1D*) lG[i]->Clone(Form("lcg%d", uid++)); lcG[i]->Add(t.c, rCL); lcG[i]->Scale(1./lcG[i]->Integral()); }
      auto fitWith = [&](TH1D *data, TH1D *l, TH1D *lc, double *err){ Tpl tx = t; tx.l = l; tx.lc = lc; std::vector<TH1D*> v;
        FitRes r = fitNominal(data, b, tx, fitLo, e, &v); return purityFull(r, v, 1, data, fitLo, e, err); };
      auto asimov = [&](TH1D *L){ TH1D *a = (TH1D*) Bu->Clone(Form("as%d", uid++)); a->SetDirectory(nullptr); a->Scale(fb); a->Add(Cu, fc);
        TH1D *Lu = unit(L, Form("lu%d", uid++)); a->Add(Lu, fl); delete Lu; a->Scale(1e6/a->Integral());
        for(int i = 1; i <= a->GetNbinsX(); i++) a->SetBinError(i, sqrt(TMath::Max(a->GetBinContent(i), 0.))); return a; };
      auto sigmaStar = [&](TH1D *pd){ double y[nS], er; for(int i = 0; i < nS; i++) y[i] = fitWith(pd, lG[i], lcG[i], &er); return crossing(sg, y, nS, fb); };
      // nominal Asimov
      TH1D *pd = asimov(LPH);
      const double s0 = sigmaStar(pd);
      double er; TH1D *lBC = ppSmearedLight(lo, hi, af.sigma); lBC->Scale(1./lBC->Integral()); TH1D *lcBC = (TH1D*) lBC->Clone(Form("lcbc%d", uid++)); lcBC->Add(t.c, rCL); lcBC->Scale(1./lcBC->Integral());
      const double pBC = fitWith(pd, lBC, lcBC, &er);
      // toys: L_PH within its statistics
      double s1 = 0., s2 = 0.; int nOk = 0;
      for(int it = 0; it < nToy; it++){
        TH1D *Lt = (TH1D*) LPH->Clone(Form("lt%d", uid++)); Lt->SetDirectory(nullptr);
        for(int i = 1; i <= Lt->GetNbinsX(); i++) Lt->SetBinContent(i, TMath::Max(0., rnd.Gaus(LPH->GetBinContent(i), LPH->GetBinError(i))));
        TH1D *pt = asimov(Lt); const double st = sigmaStar(pt);
        if(st >= 0.){ s1 += st; s2 += st*st; nOk++; }
        delete Lt; delete pt;
      }
      const double rms = nOk > 1 ? sqrt(TMath::Max(s2/nOk - pow(s1/nOk, 2), 0.)) : 0.;
      truth[c][k] = fb; sBC[c][k] = af.sigma; eBC[c][k] = af.err; sOpt[c][k] = s0; eOpt[c][k] = rms; bias[c][k] = pBC - fb; lNeff[c][k] = ne;
      // DATA: nominal, and the light at sigma*
      TH1D *d = dataWin(fD, c, lo, hi);
      if(d && fittable(d)){
        { std::vector<TH1D*> v; FitRes r = fitNominal(d, b, t, fitLo, e, &v); pD0[c][k] = purityFull(r, v, 1, d, fitLo, e, &ePD0[c][k])*fakeKeepFrac(); ePD0[c][k] *= fakeKeepFrac(); }
        if(s0 >= 0.){ TH1D *ls = ppSmearedLight(lo, hi, s0); ls->Scale(1./ls->Integral()); TH1D *lcs = (TH1D*) ls->Clone(Form("lcs%d", uid++)); lcs->Add(t.c, rCL); lcs->Scale(1./lcs->Integral());
          pDS[c][k] = fitWith(d, ls, lcs, &ePDS[c][k])*fakeKeepFrac(); ePDS[c][k] *= fakeKeepFrac(); delete ls; delete lcs; }
        else { pDS[c][k] = pD0[c][k]; ePDS[c][k] = 0.; }
      } else { pD0[c][k] = pDS[c][k] = 0.; ePD0[c][k] = ePDS[c][k] = 0.; }
      ok[c][k] = true;
      printf("        %3.0f-%-3.0f %.3f | %6.0f         | %.4f+-%.4f   %+.3f              | %s (%2d/%d)   | %.3f+-%.3f   %.3f+-%.3f\n", lo, hi, fb, ne, af.sigma, af.err, bias[c][k],
             s0 >= 0 ? Form("%.4f +- %.4f", s0, rms) : (fitWith(pd, lG[0], lcG[0], &er) < fb ? "none, < 0      " : "none, > 0.10   "), nOk, nToy,
             pD0[c][k], ePD0[c][k], pDS[c][k], ePDS[c][k]);
      for(int i = 0; i < nS; i++){ delete lG[i]; delete lcG[i]; }
      delete pd; delete lBC; delete lcBC; delete LPH; delete Bu; delete Cu; delete b; delete d;
    }
  }

  // ---------------- figures
  const int order[NCls] = {3, 2, 1, 0};   // peripheral to central
  const TString pdf = Form("%s/lightSigmaClosure%s.pdf", outDir, fitBinTag().Data());
  TGaxis::SetMaxDigits(4);   // plain decimals on these small axes (initPlotStyle sets 3)
  TCanvas *cv = new TCanvas("cvLS", "", 1600, 520);
  const char *ttl[3] = {"axis smearing of the light template: b + c shape fit vs the closure #sigma*",
                        "PYTHIA+HYDJET Asimov closure: purity bias of the nominal light template (fit #minus truth)",
                        "data b purity: nominal light template vs the light at the closure #sigma*"};
  for(int page = 0; page < 3; page++){
    cv->Clear(); const double x0 = 0.06, wP = (1. - x0 - 0.01)/nCls;
    for(int col = 0; col < nCls; col++){
      const int c = order[col]; const double xl = x0 + col*wP - (col == 0 ? x0 : 0.), xh = x0 + (col+1)*wP;
      cv->cd(); TPad *p = new TPad(Form("pls%d_%d", col, uid++), "", xl, 0., xh, 0.87); p->SetLeftMargin(col == 0 ? x0/(xh - xl) + 0.14 : 0.02); p->SetRightMargin(0.02); p->SetBottomMargin(0.15); p->SetTopMargin(0.03); p->Draw(); p->cd();
      double x[nWin], ex[nWin], y1[nWin], e1[nWin], y2[nWin], e2[nWin]; int n1 = 0, n2 = 0; double x2[nWin], ex2[nWin];
      for(int k = 0; k < nWin; k++){ if(!ok[c][k]) continue; const double xc = 0.5*(win[k][0] + win[k][1]), xw = 0.5*(win[k][1] - win[k][0]);
        if(page == 0){ x[n1] = xc; ex[n1] = xw; y1[n1] = sBC[c][k]; e1[n1] = eBC[c][k]; n1++; if(sOpt[c][k] >= 0.){ x2[n2] = xc; ex2[n2] = xw; y2[n2] = sOpt[c][k]; e2[n2] = eOpt[c][k]; n2++; } }
        else if(page == 1){ x[n1] = xc; ex[n1] = xw; y1[n1] = bias[c][k]; e1[n1] = 0.; n1++; }
        else { x[n1] = xc; ex[n1] = xw; y1[n1] = pD0[c][k]; e1[n1] = ePD0[c][k]; n1++; x2[n2] = xc; ex2[n2] = xw; y2[n2] = pDS[c][k]; e2[n2] = ePDS[c][k]; n2++; } }
      TH1D *fr = new TH1D(Form("frls%d", uid++), "", 1, 80, 300); fr->SetStats(0);
      if(page == 0){ fr->SetMinimum(0.); fr->SetMaximum(0.04); fr->GetYaxis()->SetTitle(col == 0 ? "axis smearing #sigma" : ""); }
      else if(page == 1){ fr->SetMinimum(-0.08); fr->SetMaximum(0.08); fr->GetYaxis()->SetTitle(col == 0 ? "purity: fit #minus truth" : ""); }
      else { fr->SetMinimum(0.2); fr->SetMaximum(0.9); fr->GetYaxis()->SetTitle(col == 0 ? "data b purity" : ""); }
      fr->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]"); fr->GetXaxis()->SetTitleSize(0.06); fr->GetXaxis()->SetLabelSize(0.055);
      fr->GetYaxis()->SetTitleSize(0.065); fr->GetYaxis()->SetTitleOffset(1.3); fr->GetYaxis()->SetLabelSize(col == 0 ? 0.055 : 0.); fr->Draw("axis");
      if(page == 1){ TLine *z = new TLine(80, 0, 300, 0); z->SetLineStyle(2); z->SetLineColor(kGray+2); z->Draw(); }
      auto gr = [&](int n, double *xx, double *exx, double *yy, double *eyy, const char *hex, int mk){ TGraphErrors *g = new TGraphErrors(n, xx, yy, exx, eyy); int col_ = TColor::GetColor(hex);
        g->SetLineColor(col_); g->SetMarkerColor(col_); g->SetMarkerStyle(mk); g->SetMarkerSize(1.5); g->SetLineWidth(3); g->Draw("pz same"); return g; };
      if(page == 1) gr(n1, x, ex, y1, e1, hexCorrected, markFilledCircle);
      else { gr(n1, x, ex, y1, e1, hexMC, markOpenSquare); if(n2 > 0) gr(n2, x2, ex2, y2, e2, hexCorrected, markFilledCircle); }
      TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.07); tx.SetTextAlign(33); tx.DrawLatex(0.95, 0.95, clsName[c]);
    }
    cv->cd(); TLatex hd; hd.SetNDC(); hd.SetTextFont(42); hd.SetTextSize(0.036); hd.SetTextAlign(13); hd.DrawLatex(0.01, 0.99, Form("PbPb 5.02 TeV, PF jets: %s", ttl[page]));
    TH1D *k0 = new TH1D(Form("k0_%d", uid++), "", 1, 0, 1), *k1 = new TH1D(Form("k1_%d", uid++), "", 1, 0, 1); styleH(k0, hexMC, markOpenSquare, 1.5); styleH(k1, hexCorrected, markFilledCircle, 1.5);
    TLegend *lg = makeLegend(0.35, 0.875, 0.99, 0.94, 0.034); lg->SetNColumns(2);
    if(page == 0){ lg->AddEntry(k0, "#sigma, b + c shape fit (nominal)", "pe"); lg->AddEntry(k1, "#sigma*, MC closure (toy RMS)", "pe"); }
    else if(page == 1){ lg->AddEntry(k1, "nominal light (b + c #sigma), Asimov", "p"); }
    else { lg->AddEntry(k0, "nominal (b + c #sigma)", "pe"); lg->AddEntry(k1, "light at #sigma*", "pe"); }
    lg->Draw();
    cv->Print(pdf + (page == 0 ? "(" : (page == 2 ? ")" : "")));
  }
  const TString tmp = pdf + ".crop.pdf";
  if(gSystem->Exec(Form("pdfcrop --margins 8 %s %s > /dev/null 2>&1", pdf.Data(), tmp.Data())) == 0) gSystem->Rename(tmp, pdf);
}
