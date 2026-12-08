// Extra jet-axis smearing of the PYTHIA+HYDJET templates in PbPb, tuned on the
// muon-jet DeltaR (2026-10-09). The PbPb counterpart of plotAxisSmearTune_caloJets_pp.C.
//
// Why: in central PbPb the ptRel fit cannot tell more underlying-event axis
// smearing from more b jets (the degeneracy); with no extra smearing the central
// purity at 80-120 GeV comes out 0.70-0.74 against 0.55-0.62 in pp and peripheral,
// and a ptRel-only chi2 mildly prefers ~0.01 of extra smearing there. DeltR(muon,
// jet axis) responds to the axis smearing directly and only weakly to the flavor
// mix, so it measures the smearing independently of the purity.
//
// Per class and jet-pT window, for extra sigma on a grid (0 .. 0.03):
//   MC     PYTHIA+HYDJET muon-jet DeltaR per flavor (h_muJetDr_recoJetPt_<fl>Jets_C<sl>T0,
//          DiJet + BJet + MuJet, each sample unit-normalised and weighted by its
//          effective entries, slices summed over the class), smeared by sigma
//          (isotropic Gaussian offset of the axis in eta and phi -- sampled exactly,
//          smearDR as in the pp macro), b (+ g->bb, natural share) and light+c
//          (c at its MC share of light+c) mixed at the purity the ptRel fit gives
//          WITH THE SAME extra sigma (interpolated from a coarse grid of fits)
//   data   h_muJetDr_recoJetPt_C<sl> (filled with the tagged-jet ptRel histogram,
//          same selection), slices summed
//   chi2   shape chi2 over DeltaR < 0.30 (the 0.4 tag cone edge left out), both
//          normalised there, both errors
// sigma = parabola minimum of chi2(sigma); its error from Delta chi2 = 1.
//   fakes  the mixed-event fake muon-jet pairs, T2 (h_injMuonDR_donorJetPt_inject)
//          + T3 (h_fastJetMuonDR_fastJetPt_PF_bkgSub_RC), normalised per triggered
//          event exactly as dataWin() does for the ptRel fit, a FIXED component;
//          b at the fitted purity (b / all tagged jets), light+c the rest
//   chi2   Baker-Cousins Poisson chi2 over DeltaR < 0.30 (model scaled to the data
//          count there), so sparse windows with empty bins are handled
// (Before 2026-10-09 v2: no fake component and a Gaussian shape chi2 that blew up
// on empty data bins -- peripheral and high-pT windows read 0.02 of smearing.)
//
// Output: rootFiles/bPurityResults/axisSmear_dR_PF_PbPb.root (h_sigmaExtra_<cls>, chi2 curves)
//         figures/bPurity/PFJets_PbPb/axisSmear_dR/{sigmaVsJetPt,chi2VsSigma}.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q tuneAxisSmear_dR_PF_PbPb.C
#include "RooMsgService.h"
#include "TRandom3.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/functions/caloJetBPurityFit_PbPb.h"

namespace tad {
const int NSample = 400;
const int dRRebin = 2;            // 0.005 -> 0.01
const double dRCmpMax = 0.30;
const int NSig = 13; const double sigStep = 0.0025;   // 0 .. 0.03
const int NSigFit = 5; const double sigFit[NSigFit] = {0., 0.005, 0.010, 0.020, 0.030};   // ptRel-fit purities, interpolated between
const std::vector<std::pair<double,double>> W = {{80,100},{100,120},{120,150},{150,200},{200,300}};
struct UnitDraws { double u[NSample], th[NSample], z1[NSample], z2[NSample]; };
UnitDraws makeDraws(){ UnitDraws d; TRandom3 r(4357); for(int s = 0; s < NSample; s++){ d.u[s] = r.Uniform(); d.th[s] = r.Uniform(0., TMath::TwoPi()); d.z1[s] = r.Gaus(); d.z2[s] = r.Gaus(); } return d; }
TH1D* smearDR(TH1D *h, double sigma, const UnitDraws &d, const char *name){
  TH1D *o = (TH1D*) h->Clone(name); o->Reset(); o->SetDirectory(nullptr);
  TH1D *e2 = (TH1D*) h->Clone(Form("%s_e2", name)); e2->Reset();
  for(int i = 1; i <= h->GetNbinsX(); i++){
    double w = h->GetBinContent(i); if(w <= 0.) continue;
    double rel = h->GetBinError(i)/w, lo = h->GetXaxis()->GetBinLowEdge(i), wd = h->GetXaxis()->GetBinWidth(i);
    for(int s = 0; s < NSample; s++){
      double r = lo + d.u[s]*wd, x = r*cos(d.th[s]) + sigma*d.z1[s], y = r*sin(d.th[s]) + sigma*d.z2[s];
      int j = o->FindBin(sqrt(x*x + y*y)); o->AddBinContent(j, w/NSample); e2->AddBinContent(j, pow(rel*w/NSample, 2)*NSample);
    }
  }
  for(int j = 1; j <= o->GetNbinsX(); j++) o->SetBinError(j, sqrt(e2->GetBinContent(j)));
  delete e2; return o;
}
// class-summed DeltaR projection of one file / name format, window [lo, hi]
TH1D* dRCls(TFile *f, const char *fmt, int c, double lo, double hi, const char *tag){
  TH1D *s = nullptr;
  // ultraFine files: sum the class's 5% slices; nominal-class files (the PYTHIA+HYDJET
  // templates): the class itself, C<c+1> -- as projWinCls in caloJetBPurityFit_PbPb.h
  const bool ultra = TString(f->GetName()).Contains("ultraFineCentBins");
  const int s0 = ultra ? clsSlice[c][0] : c + 1, s1 = ultra ? clsSlice[c][1] : c + 1;
  for(int sl = s0; sl <= s1; sl++){
    TH2D *H = nullptr; f->GetObject(Form(fmt, sl), H); if(!H) continue;
    TH1D *p = H->ProjectionX(Form("%s_%d", tag, uidP++), H->GetYaxis()->FindBin(lo + 1e-6), H->GetYaxis()->FindBin(hi - 1e-6));
    p->SetDirectory(nullptr); if(!s) s = p; else { s->Add(p); delete p; }
  }
  if(s) s->Rebin(dRRebin);
  return s;
}
double neff(TH1D *h){ double a = 0, b = 0; for(int i = 1; i <= h->GetNbinsX(); i++){ a += h->GetBinContent(i); b += pow(h->GetBinError(i), 2); } return b > 0 ? a*a/b : 0; }
// PYTHIA+HYDJET DeltaR for a flavor list, samples combined by effective entries
TH1D* dRMC(const PHFiles &ph, std::vector<int> samples, std::vector<const char*> fls, int c, double lo, double hi){
  TH1D *out = nullptr; double nTot = 0.;
  for(int s : samples){
    TH1D *h = nullptr;
    for(const char *fl : fls){ TH1D *p = dRCls(phFile(ph, s, lo), Form("h_muJetDr_recoJetPt_%sJets_C%%dT0", fl), c, lo, hi, "mcdr"); if(!p) continue; if(!h) h = p; else { h->Add(p); delete p; } }
    if(!h || h->Integral() <= 0.) { delete h; continue; }
    const double ne = neff(h); h->Scale(ne/h->Integral()); nTot += ne;
    if(!out) out = h; else { out->Add(h); delete h; }
  }
  if(out && nTot > 0.) out->Scale(1./nTot);
  return out;
}
// Baker-Cousins Poisson chi2 of the data counts against the model scaled to the
// data's count over DeltaR < dRCmpMax (a shape test that handles empty data bins)
double bcChi2DR(TH1D *d, TH1D *m){
  const int n = d->FindBin(dRCmpMax - 1e-6);
  const double nd = d->Integral(1, n), nm = m->Integral(1, n); if(nd <= 0. || nm <= 0.) return 0.;
  double c2 = 0.;
  for(int i = 1; i <= n; i++){ const double di = d->GetBinContent(i), mi = TMath::Max(1e-9, m->GetBinContent(i)*nd/nm);
    c2 += 2.*(mi - di + (di > 0. ? di*log(di/mi) : 0.)); }
  return c2;
}
double shapeChi2DR(TH1D *a, TH1D *b){
  const int n = a->FindBin(dRCmpMax - 1e-6);
  const double na = a->Integral(1, n), nb = b->Integral(1, n); double c2 = 0.;
  for(int i = 1; i <= n; i++){ double x = a->GetBinContent(i)/na, y = b->GetBinContent(i)/nb, e2 = pow(a->GetBinError(i)/na, 2) + pow(b->GetBinError(i)/nb, 2);
    if(e2 > 0.) c2 += (x - y)*(x - y)/e2; }
  return c2;
}
} // namespace tad
using namespace tad;

void tuneAxisSmear_dR_PF_PbPb(){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL); initPlotStyle();
  TFile *fD = TFile::Open(dataPathPbPb), *fF = TFile::Open(fakePtRelPathPF); PHFiles ph; if(!fD || !fF || !openPH(ph)){ printf("ERROR: inputs\n"); return; }
  const UnitDraws ud = makeDraws();
  const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  gSystem->mkdir(Form("%s/rootFiles/bPurityResults", base), true); gSystem->mkdir(Form("%s/figures/bPurity/PFJets_PbPb/axisSmear_dR", base), true);
  TFile *out = TFile::Open(Form("%s/rootFiles/bPurityResults/axisSmear_dR_PF_PbPb.root", base), "RECREATE");
  const double ed[6] = {80, 100, 120, 150, 200, 300};
  TH1D *hSig[NCls], *hPur[NCls], *hPur0[NCls];
  std::vector<std::vector<std::vector<double>>> chiAll(NCls);
  for(int c = 0; c < NCls; c++){
    hSig[c]  = new TH1D(Form("h_sigmaExtra_%s", clsTag[c]), ";jet p_{T} [GeV];extra axis #sigma (DeltaR tune)", 5, ed); hSig[c]->SetDirectory(nullptr);
    hPur[c]  = new TH1D(Form("h_bPurity_dRTuned_%s", clsTag[c]), ";jet p_{T} [GeV];b purity at the DeltaR-tuned #sigma", 5, ed); hPur[c]->SetDirectory(nullptr);
    hPur0[c] = new TH1D(Form("h_bPurity_noExtra_%s", clsTag[c]), ";jet p_{T} [GeV];b purity, no extra #sigma", 5, ed); hPur0[c]->SetDirectory(nullptr);
    printf("\n===== PbPb %s =====\n  window   data  | best sigma (+- dchi2=1)  chi2min/ndf  chi2(0)  | purity: no extra -> tuned\n", clsName[c]);
    for(size_t iw = 0; iw < W.size(); iw++){
      const double lo = W[iw].first, hi = W[iw].second;
      TH1D *dd = dRCls(fD, "h_muJetDr_recoJetPt_C%d", c, lo, hi, "ddr");
      TH1D *d05 = dataWin(fD, c, lo, hi);
      if(!dd || !d05 || !fittable(d05)){ printf("  %3.0f-%3.0f not fittable\n", lo, hi); chiAll[c].push_back({}); continue; }
      // purity vs extra sigma (ptRel fit), coarse grid
      double pf[NSigFit], cS = 0.;
      for(int k = 0; k < NSigFit; k++){ axisSigmaExtraPbPbPF = sigFit[k];
        Tpl t = buildTemplatesPbPb(ph, c, lo, hi); const double e = lightTailEdge(t); if(k == 0) cS = cShareOfLC(t);
        TH1D *b = bWithGS(t, TMath::Min(1., t.fGSnat + bGSShiftNominal())); std::vector<TH1D*> v; FitRes r = fitNominal(d05, b, t, fitLo, e, &v);
        pf[k] = purityFull(r, v, 1, d05, fitLo, e); delete b; }
      axisSigmaExtraPbPbPF = 0.;
      auto purAt = [&](double s){ if(s >= sigFit[NSigFit-1]) return pf[NSigFit-1]; int k = 0; while(sigFit[k+1] < s) k++; const double f = (s - sigFit[k])/(sigFit[k+1] - sigFit[k]); return pf[k] + f*(pf[k+1] - pf[k]); };
      // MC DeltaR per flavor group (unsmeared PH; the extra sigma is applied here)
      TH1D *mb = dRMC(ph, {kDiJet, kBJet, kMuJet}, {"b", "bGS"}, c, lo, hi), *mc = dRMC(ph, {kDiJet, kMuJet}, {"c"}, c, lo, hi), *ml = dRMC(ph, {kDiJet, kBJet, kMuJet}, {"u", "d", "s", "g"}, c, lo, hi);
      if(!mb || !mc || !ml){ printf("  %3.0f-%3.0f MC DeltaR missing\n", lo, hi); chiAll[c].push_back({}); continue; }
      // fake muon-jet pairs in DeltaR, counts, normalised as dataWin() (T2 per event, T3 per triggered event)
      const double nTrigD = classEvents(fD, "h_vz_triggerOn", c), nAllF = classEvents(fF, "h_vz", c), nTrigF = classEvents(fF, "h_vz_triggerOn", c);
      TH1D *fk = dRCls(fF, "h_injMuonDR_donorJetPt_inject_C%d", c, lo, hi, "fk2"), *fk3 = dRCls(fF, "h_fastJetMuonDR_fastJetPt_PF_bkgSub_RC_C%d", c, lo, hi, "fk3");
      fk->Scale(nTrigD/nAllF); fk3->Scale(nTrigD/nTrigF); fk->Add(fk3); delete fk3;
      for(int i = 0; i <= fk->GetNbinsX() + 1; i++) if(fk->GetBinContent(i) < 0.) fk->SetBinContent(i, 0.);
      const double nData = dd->Integral(), phi = TMath::Min(0.5, fk->Integral()/nData);
      std::vector<double> chi(NSig);
      for(int k = 0; k < NSig; k++){
        const double s = k*sigStep, fb = TMath::Min(purAt(s), 1. - phi);
        TH1D *bs = smearDR(mb, s, ud, "bs"), *cs = smearDR(mc, s, ud, "cs"), *ls = smearDR(ml, s, ud, "ls");
        // shares of ALL tagged jets: b (the fitted purity), fakes (fixed), light+c the rest
        bs->Scale(fb*nData/bs->Integral()); cs->Scale((1. - fb - phi)*cS*nData/cs->Integral()); ls->Scale((1. - fb - phi)*(1. - cS)*nData/ls->Integral());
        bs->Add(cs); bs->Add(ls); bs->Add(fk);
        chi[k] = bcChi2DR(dd, bs);
        delete bs; delete cs; delete ls;
      }
      delete fk;
      chiAll[c].push_back(chi);
      int km = 0; for(int k = 1; k < NSig; k++) if(chi[k] < chi[km]) km = k;
      double sBest = km*sigStep, eS = sigStep;
      if(km > 0 && km < NSig - 1){ const double a = chi[km-1], b0 = chi[km], cc = chi[km+1], den = a - 2.*b0 + cc;
        if(den > 0.){ sBest = (km + 0.5*(a - cc)/den)*sigStep; eS = sigStep*sqrt(2./den); } }
      else if(km == 0 && chi[1] > chi[0]){ eS = sigStep*sqrt(1./TMath::Max(chi[1] - chi[0], 1e-6)); }
      const int ndf = dd->FindBin(dRCmpMax - 1e-6) - 1;
      hSig[c]->SetBinContent(iw + 1, sBest); hSig[c]->SetBinError(iw + 1, eS);
      hPur0[c]->SetBinContent(iw + 1, pf[0]); hPur[c]->SetBinContent(iw + 1, purAt(TMath::Max(0., sBest)));
      printf("  %3.0f-%3.0f %6.0f | %.4f +- %.4f        %6.1f/%-3d    %6.1f   | %.3f -> %.3f\n", lo, hi, dd->Integral(), sBest, eS, chi[km], ndf, chi[0], pf[0], purAt(TMath::Max(0., sBest)));
      delete dd; delete mb; delete mc; delete ml;
    }
    out->cd(); hSig[c]->Write(); hPur[c]->Write(); hPur0[c]->Write();
  }
  out->Close();

  // figures
  { TCanvas *cv = new TCanvas("csig", "", 1300, 560); cv->Divide(2, 1, 0.001, 0.001);
    const char *hx[4] = {okabeHex[6], okabeHex[5], okabeHex[3], okabeHex[1]}; const int mk[4] = {markFilledCircle, markFilledSquare, markFilledDiamond, markCross};
    cv->cd(1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13);
    TH1F *f1 = gPad->DrawFrame(80., -0.002, 300., 0.03); f1->GetXaxis()->SetTitle("jet #it{p}_{T} [GeV]"); f1->GetYaxis()->SetTitle("extra axis #sigma, #it{#Delta}R tune"); f1->GetYaxis()->SetTitleOffset(1.5);
    TLegend *lg = makeLegend(0.62, 0.68, 0.95, 0.90, 0.040);
    for(int c = 0; c < NCls; c++){ styleH(hSig[c], hx[c], mk[c], mk[c] == markFilledDiamond ? 1.7 : 1.2); hSig[c]->Draw("E1 X0 same"); lg->AddEntry(hSig[c], clsName[c], "pe"); }
    lg->Draw();
    cv->cd(2); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13);
    TH1F *f2 = gPad->DrawFrame(80., 0., 300., 1.0); f2->GetXaxis()->SetTitle("jet #it{p}_{T} [GeV]"); f2->GetYaxis()->SetTitle("b purity: filled #it{#Delta}R-tuned, open no extra #sigma"); f2->GetYaxis()->SetTitleOffset(1.5);
    const int mko[4] = {markOpenCircle, markOpenSquare, markOpenDiamond, markCross};
    for(int c = 0; c < NCls; c++){ TH1D *a = (TH1D*) hPur[c]->Clone(), *b = (TH1D*) hPur0[c]->Clone();
      for(TH1D *h : {a, b}) for(int i = 1; i <= h->GetNbinsX(); i++){ h->SetBinError(i, 0.); if(h->GetBinContent(i) <= 0.) h->SetBinContent(i, -9.); }
      styleH(a, hx[c], mk[c], mk[c] == markFilledDiamond ? 1.7 : 1.2); styleH(b, hx[c], mko[c], 1.2); b->Draw("P same"); a->Draw("P same"); }
    savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/axisSmear_dR/sigmaVsJetPt.pdf", base)); delete cv; }
  { TCanvas *cv = new TCanvas("cchi", "", 1300, 1000); cv->Divide(2, 2, 0.001, 0.001);
    const char *hw[5] = {okabeHex[6], okabeHex[1], okabeHex[5], okabeHex[3], okabeHex[0]};
    for(int c = 0; c < NCls; c++){ cv->cd(c + 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13);
      double ymax = 0; for(auto &v : chiAll[c]) for(double x : v) ymax = std::max(ymax, x);
      TH1F *f = gPad->DrawFrame(0., 0., NSig*sigStep, 1.1*ymax); f->GetXaxis()->SetTitle("extra axis #sigma"); f->GetYaxis()->SetTitle("#it{#Delta}R shape #chi^{2}");
      TLegend *lg = makeLegend(0.55, 0.62, 0.95, 0.90, 0.038);
      for(size_t iw = 0; iw < chiAll[c].size(); iw++){ if(chiAll[c][iw].empty()) continue; TGraph *g = new TGraph();
        for(int k = 0; k < NSig; k++) g->SetPoint(k, k*sigStep, chiAll[c][iw][k]);
        g->SetLineColor(TColor::GetColor(hw[iw])); g->SetLineWidth(2); g->Draw("L same"); lg->AddEntry(g, Form("%.0f-%.0f GeV", W[iw].first, W[iw].second), "l"); }
      lg->Draw(); TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.045); la.DrawLatex(0.18, 0.92, Form("PbPb %s", clsName[c])); }
    savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/axisSmear_dR/chi2VsSigma.pdf", base)); delete cv; }
  printf("\nwrote rootFiles/bPurityResults/axisSmear_dR_PF_PbPb.root and figures/bPurity/PFJets_PbPb/axisSmear_dR/\n");
}
