// Uncorrelated muon-jet pairs in PbPb from the forest-CS mixed-event SingleMuon scan, subtracted PER EVENT
// from the data ptRel, and the effect on the nominal b purity (CSVv2 > 0.54 + ptRel fit,
// P = P_tag f_pass / eps_b(P+H)). 2026-11-09, user: "new file for PbPb pTrel fakeJet subtraction: please
// analyze and measure the effect"; then "the fake ptrel should be computed as fakePtRel PER EVENT so we can
// directly subtract from the data ptrel per event".
//
// TEMPLATE  T3 = h_csJetMuonPtRel_csJetPt_C<s> of the 2026-11-6 mixed-event SingleMuon pfCand scan
//   (doForestCSJets): every candidate of the mixed event drawn from the next 100 events of the same 5%
//   slice, clustered with the exact akCs4PF emulation (csJetEmulation.h), JEC, |eta| < 1.6, jetTrkMax
//   filter; the jet is tagged by its hardest PF muon constituent (id 3, pT > 15 GeV, no tight ID) and
//   ptRel is taken to that jet. Trigger-gated, 5 CS resamples per event at weight 1/5.
//   Each jet-pT window is projected from the template's own axis, ptRel in 0.5 GeV bins over 0-5 GeV.
//
// PER EVENT. Both sides are trigger-gated, so each is divided by its own file's triggered events
//   (h_vz_triggerOn, summed over the class's slices):
//     d(ptRel) = D / N_trig(data),   f(ptRel) = T3 / N_trig(mixed),   s = d - eps_fake f
//   s x N_trig(data) is fitted with the nominal fit, and b / all tagged = fitted fraction x sum s / sum d.
//   The data are the nominal fit's (2026-10-26 SingleMuon scan, CSVv2 map); the same events' all-jet
//   ptRel in the mixed file agrees with them to 1-5% per triggered event at 80-150 GeV.
//
// CSVv2. The emulated jets carry no CSVv2, so the tagged data lose eps_fake f with eps_fake = f_pass of
//   the data in the window (central), P+H light eps_l and b eps_b (the band). The all-jet ptRel-only fit
//   (no tagger) is also refitted with s = d - f.
// TEMPLATE STATISTICS: the fit repeated with f x (1 +- its relative error in the window), in the band.
//
// DIAGNOSTIC (printout): tight muons > 15 GeV per fired data event against the mixed events' PF muon rate.
//   The mixing pool is every event of the slice, triggered or not, so a mixed event carries the pool's
//   muon content; the printout gives the per-muon ratio for reference.
//
// Output: rootFiles/bPurityResults/fakeMuJetCS_CSVv2_PF_PbPb_wp0p54_fit5.root
//         (per-event ptRel per class and window: h_ptRelPerEvt_{dataAll,dataTag,fake,subAll,subTag}_C<c>_w<w>)
//         figures/bPurity/PFJets_PbPb/csvV2/fakeMuJets/{fakeMuJetShapes,purity_fakeMuJetCS}_wp0p54_fit5.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'studyFakeMuJetCS_CSVv2_PF_PbPb.C(0.54, 5.0)'
#include "fitPtRelCSVv2Cut_PF_PbPb.C"
#include "../../../headers/plotting/gridPads.h"

namespace fmj {
using namespace pbc;
const char *mixPath = "rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_mixedEventPFClustering_fastJetResamples-100_pseudoJetCandPtMin-0.0_caloConstituents_bkgMapOverride_2026-11-6_forestCS_ultraFineCentBins.root";
const char *tplName = "h_csJetMuonPtRel_csJetPt";
const int NWD = 4;   // windows drawn and reported: 80-200 GeV

double sumEv(TFile *f, const char *base, int c){
  double n = 0.; for(int s = slc[c][0]; s <= slc[c][1]; s++){ TH1 *h = (TH1*) f->Get(Form("%s_C%d", base, s)); if(!h) return -1.; n += h->Integral(0, h->GetNbinsX() + 1); } return n;
}
// T3 of class c in [lo, hi] GeV jet pT (own axis), ptRel 0.5 GeV bins over 0-5 GeV
bool tplWin(TFile *f, int c, double lo, double hi, double n[NPR], double e2[NPR]){
  for(int j = 0; j < nPR; j++){ n[j] = 0.; e2[j] = 0.; }
  for(int s = slc[c][0]; s <= slc[c][1]; s++){
    TH2D *h = (TH2D*) f->Get(Form("%s_C%d", tplName, s)); if(!h) return false;
    const int b1 = h->GetYaxis()->FindBin(lo + 1e-6), b2 = h->GetYaxis()->FindBin(hi - 1e-6);
    for(int x = 1; x <= h->GetNbinsX(); x++){
      const int j = (int)(h->GetXaxis()->GetBinCenter(x)/ptRelBW); if(j >= nPR) continue;
      for(int y = b1; y <= b2; y++){ n[j] += h->GetBinContent(x, y); e2[j] += pow(h->GetBinError(x, y), 2); }
    }
  }
  return true;
}
double tplTotal(TFile *f, int c){
  double n = 0.; for(int s = slc[c][0]; s <= slc[c][1]; s++){ TH2D *h = (TH2D*) f->Get(Form("%s_C%d", tplName, s)); if(!h) return -1.; n += h->Integral(0, h->GetNbinsX() + 1, 0, h->GetNbinsY() + 1); } return n;
}
// tight muons > 15 GeV, |eta| < 1.6 in the data's mu12-prescale-1 events: all, and in mu12-fired ones
bool tightMu(TFile *f, int c, double &all, double &pass){
  all = pass = 0.;
  for(int s = slc[c][0]; s <= slc[c][1]; s++){
    TH2D *a = (TH2D*) f->Get(Form("h_muTrigEff_all_noVeto_C%d", s)), *p = (TH2D*) f->Get(Form("h_muTrigEff_pass_noVeto_C%d", s)); if(!a || !p) return false;
    const int x1 = a->GetXaxis()->FindBin(15. + 1e-6), y1 = a->GetYaxis()->FindBin(-1.6 + 1e-6), y2 = a->GetYaxis()->FindBin(1.6 - 1e-6);
    all += a->Integral(x1, a->GetNbinsX() + 1, y1, y2); pass += p->Integral(x1, p->GetNbinsX() + 1, y1, y2);
  }
  return true;
}
Win mergeCats(const Win &X){
  Win Q = X;
  for(int j = 0; j < nPR; j++){ double d = 0.; for(int k = 0; k < K; k++){ d += X.d[k][j]; Q.d[k][j] = 0.; } Q.d[0][j] = d;
    for(int F = 0; F < NF; F++){ double n = 0., e = 0.; for(int k = 0; k < K; k++){ n += X.t[F].n[k][j]; e += X.t[F].e2[k][j]; Q.t[F].n[k][j] = Q.t[F].e2[k][j] = 0.; } Q.t[F].n[0][j] = n; Q.t[F].e2[0][j] = e; } }
  return Q;
}
// fit of the per-event subtracted ptRel s = d - f (one category, data units: s x nEv, floored at 0);
// returns b / ALL jets of d in 0-5 GeV and the fraction of d removed
struct SubRes { double p = 0., ep = 0., removed = 0.; Result r; };
SubRes fitPerEvt(const Model &M, const Win &W, const double d[NPR], const double f[NPR], double nEv){
  Win Q = W; double sS = 0., sD = 0.;
  for(int j = 0; j < nPR; j++){ for(int k = 0; k < K; k++) Q.d[k][j] = 0.; Q.d[0][j] = TMath::Max(0., d[j] - f[j])*nEv; sS += Q.d[0][j]; sD += d[j]*nEv; }
  Q.nData = sS;
  SubRes s; s.r = fitWin(M, Q, Q.d);
  const double keep = sD > 0. ? sS/sD : 1.;
  s.p = s.r.pur*keep; s.ep = s.r.epur*keep; s.removed = 1. - keep;
  return s;
}
TH1D* perEvtHist(const char *name, const double v[NPR], const double e2[NPR]){
  TH1D *h = new TH1D(name, Form(";muon p_{T}^{rel} (GeV);per triggered event per %g GeV", ptRelBW), nPR, 0., 5.); h->SetDirectory(nullptr);
  for(int j = 0; j < nPR; j++){ h->SetBinContent(j + 1, v[j]); h->SetBinError(j + 1, sqrt(TMath::Max(0., e2[j]))); }
  return h;
}
} // namespace fmj

void studyFakeMuJetCS_CSVv2_PF_PbPb(double wp = 0.54, double fitMax = 5.0){
  using namespace fmj; using namespace pcut;
  fakeSubPerEvt = false;   // this macro subtracts the fake itself: the nominal subtraction of buildCls off
  nFit = (int)(fitMax/ptRelBW + 0.5);
  if(nFit != nPR){ printf("ERROR: the purity is converted with the 0-5 GeV yield; fitMax must be 5\n"); return; }
  setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb)), *fM = TFile::Open(Form("%s/%s", repo, mixPath));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fD || !fM || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  if(TNamed *pv = (TNamed*) fM->Get("provenance")) printf("mixed-event scan provenance:\n%s\n", pv->GetTitle());
  const TString tag = TString::Format("wp%s_fit%g", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data(), fitMax);
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/fakeMuJets/", repo); gSystem->mkdir(outDir, true);
  gSystem->Exec(Form("rm -f %sfakeFracTagged_fakeMuJetCS_%s.pdf", outDir.Data(), tag.Data()));   // figure of the earlier version of this macro
  const Model &M1 = models[0];
  const double edges[NWD + 1] = {80., 100., 120., 150., 200.};

  enum { kNom, kSub, kSubL, kSubB, kSubUp, kSubDn, kNV };
  const char *vName[kNV] = {"nominal", "sub_epsPass", "sub_epsLight", "sub_epsB", "sub_statUp", "sub_statDn"};
  TH1D *hP[NC][kNV], *hPAll[NC][2], *hFrAll[NC], *hFrTag[NC];
  TH1D *hD[NC][NWD], *hDT[NC][NWD], *hF[NC][NWD], *hS[NC][NWD], *hST[NC][NWD];
  for(int c = 0; c < NC; c++){
    auto bk = [&](const char *n){ TH1D *h = new TH1D(Form("%s_%s", n, cTag[c]), "", NWD, edges); h->SetDirectory(nullptr); return h; };
    for(int v = 0; v < kNV; v++) hP[c][v] = bk(Form("h_pur_%s", vName[v]));
    hPAll[c][0] = bk("h_purAllPtRelOnly_nominal"); hPAll[c][1] = bk("h_purAllPtRelOnly_sub");
    hFrAll[c] = bk("h_fakeFracAll_perEvt"); hFrTag[c] = bk("h_fakeFracTagged_perEvt_epsPass");

    const double nTD = sumEv(fD, "h_vz_triggerOn", c), nAD = sumEv(fD, "h_vz", c), nTM = sumEv(fM, "h_vz_triggerOn", c), nAM = sumEv(fM, "h_vz", c);
    double muAll = 0., muPass = 0.; if(!tightMu(fD, c, muAll, muPass)){ printf("ERROR: h_muTrigEff maps\n"); return; }
    printf("\n==== %s, CSVv2 > %.2f, fit 0-%.1f GeV; triggered events: data %.0f (fraction %.4f), mixed %.0f (fraction %.4f)\n", cName[c], wp, fitMax, nTD, nTD/nAD, nTM, nTM/nAM);
    printf("  diagnostic: tight mu (>15 GeV, |eta|<1.6) per fired data event %.4f; mixed PF mu in CS jets per mixed event %.4f (ratio %.1f)\n",
           muPass/nTD, tplTotal(fM, c)/nTM, (muPass/nTD)/(tplTotal(fM, c)/nTM));
    printf("  window  | per triggered event: data all  fake    fake/data | tagged: f_pass eps_l eps_b  fake/data | <ptRel> data fake sub | P nominal        P sub (eps_fake = f_pass)  [eps_l, eps_b] +- fake stat | sub/nom | ptRel-only all: nom  sub\n");
    for(int w = 0; w < NWD; w++){
      Win X; double nEffB = 0.;
      if(!buildCls(fD, c, w, X, nEffB)) return;
      Win P = passWin(X), XA = mergeCats(X);
      P.truthB = X.t[0].tot > 0. ? X.t[0].eps[1]*X.t[0].tot/(X.t[0].eps[1]*X.t[0].tot + X.t[1].eps[1]*X.t[1].tot + X.t[2].eps[1]*X.t[2].tot) : 0.;
      const double fPass = P.nData/X.nData, eB = X.t[0].eps[1], eL = X.t[2].eps[1], toAll = fPass/eB;
      // per triggered event: data (all, tagged) and the fake ptRel
      double dN[KMAX][NPR] = {}, dE2[KMAX][NPR] = {}; fillCounts(fD, names(h3, {""}, c), wLo[w], wHi[w], dN, dE2);
      double t[NPR], te2[NPR]; if(!tplWin(fM, c, wLo[w], wHi[w], t, te2)){ printf("ERROR: %s\n", tplName); return; }
      double dA[NPR], dAe[NPR], dT[NPR], dTe[NPR], f[NPR], fe[NPR], fSum = 0., fE2 = 0., dASum = 0., dTSum = 0.;
      for(int j = 0; j < nPR; j++){
        dA[j] = 0.; dAe[j] = 0.; for(int k = 0; k < K; k++){ dA[j] += dN[k][j]; dAe[j] += dE2[k][j]; }
        dA[j] /= nTD; dAe[j] /= nTD*nTD; dT[j] = dN[1][j]/nTD; dTe[j] = dE2[1][j]/(nTD*nTD);
        f[j] = t[j]/nTM; fe[j] = te2[j]/(nTM*nTM); fSum += f[j]; fE2 += fe[j]; dASum += dA[j]; dTSum += dT[j];
      }
      const double rel = fSum > 0. ? sqrt(fE2)/fSum : 0.;
      auto scaled = [&](double k, double *o){ for(int j = 0; j < nPR; j++) o[j] = k*f[j]; };
      double fP[NPR], fL[NPR], fB[NPR], fU[NPR], fDn[NPR], fAU[NPR], fAD[NPR];
      scaled(fPass, fP); scaled(eL, fL); scaled(eB, fB); scaled(fPass*(1. + rel), fU); scaled(fPass*(1. - rel), fDn); scaled(1. + rel, fAU); scaled(1. - rel, fAD);
      // fits
      const Result r0 = fitWin(M1, P, P.d), a0 = fitWin(M1, XA, XA.d);
      SubRes s[kNV]; s[kSub] = fitPerEvt(M1, P, dT, fP, nTD); s[kSubL] = fitPerEvt(M1, P, dT, fL, nTD); s[kSubB] = fitPerEvt(M1, P, dT, fB, nTD);
      s[kSubUp] = fitPerEvt(M1, P, dT, fU, nTD); s[kSubDn] = fitPerEvt(M1, P, dT, fDn, nTD);
      SubRes sa = fitPerEvt(M1, XA, dA, f, nTD);
      double pv[kNV], ev[kNV]; pv[kNom] = r0.pur*toAll; ev[kNom] = r0.epur*toAll;
      for(int v = 1; v < kNV; v++){ pv[v] = s[v].p*toAll; ev[v] = s[v].ep*toAll; }
      for(int v = 0; v < kNV; v++){ hP[c][v]->SetBinContent(w + 1, pv[v]); hP[c][v]->SetBinError(w + 1, ev[v]); }
      hPAll[c][0]->SetBinContent(w + 1, a0.pur); hPAll[c][0]->SetBinError(w + 1, a0.epur); hPAll[c][1]->SetBinContent(w + 1, sa.p); hPAll[c][1]->SetBinError(w + 1, sa.ep);
      hFrAll[c]->SetBinContent(w + 1, fSum/dASum); hFrAll[c]->SetBinError(w + 1, fSum/dASum*rel);
      hFrTag[c]->SetBinContent(w + 1, fPass*fSum/dTSum); hFrTag[c]->SetBinError(w + 1, fPass*fSum/dTSum*rel);
      // per-event histograms
      double sA[NPR], sAe[NPR], sT[NPR], sTe[NPR];
      for(int j = 0; j < nPR; j++){ sA[j] = dA[j] - f[j]; sAe[j] = dAe[j] + fe[j]; sT[j] = dT[j] - fP[j]; sTe[j] = dTe[j] + fPass*fPass*fe[j]; }
      hD[c][w] = perEvtHist(Form("h_ptRelPerEvt_dataAll_%s_w%d", cTag[c], w), dA, dAe); hDT[c][w] = perEvtHist(Form("h_ptRelPerEvt_dataTag_%s_w%d", cTag[c], w), dT, dTe);
      hF[c][w] = perEvtHist(Form("h_ptRelPerEvt_fake_%s_w%d", cTag[c], w), f, fe);
      hS[c][w] = perEvtHist(Form("h_ptRelPerEvt_subAll_%s_w%d", cTag[c], w), sA, sAe); hST[c][w] = perEvtHist(Form("h_ptRelPerEvt_subTag_%s_w%d", cTag[c], w), sT, sTe);
      double mD = 0., mF = 0., mS = 0., sSum = 0.; for(int j = 0; j < nPR; j++){ const double x = (j + 0.5)*ptRelBW; mD += x*dA[j]; mF += x*f[j]; mS += x*sA[j]; sSum += sA[j]; }
      const double lo = TMath::Min(pv[kSubL], pv[kSubB]), hi = TMath::Max(pv[kSubL], pv[kSubB]), st = 0.5*fabs(pv[kSubUp] - pv[kSubDn]);
      printf("  %3.0f-%3.0f | %.3e  %.3e  %.4f   | %.3f  %.3f %.3f  %.4f    | %.2f  %.2f  %.2f     | %.3f +- %.3f    %.3f +- %.3f              [%.3f, %.3f] +- %.3f    | %.3f   | %.3f  %.3f\n",
             wLo[w], wHi[w], dASum, fSum, fSum/dASum, fPass, eL, eB, fPass*fSum/dTSum, mD/dASum, fSum > 0. ? mF/fSum : 0., mS/sSum,
             pv[kNom], ev[kNom], pv[kSub], ev[kSub], lo, hi, st, pv[kNom] > 0. ? pv[kSub]/pv[kNom] : 0., a0.pur, sa.p);
    }
  }
  {
    TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/fakeMuJetCS_CSVv2_PF_PbPb_%s.root", repo, tag.Data()), "RECREATE");
    for(int c = 0; c < NC; c++){
      for(int v = 0; v < kNV; v++) hP[c][v]->Write();
      for(TH1D *h : {hPAll[c][0], hPAll[c][1], hFrAll[c], hFrTag[c]}) h->Write();
      for(int w = 0; w < NWD; w++) for(TH1D *h : {hD[c][w], hDT[c][w], hF[c][w], hS[c][w], hST[c][w]}) h->Write();
    }
    TNamed info("info", Form("Uncorrelated muon-jet pairs (forest-CS mixed-event T3) subtracted per triggered event from the PbPb data ptRel, and the CSVv2 > %.2f b purity, PF. Per event = each file's h_vz_triggerOn. Tagged: fake x eps_fake (f_pass; eps_light, eps_b). Windows w0..w3 = 80-100, 100-120, 120-150, 150-200 GeV. template: %s; data: %s", wp, mixPath, dataPbPb));
    info.Write(); fo->Close();
  }

  // ---- figure 1: per-event ptRel of all muon-tagged jets, the fake ptRel and the difference; classes peripheral (left) to central (right)
  {
    TCanvas *cv = new TCanvas("cvSh", "", 2000, 1900);
    GridPads g = makeGridPads(cv, NC, NWD, 0.090, 0.015, 0.065, 0.085);
    const double kY = 1./ptRelBW;   // per triggered event, per GeV
    TLegend *lgT = nullptr;
    for(int w = 0; w < NWD; w++){
      // log y, so the fake entries (1-2% of the data) are visible: the row's range runs from below its
      // smallest positive fake or data bin to above its largest data bin, with headroom for the labels
      double ymax = 0., ymin = 1e9;
      for(int c = 0; c < NC; c++) for(int j = 1; j <= nPR; j++){
        ymax = TMath::Max(ymax, kY*(hD[c][w]->GetBinContent(j) + hD[c][w]->GetBinError(j)));
        for(TH1D *h : {hD[c][w], hF[c][w]}) if(h->GetBinContent(j) > 0.) ymin = TMath::Min(ymin, kY*h->GetBinContent(j));
      }
      ymin = pow(10., floor(log10(0.5*ymin)));
      for(int i = 0; i < NC; i++){
        const int c = NC - 1 - i;
        g.at(i, w)->cd();
        gPad->SetLogy();
        TH1F *fr = gPad->DrawFrame(0., ymin, 5., (w == 0 ? 600. : 120.)*ymax); g.styleFrame(fr, i, w, 0.07); fr->GetYaxis()->SetMoreLogLabels(false);
        { // the same label size in pixels on every pad: ROOT scales it by the pad's smaller dimension,
          // and the edge pads carry the outer margins
          const double px = TMath::Min(gPad->GetWw()*gPad->GetAbsWNDC(), gPad->GetWh()*gPad->GetAbsHNDC()), ls = 30./px;
          if(fr->GetXaxis()->GetLabelSize() > 0.) fr->GetXaxis()->SetLabelSize(ls);
          if(fr->GetYaxis()->GetLabelSize() > 0.) fr->GetYaxis()->SetLabelSize(ls);
          fr->GetXaxis()->SetLabelOffset(0.008*ls/0.07); fr->GetYaxis()->SetLabelOffset(0.008*ls/0.07); }
        TH1D *d = (TH1D*) hD[c][w]->Clone(), *fk = (TH1D*) hF[c][w]->Clone(), *sb = (TH1D*) hS[c][w]->Clone();
        for(TH1D *h : {d, fk, sb}){ h->SetDirectory(nullptr); h->Scale(1., "width"); }   // counts were taken before this
        fk->SetFillColorAlpha(TColor::GetColor(okabeHex[1]), 0.6); fk->SetLineColor(TColor::GetColor(okabeHex[1])); fk->SetLineWidth(2); fk->Draw("HIST SAME");
        styleH(sb, okabeHex[6], markOpenSquare, 1.9); sb->SetLineWidth(3); sb->Draw("E1 X0 SAME");
        styleH(d, hexData, markFilledCircle, 2.0); d->SetLineWidth(3); d->Draw("E1 X0 SAME");
        gPad->RedrawAxis();
        // same text height in pixels on every pad (ROOT scales by the pad's smaller dimension); line
        // spacing in pad-height units
        TLatex la; la.SetNDC(); la.SetTextAlign(33); const double xr = 1. - gPad->GetRightMargin() - 0.04;
        const double wPx = gPad->GetWw()*gPad->GetAbsWNDC(), hPx = gPad->GetWh()*gPad->GetAbsHNDC(), mPx = TMath::Min(wPx, hPx);
        double y = g.frameTop(w) - 12./hPx;
        auto line = [&](const char *t, double px, int font){ la.SetTextFont(font); la.SetTextSize(px/mPx); la.DrawLatex(xr, y, t); y -= 1.25*px/hPx; };
        if(w == 0) line(cName[c], 44., 62);
        line(Form("%.0f-%.0f GeV", edges[w], edges[w + 1]), 38., 42);
        line(Form("fake / data = %.2f%%", 100.*hFrAll[c]->GetBinContent(w + 1)), 34., 42);
        if(i == 0 && w == 0){
          cv->cd(); lgT = makeLegend(0.090, 0.960, 0.985, 0.995, 0.020); lgT->SetNColumns(3);
          lgT->AddEntry(d, "data, all muon-tagged jets", "pe"); lgT->AddEntry(fk, "fake (mixed-event CS jets)", "f"); lgT->AddEntry(sb, "data #minus fake", "pe");
        }
      }
    }
    cv->cd(); lgT->Draw();
    g.titles(cv, "muon #it{p}_{T}^{rel} (GeV)", "#frac{1}{#it{N}_{trig}} #frac{d#it{N}_{#mu-jet}}{d#it{p}_{T}^{rel}}  (GeV^{-1})", 0.024, 0.030, 0.016);
    g.cmsLabel(cv, "Internal", "PbPb (5.02 TeV),  uncorrelated muon-jet pairs", 0.75);
    savePdfTight(cv, outDir + "fakeMuJetShapes_" + tag + ".pdf");
  }
  // ---- figure 2: the b purity with and without the per-event subtraction, and the ratio to nominal
  {
    TCanvas *cv = new TCanvas("cvPur", "", 2000, 1000);
    const double lm = 0.07, rm = 0.015, bm = 0.13, tm = 0.17;
    GridPads g = makeGridPads(cv, NC, 2, lm, rm, bm, tm);
    const double inner = 1. - bm - tm, yS = bm + 0.35*inner;
    TLegend *lgT = nullptr;
    for(int i = 0; i < NC; i++){
      const int c = NC - 1 - i;
      TPad *pt = g.at(i, 0), *pb = g.at(i, 1);
      const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
      pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
      pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
      TH1D *band = (TH1D*) hP[c][kSub]->Clone(Form("band_%d", c)), *bandR = (TH1D*) band->Clone(Form("bandR_%d", c)), *rS = (TH1D*) band->Clone(Form("rS_%d", c));
      for(TH1D *h : {band, bandR, rS}) h->SetDirectory(nullptr);
      for(int b = 1; b <= NWD; b++){
        const double v = hP[c][kSub]->GetBinContent(b), st = 0.5*fabs(hP[c][kSubUp]->GetBinContent(b) - hP[c][kSubDn]->GetBinContent(b));
        const double lo = TMath::Min(v, TMath::Min(hP[c][kSubL]->GetBinContent(b), hP[c][kSubB]->GetBinContent(b))), hi = TMath::Max(v, TMath::Max(hP[c][kSubL]->GetBinContent(b), hP[c][kSubB]->GetBinContent(b)));
        const double dn = sqrt(pow(v - lo, 2) + st*st), up = sqrt(pow(hi - v, 2) + st*st);
        band->SetBinContent(b, v + 0.5*(up - dn)); band->SetBinError(b, 0.5*(up + dn));
        const double n = hP[c][kNom]->GetBinContent(b);
        bandR->SetBinContent(b, n > 0. ? band->GetBinContent(b)/n : 0.); bandR->SetBinError(b, n > 0. ? band->GetBinError(b)/n : 0.);
        rS->SetBinContent(b, n > 0. ? v/n : 0.); rS->SetBinError(b, 0.);
      }
      pt->cd();
      TH1F *fr = gPad->DrawFrame(80., 0., 200., 1.1); g.styleFrame(fr, i, 0, 0.065); fr->GetXaxis()->SetLabelSize(0.);
      band->SetFillColorAlpha(TColor::GetColor(okabeHex[1]), 0.45); band->SetLineWidth(0); band->SetMarkerSize(0); band->Draw("E2 SAME");
      styleH(hP[c][kNom], hexData, markFilledCircle, 2.4); hP[c][kNom]->SetLineWidth(3); hP[c][kNom]->Draw("E1 X0 SAME");
      styleH(hP[c][kSub], okabeHex[6], markFilledSquare, 2.2); hP[c][kSub]->Draw("P X0 SAME");
      g.text(i, 0, 0.12, cName[c], 0.075, 62);
      if(i == 0){
        cv->cd(); lgT = makeLegend(lm, 0.915, 1. - rm, 0.995, 0.032); lgT->SetNColumns(2);
        lgT->AddEntry(hP[c][kNom], Form("nominal (CSVv2 > %.2f)", wp), "pe");
        lgT->AddEntry(hP[c][kSub], "fake subtracted per event, #varepsilon_{fake} = #it{f}_{pass}", "p");
        lgT->AddEntry(band, "#varepsilon_{fake} from #varepsilon_{l} to #varepsilon_{b}, fake statistics", "f");
      }
      pb->cd();
      TH1F *fr2 = gPad->DrawFrame(80., 0.8, 200., 1.1); g.styleFrame(fr2, i, 1, 0.12); fr2->GetYaxis()->SetNdivisions(503);
      fr2->GetYaxis()->SetLabelSize(i == 0 ? 0.11 : 0.); fr2->GetXaxis()->SetLabelSize(0.11); fr2->GetXaxis()->SetTickLength(0.07);
      TLine *u = new TLine(80., 1., 200., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
      bandR->SetFillColorAlpha(TColor::GetColor(okabeHex[1]), 0.45); bandR->SetLineWidth(0); bandR->SetMarkerSize(0); bandR->Draw("E2 SAME");
      styleH(rS, okabeHex[6], markFilledSquare, 2.0); rS->Draw("P X0 SAME");
    }
    cv->cd(); lgT->Draw();
    TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.040);
    a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.015, "#it{p}_{T}^{jet} (GeV)");
    a.SetTextAngle(90); a.DrawLatex(0.022, 1. - tm, "b purity"); a.DrawLatex(0.022, yS - 0.01, "/ nominal");
    g.cmsLabel(cv, "Internal", Form("PbPb (5.02 TeV),  CSVv2 > %.2f,  fit #it{p}_{T}^{rel} < %.0f GeV", wp, fitMax), 1.0);
    savePdfTight(cv, outDir + "purity_fakeMuJetCS_" + tag + ".pdf");
  }
  printf("\nfigures in %s\n", outDir.Data());
}
