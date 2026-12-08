// CSVv2 b-tag efficiency of muon-tagged jets measured in DATA with System8 (CMS BTV-12-001 / JINST 8 P04013
// Sec. 5.2), pp PF, every working point, 60-300 GeV (2026-10-27, user: "can we try the system 8 method also?").
//
// Samples (headers/AnalysisSetup/system8.h, scan maps h_s8n_ / h_s8p_muptrel_recoJetPt_csvV2_...):
//   n  muon-tagged jets with an away jet (|eta| < 1.6, pT > 30 GeV, |Delta phi| > 2.5)
//   p  ... whose away jet has CSVv2 > 0.84 (b-enriched)
// Two cuts on the muon jet: CSVv2 > wp (tag "T") and muon ptRel > ptRelCut (muon tagger "M"). Eight counts,
//   n = nb + ncl                         p = pb + pcl
//   n_T  = eb_T nb + ecl_T ncl            p_T  = beta eb_T pb + alpha ecl_T pcl
//   n_M  = eb_M nb + ecl_M ncl            p_M  = delta eb_M pb + gamma ecl_M pcl
//   n_TM = kb eb_T eb_M nb + kcl ecl_T ecl_M ncl
//   p_TM = kbp eb_T eb_M pb + kclp ecl_T ecl_M pcl
// eight unknowns (nb, ncl, pb, pcl, eb_T, ecl_T, eb_M, ecl_M; eb_T = the CSVv2 efficiency of b muon jets in n).
// cl = c + light (u, d, s, g); b = b + g->bb. The six correlation factors come from PYTHIA per window and working
// point, defined so the system is exact in MC: beta = eb_T(p) / eb_T(n), delta = eb_M(p) / eb_M(n),
// kb = eb_TM(n) / (eb_T(n) eb_M(n)), kbp = eb_TM(p) / (eb_T(n) eb_M(n)), and the same for cl. The cl factors are
// POOLED over 60-300 GeV by default (2nd argument; per window the p-sample c + light PYTHIA is ~6k unweighted jets in
// all and kclp swings 0.3-3). Solved as a bounded chi2 fit of the 8 disjoint cell counts (Minuit2): fb(n), fb(p) and
// the four efficiencies in [0, 1] with ecl < eb (excludes the b <-> cl swapped root); an exact physical root gives
// chi2 = 0, otherwise the fit returns the nearest physical point and its chi2 (6 cells, 6 parameters: ndf 0).
// (An exact Newton solve, the first version, found no root in about half the windows.) MC closure (PYTHIA as
// pseudo-data, per-window factors) is printed as fitted - true eb_T.
// Errors: toys, every one of the 8 disjoint cells (p, n-not-p) x (T, not T) x (M, not M) fluctuated by its error,
// data only ("stat") and data + PYTHIA cells per flavor group ("stat + MC stat").
// Stability: the solution is repeated at several ptRel cuts; the spread is printed (a systematic, not assigned).
// Compared with the efficiencies inferred from separate ptRel fits (plotCSVv2TagEffFromFits_PF.C) and ln|IP3D|
// fits (plotCSVv2TagEffFromIP3DFits_pp_PF.C, light / c prior 5%) to the tagged and untagged jets.
// CAVEAT: the n sample is the muon jets WITH an away jet, a subset of the jets those fits use.
// Inputs: the 2026-10-27 pp SingleMuon and PYTHIA scans (studyMuonIP3DFit_pp_PF.C names).
// Output: rootFiles/bPurityResults/csvV2TagEffSystem8_PF_pp_ptRel<cut>.root (h_effB_{data,MC}_<wp>_pp, h_fbN_{data,MC}_<wp>_pp)
// Figure: figures/bPurity/PFJets_pp/system8/tagEffSystem8_pp_ptRel<cut>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'measureCSVv2TagEffSystem8_pp_PF.C(1.0)'
#include "studyMuonIP3DFit_pp_PF.C"
#include "TMatrixD.h"
#include "TVectorD.h"
#include "TRandom3.h"
#include "Math/Minimizer.h"
#include "Math/Factory.h"
#include "Math/Functor.h"

namespace s8 {
using namespace ipfit;
const char *hN = "h_s8n_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn", *hP = "h_s8p_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn";
// counts in [tag][mu], 0 = fail, 1 = pass, with their squared errors
struct Cells { double v[2][2] = {{0., 0.}, {0., 0.}}, e2[2][2] = {{0., 0.}, {0., 0.}};
  double all() const { return v[0][0] + v[0][1] + v[1][0] + v[1][1]; }
  double T() const { return v[1][0] + v[1][1]; } double M() const { return v[0][1] + v[1][1]; } double TM() const { return v[1][1]; } };
Cells cells(TFile *f, const std::vector<TString> &names, double lo, double hi, double wp, double ptCut){
  Cells c;
  for(const TString &nm : names){
    TH3 *h = (TH3*) f->Get(nm); if(!h){ printf("ERROR: %s missing\n", nm.Data()); continue; }
    const int y1 = h->GetYaxis()->FindBin(lo + 1e-6), y2 = h->GetYaxis()->FindBin(hi - 1e-6);
    const int zt = h->GetZaxis()->FindBin(wp + 1e-6), xm = h->GetXaxis()->FindBin(ptCut + 1e-6);
    const int nx = h->GetNbinsX(), nz = h->GetNbinsZ();
    for(int t = 0; t < 2; t++) for(int m = 0; m < 2; m++){
      double e = 0.;
      c.v[t][m] += h->IntegralAndError(m ? xm : 0, m ? nx + 1 : xm - 1, y1, y2, t ? zt : 0, t ? nz + 1 : zt - 1, e);
      c.e2[t][m] += e*e;
    }
  }
  return c;
}
Cells subCells(const Cells &a, const Cells &b){ Cells c; for(int t = 0; t < 2; t++) for(int m = 0; m < 2; m++){ c.v[t][m] = a.v[t][m] - b.v[t][m]; c.e2[t][m] = TMath::Max(0., a.e2[t][m] - b.e2[t][m]); } return c; }
Cells addCells(const Cells &a, const Cells &b){ Cells c; for(int t = 0; t < 2; t++) for(int m = 0; m < 2; m++){ c.v[t][m] = a.v[t][m] + b.v[t][m]; c.e2[t][m] = a.e2[t][m] + b.e2[t][m]; } return c; }
Cells fluct(const Cells &a, TRandom3 &r){ Cells c = a; for(int t = 0; t < 2; t++) for(int m = 0; m < 2; m++) c.v[t][m] = TMath::Max(0., r.Gaus(a.v[t][m], sqrt(a.e2[t][m]))); return c; }

// PYTHIA efficiencies and correlation factors of one flavor group, from its n and p cells
struct Fac { double eT, eM, k, kp, beta, delta, fn; };   // fn = this group's share of n (start value)
Fac factors(const Cells &n, const Cells &p){
  Fac F; F.eT = n.T()/n.all(); F.eM = n.M()/n.all();
  F.k = n.TM()/n.all()/(F.eT*F.eM); F.kp = p.TM()/p.all()/(F.eT*F.eM);
  F.beta = p.T()/p.all()/F.eT; F.delta = p.M()/p.all()/F.eM; F.fn = 0.;
  return F;
}
struct Sol { bool ok = false; double nb, pb, ebT, eclT, ebM, eclM, chi2 = 0.; };
// cell probabilities [t][m] of one flavor group in n (sample 0) or p (sample 1)
void probs(const Fac &F, double eT, double eM, int smp, double P[2][2]){
  const double T = smp ? F.beta*eT : eT, M = smp ? F.delta*eM : eM, TM = (smp ? F.kp : F.k)*eT*eM;
  P[1][1] = TM; P[1][0] = T - TM; P[0][1] = M - TM; P[0][0] = 1. - T - M + TM;
}
// bounded chi2 fit of the 8 disjoint cells (p, n-not-p) x T x M; parameters fb(n), fb(p), eb_T, ecl_T / eb_T,
// eb_M, ecl_M / eb_M, each in [0, 1] (the ratios keep b above cl: the b <-> cl swapped root is excluded).
// An exact physical root gives chi2 = 0; otherwise the nearest physical point.
Sol solve(const Cells &n, const Cells &p, const Fac &B, const Fac &L, const double *start){
  const double N = n.all(), P = p.all();
  const Cells q = subCells(n, p);
  auto chi2 = [&](const double *x){
    const double fbn = x[0], fbp = x[1], bT = x[2], cT = x[3]*x[2], bM = x[4], cM = x[5]*x[4];
    double Pb[2][2], Pl[2][2], Pbp[2][2], Plp[2][2];
    probs(B, bT, bM, 0, Pb); probs(L, cT, cM, 0, Pl); probs(B, bT, bM, 1, Pbp); probs(L, cT, cM, 1, Plp);
    const double nb = fbn*N, ncl = N - nb, pb = fbp*P, pcl = P - pb;
    double s = 0.;
    for(int t = 0; t < 2; t++) for(int m = 0; m < 2; m++){
      const double ep = pb*Pbp[t][m] + pcl*Plp[t][m], en = nb*Pb[t][m] + ncl*Pl[t][m];
      s += pow(p.v[t][m] - ep, 2)/TMath::Max(1., p.e2[t][m]) + pow(q.v[t][m] - (en - ep), 2)/TMath::Max(1., q.e2[t][m]);
    }
    return s; };
  ROOT::Math::Minimizer *mn = ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");
  ROOT::Math::Functor fn(chi2, 6); mn->SetFunction(fn); mn->SetPrintLevel(-1); mn->SetStrategy(1); mn->SetTolerance(1e-6); mn->SetMaxFunctionCalls(20000);
  const double x0[6] = {start[0]/N, start[1]/P, start[2], start[3]/start[2], start[4], start[5]/start[4]};
  const char *nm[6] = {"fbn", "fbp", "ebT", "rT", "ebM", "rM"};
  for(int k = 0; k < 6; k++) mn->SetLimitedVariable(k, nm[k], TMath::Min(0.999, TMath::Max(0.001, x0[k])), 0.01, 0., 1.);
  mn->Minimize();
  const double *x = mn->X();
  Sol S; S.ok = mn->Status() <= 1; S.chi2 = mn->MinValue();
  S.nb = x[0]*N; S.pb = x[1]*P; S.ebT = x[2]; S.eclT = x[3]*x[2]; S.ebM = x[4]; S.eclM = x[5]*x[4];
  delete mn;
  return S;
}
// start: the PYTHIA fractions and efficiencies on the data's sample sizes
void startFrom(const Cells &nB, const Cells &nL, const Cells &pB, const Cells &pL, const Fac &B, const Fac &L, double N, double P, double *s){
  s[0] = N*nB.all()/(nB.all() + nL.all()); s[1] = P*pB.all()/(pB.all() + pL.all()); s[2] = B.eT; s[3] = L.eT; s[4] = B.eM; s[5] = L.eM;
}
}

void measureCSVv2TagEffSystem8_pp_PF(double ptRelCut = 1.0, bool poolCL = true, int nToy = 200){
  using namespace s8;
  initPlotStyle();
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
  if(!fD || !fM){ printf("ERROR: inputs\n"); return; }
  TFile *fP = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagEffFromFits_PF_fit5.root", repo));
  TFile *fI = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagEffFromIP3DFits_PF_pp_3tpl_lcPrior5.root", repo));
  const TString figDir = Form("%s/figures/bPurity/PFJets_pp/system8/", repo); gSystem->mkdir(figDir, true);
  const int NWP = 4; const double cutV[NWP] = {0.54, 0.84, 0.90, 0.96}; const char *wpName[NWP] = {"loose", "medium", "shapes", "tight"};
  const std::vector<double> cutScan = {0.6, 0.8, 1.0, 1.2, 1.5, 2.0};
  double ed[NW + 1]; for(int w = 0; w < NW; w++) ed[w] = wLo[w]; ed[NW] = wHi[NW - 1];
  std::vector<TString> clNames; for(int F = 1; F < NF; F++) for(const TString &s : mcNames("", F)) clNames.push_back(s);
  auto mcN = [&](const char *h, int grp){ std::vector<TString> v; if(grp == 0){ for(const TString &s : mcNames(h, 0)) v.push_back(s); }
                                          else { for(int F = 1; F < NF; F++) for(const TString &s : mcNames(h, F)) v.push_back(s); } return v; };
  TRandom3 rnd(8);
  // cl correlation factors: per window, or (poolCL) pooled over 60-300 GeV, where the p-sample c + light MC is too thin per window
  auto facL = [&](const Cells &ln, const Cells &lp, const Cells &lnP, const Cells &lpP){ Fac L = factors(ln, lp);
    if(poolCL){ const Fac Q = factors(lnP, lpP); L.k = Q.k; L.kp = Q.kp; L.beta = Q.beta; L.delta = Q.delta; } return L; };

  TH1D *hD[NWP], *hDs[NWP], *hM[NWP], *hFD[NWP], *hFM[NWP];
  bool okW[NWP][NW] = {};
  for(int p = 0; p < NWP; p++){
    hD[p] = new TH1D(Form("h_effB_data_%s_pp", wpName[p]), "", NW, ed); hDs[p] = new TH1D(Form("h_effB_dataStat_%s_pp", wpName[p]), "", NW, ed);
    hM[p] = new TH1D(Form("h_effB_MC_%s_pp", wpName[p]), "", NW, ed);
    hFD[p] = new TH1D(Form("h_fbN_data_%s_pp", wpName[p]), "", NW, ed); hFM[p] = new TH1D(Form("h_fbN_MC_%s_pp", wpName[p]), "", NW, ed);
    for(TH1D *h : {hD[p], hDs[p], hM[p], hFD[p], hFM[p]}) h->SetDirectory(nullptr);
    printf("\n==== CSVv2 > %.2f, System8, muon ptRel > %.1f GeV\n", cutV[p], ptRelCut);
    printf("  window   N_n     N_p   | MC: eb_T ecl_T eb_M ecl_M  kb   kcl  kbp  kclp beta alpha delta gamma fb(n) fb(p) | data: eb_T +- stat +- tot  data/MC | fb(n) data (MC) | closure | eb_T vs ptRel cut %s\n", "");
    for(int w = 0; w < NW; w++){
      const double lo = wLo[w], hi = wHi[w];
      const Cells dn = cells(fD, {hN}, lo, hi, cutV[p], ptRelCut), dp = cells(fD, {hP}, lo, hi, cutV[p], ptRelCut);
      const Cells bn = cells(fM, mcN(hN, 0), lo, hi, cutV[p], ptRelCut), bp = cells(fM, mcN(hP, 0), lo, hi, cutV[p], ptRelCut);
      const Cells ln = cells(fM, mcN(hN, 1), lo, hi, cutV[p], ptRelCut), lp = cells(fM, mcN(hP, 1), lo, hi, cutV[p], ptRelCut);
      const Cells lnP = cells(fM, mcN(hN, 1), wLo[0], wHi[NW - 1], cutV[p], ptRelCut), lpP = cells(fM, mcN(hP, 1), wLo[0], wHi[NW - 1], cutV[p], ptRelCut);
      const Fac B = factors(bn, bp), L = facL(ln, lp, lnP, lpP);
      double st[6]; startFrom(bn, ln, bp, lp, B, L, dn.all(), dp.all(), st);
      const Sol S = solve(dn, dp, B, L, st);
      // closure: PYTHIA (b + cl) as pseudo-data must return the PYTHIA b efficiency
      double stM[6]; startFrom(bn, ln, bp, lp, B, L, bn.all() + ln.all(), bp.all() + lp.all(), stM);
      for(int i = 0; i < 6; i++) stM[i] *= (i < 2 ? 1. : 1.05);   // start off the answer
      const Sol SM = solve(addCells(bn, ln), addCells(bp, lp), B, factors(ln, lp), stM);   // per-window factors: exact
      // toys: data cells only, then data + MC cells
      auto toys = [&](bool mc){ double s = 0., s2 = 0.; int k = 0;
        const Cells dq = subCells(dn, dp), bq = subCells(bn, bp), lq = subCells(ln, lp), lqP = subCells(lnP, lpP);
        for(int t = 0; t < nToy; t++){
          const Cells tp = fluct(dp, rnd), tn = addCells(fluct(dq, rnd), tp);
          Fac Bt = B, Lt = L;
          if(mc){ const Cells tbp = fluct(bp, rnd), tbn = addCells(fluct(bq, rnd), tbp), tlp = fluct(lp, rnd), tln = addCells(fluct(lq, rnd), tlp);
                  const Cells tlpP = fluct(lpP, rnd), tlnP = addCells(fluct(lqP, rnd), tlpP); Bt = factors(tbn, tbp); Lt = facL(tln, tlp, tlnP, tlpP); }
          const Sol T = solve(tn, tp, Bt, Lt, st); if(!T.ok) continue;
          s += T.ebT; s2 += T.ebT*T.ebT; k++; }
        return k > 1 ? sqrt(TMath::Max(0., s2/k - pow(s/k, 2))) : 0.; };
      const double eS = S.ok ? toys(false) : 0., eT = S.ok ? toys(true) : 0.;
      const double fbM = bn.all()/(bn.all() + ln.all()), fbMp = bp.all()/(bp.all() + lp.all());
      okW[p][w] = S.ok;
      if(S.ok){ hD[p]->SetBinContent(w + 1, S.ebT); hD[p]->SetBinError(w + 1, eT); hDs[p]->SetBinContent(w + 1, S.ebT); hDs[p]->SetBinError(w + 1, eS);
                hFD[p]->SetBinContent(w + 1, S.nb/dn.all()); }
      hM[p]->SetBinContent(w + 1, B.eT); hFM[p]->SetBinContent(w + 1, fbM);
      printf("  %3.0f-%3.0f %7.0f %6.0f | %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f |",
             lo, hi, dn.all(), dp.all(), B.eT, L.eT, B.eM, L.eM, B.k, L.k, B.kp, L.kp, B.beta, L.beta, B.delta, L.delta, fbM, fbMp);
      if(S.ok) printf(" %.3f +- %.3f +- %.3f  %.2f chi2 %5.1f | %.3f (%.3f) |", S.ebT, eS, eT, S.ebT/B.eT, S.chi2, S.nb/dn.all(), fbM);
      else printf(" NO SOLUTION |                 |");
      printf(" %+.4f |", SM.ebT - B.eT);
      for(double c : cutScan){
        const Cells a = cells(fD, {hN}, lo, hi, cutV[p], c), b2 = cells(fD, {hP}, lo, hi, cutV[p], c);
        const Cells xbn = cells(fM, mcN(hN, 0), lo, hi, cutV[p], c), xbp = cells(fM, mcN(hP, 0), lo, hi, cutV[p], c);
        const Cells xln = cells(fM, mcN(hN, 1), lo, hi, cutV[p], c), xlp = cells(fM, mcN(hP, 1), lo, hi, cutV[p], c);
        const Cells xlnP = cells(fM, mcN(hN, 1), wLo[0], wHi[NW - 1], cutV[p], c), xlpP = cells(fM, mcN(hP, 1), wLo[0], wHi[NW - 1], cutV[p], c);
        const Fac xB = factors(xbn, xbp), xL = facL(xln, xlp, xlnP, xlpP); double xs[6]; startFrom(xbn, xln, xbp, xlp, xB, xL, a.all(), b2.all(), xs);
        const Sol X = solve(a, b2, xB, xL, xs); printf(" %.3f", X.ok ? X.ebT : -1.);
      }
      printf("\n");
    }
  }
  {
    TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagEffSystem8_PF_pp_ptRel%s%s.root", repo, TString::Format("%.1f", ptRelCut).ReplaceAll(".", "p").Data(), poolCL ? "" : "_clPerWindow"), "RECREATE");
    for(int p = 0; p < NWP; p++) for(TH1D *h : {hD[p], hDs[p], hM[p], hFD[p], hFM[p]}) h->Write();
    TNamed info("info", Form("pp PF CSVv2 b-tag efficiency of muon jets with an away jet, System8 (ptRel > %.1f GeV muon tagger, away jet CSVv2 > 0.84), PYTHIA correlation factors. data: %s. MC: %s", ptRelCut, dataName, mcName)); info.Write();
    fo->Close();
  }

  // ---- figure: one column per working point; top eps_b (System8 filled, ptRel-fit open, IP3D-fit cross, PYTHIA line), bottom data / MC
  TCanvas *cv = new TCanvas("cvS8", "", 2400, 1150);
  const double lm = 0.07, rm = 0.01, bm = 0.15, tm = 0.08, yS = bm + 0.34*(1. - bm - tm), cw = (1. - lm - rm)/NWP;
  const char *hexWP[NWP] = {okabeHex[5], okabeHex[1], okabeHex[2], okabeHex[6]};
  TLegend *lg = nullptr;
  for(int p = 0; p < NWP; p++){
    const double x0 = p == 0 ? 0. : lm + p*cw, x1 = p == NWP - 1 ? 1. : lm + (p + 1)*cw;
    TPad *pt = new TPad(Form("pt%d", p), "", x0, yS, x1, 1.), *pb = new TPad(Form("pb%d", p), "", x0, 0., x1, yS);
    const double lmP = p == 0 ? lm/(x1 - x0) : 0., rmP = p == NWP - 1 ? rm/(x1 - x0) : 0.;
    for(TPad *q : {pt, pb}){ q->SetLeftMargin(lmP); q->SetRightMargin(rmP); q->SetTicks(1, 1); q->SetFillStyle(4000); cv->cd(); q->Draw(); }
    pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.); pb->SetTopMargin(0.); pb->SetBottomMargin(bm/yS);
    const int c = TColor::GetColor(hexWP[p]);
    // pixel fonts (43): the pads differ in width, so NDC sizes would differ panel to panel
    pb->cd(); TH1F *f2 = gPad->DrawFrame(ed[0], 0.45, ed[NW], 1.35);
    pt->cd(); TH1F *fr = gPad->DrawFrame(ed[0], 0., ed[NW], 1.25);
    for(TH1F *f : {fr, f2}) for(TAxis *ax : {f->GetXaxis(), f->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(34); ax->SetTitleFont(43); ax->SetTitleSize(38); ax->SetNdivisions(505); }
    fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->ChangeLabel(1, -1, 0.);
    if(p > 0){ fr->GetYaxis()->SetLabelSize(0); f2->GetYaxis()->SetLabelSize(0); }
    if(p < NWP - 1) f2->GetXaxis()->ChangeLabel(-1, -1, 0.);
    f2->GetYaxis()->ChangeLabel(-1, -1, 0.); f2->GetXaxis()->SetTickLength(0.07);
    if(p == 0){ fr->GetYaxis()->SetTitle("#varepsilon_{b}^{CSVv2}, muon-tagged b jets"); fr->GetYaxis()->SetTitleOffset(2.2);
                f2->GetYaxis()->SetTitle("data / MC"); f2->GetYaxis()->SetTitleOffset(2.2); }
    if(p == NWP - 1){ f2->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)"); f2->GetXaxis()->SetTitleOffset(2.4); }
    pb->cd();
    TLine *u = new TLine(ed[0], 1., ed[NW], 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
    pt->cd(); TH1D *m = (TH1D*) hM[p]->Clone(Form("mS8_%d", p)); styleLine(m, hexWP[p], 4); m->Draw("HIST SAME");
    // other methods' MC differs slightly (all jets, not the n sample): each ratio uses its own MC
    auto graphs = [&](TH1 *e, TH1 *em, int mk, double sz, int lw){
      TGraphErrors *g = new TGraphErrors(), *r = new TGraphErrors();
      for(int b = 1; b <= e->GetNbinsX(); b++){ const double x = e->GetBinCenter(b); if(x < ed[0] || x > ed[NW] || e->GetBinContent(b) == 0.) continue;
        g->SetPoint(g->GetN(), x, e->GetBinContent(b)); g->SetPointError(g->GetN() - 1, 0., e->GetBinError(b));
        const double mc = em->GetBinContent(em->FindBin(x)); if(mc > 0.){ r->SetPoint(r->GetN(), x, e->GetBinContent(b)/mc); r->SetPointError(r->GetN() - 1, 0., e->GetBinError(b)/mc); } }
      for(TGraphErrors *q : {g, r}){ q->SetMarkerColor(c); q->SetLineColor(c); q->SetMarkerStyle(mk); q->SetMarkerSize(sz); q->SetLineWidth(lw); }
      pt->cd(); g->Draw("PZ SAME"); pb->cd(); r->Draw("PZ SAME"); return g; };
    TGraphErrors *gP = nullptr, *gI = nullptr;
    if(fP){ TH1 *a = (TH1*) fP->Get(Form("h_effB_data_%s_pp", wpName[p])), *b = (TH1*) fP->Get(Form("h_effB_MC_%s_pp", wpName[p])); if(a && b) gP = graphs(a, b, 24, 2.0, 2); }
    if(fI){ TH1 *a = (TH1*) fI->Get(Form("h_effB_data_%s_pp", wpName[p])), *b = (TH1*) fI->Get(Form("h_effB_MC_%s_pp", wpName[p])); if(a && b) gI = graphs(a, b, 28, 2.2, 2); }
    TGraphErrors *gS = graphs(hD[p], hM[p], markFilledSquare, 2.6, 3);
    pt->cd(); TLatex t; t.SetNDC(); t.SetTextFont(63); t.SetTextSize(40); t.SetTextAlign(13);
    t.DrawLatex(lmP + 0.05, 1. - tm/(1. - yS) - 0.04, Form("CSVv2 > %.2f", cutV[p]));
    if(p == 0){
      lg = makeLegend(lmP + 0.04, 0.03, 0.98, 0.33, 0.048); lg->SetTextFont(43); lg->SetTextSize(32);
      TGraphErrors *k1 = (TGraphErrors*) gS->Clone(), *k2 = gP ? (TGraphErrors*) gP->Clone() : nullptr, *k3 = gI ? (TGraphErrors*) gI->Clone() : nullptr;
      for(TGraphErrors *k : {k1, k2, k3}) if(k){ k->SetMarkerColor(kBlack); k->SetLineColor(kBlack); }
      lg->AddEntry(k1, "System8", "pe");
      if(k2) lg->AddEntry(k2, "#it{p}_{T}^{rel} fits, tag / untag", "pe");
      if(k3) lg->AddEntry(k3, "ln|IP_{3D}| fits, tag / untag", "pe");
      TH1D *k4 = new TH1D("kS8m", "", 1, 0, 1); styleLine(k4, hexData, 4); lg->AddEntry(k4, "PYTHIA", "l");
      lg->Draw();
    }
    pt->cd(); gPad->RedrawAxis(); pb->cd(); gPad->RedrawAxis();
  }
  cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(61); a.SetTextSize(0.040); a.DrawLatex(lm, 1. - tm + 0.02, "CMS"); a.SetTextFont(52); a.SetTextSize(0.032); a.DrawLatex(lm + 0.06, 1. - tm + 0.02, "Internal");
  a.SetTextFont(42); a.SetTextAlign(31); a.DrawLatex(1. - rm, 1. - tm + 0.02, Form("pp 5.02 TeV, muon-tagged PF jets; System8: away jet CSVv2 > 0.84, muon #it{p}_{T}^{rel} > %.1f GeV", ptRelCut));
  const TString out = figDir + "tagEffSystem8_pp_ptRel" + TString::Format("%.1f", ptRelCut).ReplaceAll(".", "p") + (poolCL ? "" : "_clPerWindow") + ".pdf";
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
