// CSVv2 b-tag efficiency of muon-tagged jets inferred from separate muon ln|IP3D| template fits to the tagged and
// untagged jets, pp PF (2026-10-27, user: "Calculate the ln(ip3d) efficiency from tagged / untagged b fits. I.e.
// combine with CSVv2 but fit ip3d instead of ptrel"; "don't worry about smearing templates at the moment"):
//   eps_b = f_b^tag N^tag / (f_b^tag N^tag + f_b^untag N^untag)
// as plotCSVv2TagEffFromFits_PF.C, with the ptRel fit replaced by the IP3D fit of CMS BTV-12-001 Sec. 5.1:
// ln|IP3D| over the full axis, b vs c + light with c / light at the PYTHIA ratio OF THAT CATEGORY. Fit: chi2 of fixed
// normalized shapes, Pearson variance (expectation + both templates' statistical variance, floored at 1; every bin with
// data or template content, at every f), f_b scanned on [0, 1]
// in 0.001 steps, error = half the Delta chi2 = 1 interval (one-sided at a limit). TFractionFitter is NOT used: on
// these samples it fails to converge (status 3, 'did not find solution for t_i') and returned f_b of 0 or 1 where
// the chi2 is well defined (2026-10-27, tagged 0.84: 0.89-1.00 +- 0.02-0.04). Three free templates do not work
// either: inside a CSVv2 category b and c have nearly the same IP shape (b vs c+light separation 0.03-0.13, against
// 0.16-0.23 for all jets: the tagger has used most of the IP information).
// Inputs: the 2026-10-27 pp SingleMuon and PYTHIA scans, h_muLnIP3D_recoJetPt_csvV2_..., split on the CSVv2
// working-point category axis (tagged = CSVv2 > wp; untagged = below, incl. no discriminant). Templates: raw
// PYTHIA (NO IP-resolution smearing; studyMuonIP3DFit_pp_PF.C shows the data want ~8 um), b = b + g->bb, c,
// light = u+d+s+g. Fit code: studyMuonIP3DFit_pp_PF.C (included).
// CAVEAT: CSVv2 is built from track impact parameters (the muon's among them), so the tagged / untagged split and
// the IP3D shape are correlated in a way the ptRel version is not; the templates carry that correlation only as
// far as PYTHIA models it.
// Compared with the ptRel-inferred efficiency (plotCSVv2TagEffFromFits_PF.C output) and the PYTHIA eps_b.
// THREE TEMPLATES (argument true, the default since 2026-10-27, user: "fit with light and c separate templates"): b,
// c and light each free (f_light = 1 - f_b - f_c), the same chi2 on a 0.002 grid over the allowed triangle, f_b
// error = the profile Delta chi2 = 1 interval over f_c. (false = b vs c + light at the PYTHIA ratio, as above.)
// FIXED UNTAGGED LIGHT (2nd argument >= 0; 2026-10-27, user: "for the untagged try to fix the light portion above a
// certain range. They SHOULD be more lights"): in the untagged jets of every window starting at or above that jet pT,
// f_light is fixed at PYTHIA's light fraction of that category and window; b and c share the rest. Suffix _fixLight<pT>.
// LIGHT / C PRIOR (3rd argument > 0, relative width; 2026-10-27, user: "keep the templates separate, but constrain the
// light/c ratio to not move too much"): every fit (tagged and untagged, every window) adds [ln(R / R_PYTHIA) / width]^2
// to the chi2, R = f_light / f_c, R_PYTHIA from the templates of that category and window. Suffix _lcPrior<percent>.
// Figures: figures/bPurity/PFJets_pp/IP3D/tagEffFromIP3DFits_pp[_3tpl].pdf (efficiency), tagUntagIP3DFits_pp_wp<cut>[_3tpl...].pdf
// Output:  rootFiles/bPurityResults/csvV2TagEffFromIP3DFits_PF_pp[_3tpl].root; h_purAll_<wp>_pp = the purity of ALL
//          muon-tagged jets, (f_b^tag N^tag + f_b^untag N^untag) / N, for the b-jet fraction (makeIP3DPurityFile_pp_PF.C)
// Usage, from src/plots/bPurity/:  root -l -b -q plotCSVv2TagEffFromIP3DFits_pp_PF.C    (two templates: '...C(false)')
#include "studyMuonIP3DFit_pp_PF.C"

namespace ipeff {
using namespace ipfit;
// b vs (c + light) fit of data d with shapes B, C: chi2 scan in f_b (see the header); pred[0], pred[1] = the
// fitted b and c+light components in data units
Fit chi2Fit(TH1D *d, TH1D *B, TH1D *C, const char *id){
  Fit R; const double N = d->Integral(), nB = B->Integral(), nC = C->Integral(); const int n = d->GetNbinsX();
  if(N <= 0. || nB <= 0. || nC <= 0.) return R;
  int nUsed = 0;
  auto chi = [&](double f, bool count){ double s = 0.; for(int j = 1; j <= n; j++){
      const double b = B->GetBinContent(j)/nB, c = C->GetBinContent(j)/nC, eb = B->GetBinError(j)/nB, ec = C->GetBinError(j)/nC;
      const double dj = d->GetBinContent(j);
      if(dj <= 0. && b <= 0. && c <= 0.) continue;   // the same bins at every f
      const double m = N*(f*b + (1. - f)*c), v = TMath::Max(1., m + N*N*(f*f*eb*eb + (1. - f)*(1. - f)*ec*ec));
      if(count) nUsed++; s += pow(dj - m, 2)/v; } return s; };
  double best = 1e300, fb = 0.; for(int k = 0; k <= 1000; k++){ const double f = 1e-3*k, c = chi(f, false); if(c < best){ best = c; fb = f; } }
  double flo = fb, fhi = fb; for(int k = 0; k <= 1000; k++){ const double f = 1e-3*k; if(chi(f, false) < best + 1.){ flo = TMath::Min(flo, f); fhi = TMath::Max(fhi, f); } }
  chi(fb, true);
  R.ok = true; R.pur = fb; R.epur = 0.5*(fhi - flo); R.chi2 = best; R.ndf = nUsed - 1;
  R.frac[0] = fb; R.frac[1] = 1. - fb; R.efrac[0] = R.efrac[1] = R.epur;
  for(int k = 0; k < 2; k++){ TH1D *t = (TH1D*) (k == 0 ? B : C)->Clone(Form("%s_pred%d", id, k)); t->SetDirectory(nullptr); t->Scale(N*R.frac[k]/t->Integral()); R.pred[k] = t; }
  return R;
}
// ln|IP| in a jet-pT window and CSVv2 range [cLo, cHi) of the IP map (z = CSVv2 category, edges on the cuts)
TH1D* windowCSV(TFile *f, const std::vector<TString> &names, double lo, double hi, double cLo, double cHi, const char *id){
  TH1D *out = nullptr;
  for(const TString &nm : names){
    TH3D *h = nullptr; f->GetObject(nm, h); if(!h){ printf("ERROR: missing %s\n", nm.Data()); return nullptr; }
    const int y1 = h->GetYaxis()->FindBin(lo + 1e-6), y2 = h->GetYaxis()->FindBin(hi - 1e-6);
    const int z1 = h->GetZaxis()->FindBin(cLo + 1e-6), z2 = h->GetZaxis()->FindBin(cHi - 1e-6);
    TH1D *p = h->ProjectionX(Form("%s_p%s", id, nm.Data()), y1, y2, z1, z2, "e"); p->SetDirectory(nullptr);
    if(!out){ out = (TH1D*) p->Clone(id); out->SetDirectory(nullptr); out->Reset(); }
    out->Add(p); delete p;
  }
  return out;
}
// b, c, light each free: chi2 of fixed normalized shapes (as chi2Fit) on a grid in (f_b, f_c), f_b + f_c <= 1;
// pred[0..2] = the fitted b, c, light components in data units
// fixFl >= 0: the light fraction is FIXED at fixFl and only f_b is scanned (f_c = 1 - fixFl - f_b), ndf one more
// lcSig > 0: Gaussian penalty on the light / c ratio, [ln(R / R0) / lcSig]^2, R0 = PYTHIA's ratio of these templates
Fit chi2Fit3(TH1D *d, TH1D *B, TH1D *C, TH1D *L, const char *id, double fixFl = -1., double lcSig = -1.){
  Fit R; const double N = d->Integral(), nB = B->Integral(), nC = C->Integral(), nL = L->Integral(); const int n = d->GetNbinsX();
  if(N <= 0. || nB <= 0.) return R;
  if(nC <= 0. || nL <= 0.){   // an EMPTY template (e.g. no PYTHIA light muon passes CSVv2 > 0.96 at 60-100 GeV): drop it
    if(nC <= 0. && nL <= 0.) return R;
    TH1D *other = nC > 0. ? C : L; Fit r2 = chi2Fit(d, B, other, id);
    const int ko = nC > 0. ? 1 : 2;
    r2.frac[ko] = 1. - r2.pur; r2.frac[3 - ko] = 0.; r2.pred[ko] = r2.pred[1];
    TH1D *z = (TH1D*) B->Clone(Form("%s_pred%d", id, 3 - ko)); z->SetDirectory(nullptr); z->Reset(); r2.pred[3 - ko] = z;
    printf("  %s: %s template empty, fitted with b and %s only\n", id, nC > 0. ? "light" : "c", nC > 0. ? "c" : "light");
    return r2;
  }
  std::vector<double> dj(n), b(n), c(n), l(n), eb(n), ec(n), el(n); std::vector<char> use(n);
  int nUsed = 0;
  for(int j = 0; j < n; j++){ dj[j] = d->GetBinContent(j + 1); b[j] = B->GetBinContent(j + 1)/nB; c[j] = C->GetBinContent(j + 1)/nC; l[j] = L->GetBinContent(j + 1)/nL;
    eb[j] = B->GetBinError(j + 1)/nB; ec[j] = C->GetBinError(j + 1)/nC; el[j] = L->GetBinError(j + 1)/nL;
    use[j] = !(dj[j] <= 0. && b[j] <= 0. && c[j] <= 0. && l[j] <= 0.); if(use[j]) nUsed++; }
  auto chi = [&](double fb, double fc){ const double fl = 1. - fb - fc; double s = 0.;
    for(int j = 0; j < n; j++){ if(!use[j]) continue;
      const double m = N*(fb*b[j] + fc*c[j] + fl*l[j]), v = TMath::Max(1., m + N*N*(fb*fb*eb[j]*eb[j] + fc*fc*ec[j]*ec[j] + fl*fl*el[j]*el[j]));
      s += (dj[j] - m)*(dj[j] - m)/v; }
    if(lcSig > 0.){ const double r = log((fl + 1e-4)/(fc + 1e-4)) - log(nL/nC); s += r*r/(lcSig*lcSig); }
    return s; };
  const int K = 500; double best = 1e300, bb = 0., bc = 0.;
  std::vector<double> prof(K + 1, 1e300);   // min over f_c at each f_b
  if(fixFl >= 0.){ for(int i = 0; i <= K; i++){ const double fb = (double) i/K, fc = 1. - fixFl - fb; if(fc < -1e-9) break; const double x = chi(fb, fc);
      prof[i] = x; if(x < best){ best = x; bb = fb; bc = fc; } } }
  else for(int i = 0; i <= K; i++) for(int k = 0; i + k <= K; k++){ const double fb = (double) i/K, fc = (double) k/K, x = chi(fb, fc);
    if(x < prof[i]) prof[i] = x; if(x < best){ best = x; bb = fb; bc = fc; } }
  double lo = bb, hi = bb; for(int i = 0; i <= K; i++) if(prof[i] < best + 1.){ lo = TMath::Min(lo, (double) i/K); hi = TMath::Max(hi, (double) i/K); }
  R.ok = true; R.pur = bb; R.epur = 0.5*(hi - lo); R.chi2 = best; R.ndf = nUsed - (fixFl >= 0. ? 1 : 2);
  R.frac[0] = bb; R.frac[1] = bc; R.frac[2] = 1. - bb - bc; R.efrac[0] = R.epur;
  TH1D *t3[3] = {B, C, L};
  for(int k = 0; k < 3; k++){ TH1D *t = (TH1D*) t3[k]->Clone(Form("%s_pred%d", id, k)); t->SetDirectory(nullptr); t->Scale(t->Integral() > 0. ? N*R.frac[k]/t->Integral() : 0.); R.pred[k] = t; }
  return R;
}
} // namespace ipeff

void plotCSVv2TagEffFromIP3DFits_pp_PF(bool sepCL = true, double fixLightAbove = -1., double lcConstraint = -1.){
  const bool fixL = sepCL && fixLightAbove >= 0., lcC = sepCL && lcConstraint > 0.;
  const TString sfx = TString(sepCL ? "_3tpl" : "") + (fixL ? Form("_fixLight%.0f", fixLightAbove) : "") + (lcC ? Form("_lcPrior%.0f", 100.*lcConstraint) : "");
  const int nT = sepCL ? 3 : 2;
  using namespace ipeff;
  initPlotStyle();
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
  TFile *fP = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagEffFromFits_PF_fit5.root", repo));
  if(!fD || !fM){ printf("ERROR: inputs\n"); return; }
  if(!fP) printf("NOTE: no ptRel-inferred efficiency file; run plotCSVv2TagEffFromFits_PF.C(5.0) for the comparison\n");
  const TString figDir = Form("%s/figures/bPurity/PFJets_pp/IP3D/", repo); gSystem->mkdir(figDir, true);
  const int NWP = 4; const double cutV[NWP] = {0.54, 0.84, 0.90, 0.96}; const char *wpName[NWP] = {"loose", "medium", "shapes", "tight"};
  const double cMin = -11., cMax = 1.001;

  double ed[NW + 1]; for(int w = 0; w < NW; w++) ed[w] = wLo[w]; ed[NW] = wHi[NW - 1];
  TH1D *hD[NWP], *hM[NWP], *hFT[NWP], *hFU[NWP], *hPA[NWP];
  Fit RT[NWP][NW], RU[NWP][NW]; TH1D *dT[NWP][NW], *dU[NWP][NW]; bool bad[NWP][NW] = {};
  for(int p = 0; p < NWP; p++){
    hD[p] = new TH1D(Form("h_effB_data_%s_pp", wpName[p]), "", NW, ed); hM[p] = new TH1D(Form("h_effB_MC_%s_pp", wpName[p]), "", NW, ed);
    hFT[p] = new TH1D(Form("h_fbTag_%s_pp", wpName[p]), "", NW, ed); hFU[p] = new TH1D(Form("h_fbUntag_%s_pp", wpName[p]), "", NW, ed);
    hPA[p] = new TH1D(Form("h_purAll_%s_pp", wpName[p]), "", NW, ed);   // all muon-tagged jets: (f_b^tag N^tag + f_b^untag N^untag) / N
    for(TH1D *h : {hD[p], hM[p], hFT[p], hFU[p], hPA[p]}) h->SetDirectory(nullptr);
    printf("\n==== CSVv2 %.2f, ln|IP3D| fit (raw PYTHIA, %s):  f_b^tag (N_tag) chi2/ndf | f_b^untag (N_untag) chi2/ndf | eps_b data | eps_b MC | data/MC%s\n", cutV[p], sepCL ? "b / c / light free" : "b vs c+light", sepCL ? " | f_c, f_light tagged ; untagged" : "");
    for(int w = 0; w < NW; w++){
      const double lo = wLo[w], hi = wHi[w];
      dT[p][w] = windowCSV(fD, {hIP}, lo, hi, cutV[p], cMax, Form("dT%d_%d", p, w)); dU[p][w] = windowCSV(fD, {hIP}, lo, hi, cMin, cutV[p], Form("dU%d_%d", p, w));
      TH1D *tT[NF], *tU[NF];
      for(int F = 0; F < NF; F++){ tT[F] = windowCSV(fM, mcNames(hIP, F), lo, hi, cutV[p], cMax, Form("tT%d_%d_%d", p, w, F)); tU[F] = windowCSV(fM, mcNames(hIP, F), lo, hi, cMin, cutV[p], Form("tU%d_%d_%d", p, w, F)); }
      if(!dT[p][w] || !dU[p][w]) return;
      TH1D *clT = (TH1D*) tT[1]->Clone(Form("clT%d_%d", p, w)); clT->Add(tT[2]); TH1D *clU = (TH1D*) tU[1]->Clone(Form("clU%d_%d", p, w)); clU->Add(tU[2]);
      RT[p][w] = sepCL ? chi2Fit3(dT[p][w], tT[0], tT[1], tT[2], Form("T%d_%d", p, w), -1., lcC ? lcConstraint : -1.) : chi2Fit(dT[p][w], tT[0], clT, Form("T%d_%d", p, w));
      double flFix = -1.;   // untagged light fraction fixed at PYTHIA's, from fixLightAbove GeV up
      if(fixL && lo >= fixLightAbove - 1e-6){ const double sU = tU[0]->Integral() + tU[1]->Integral() + tU[2]->Integral(); flFix = sU > 0. ? tU[2]->Integral()/sU : -1.; }
      RU[p][w] = sepCL ? chi2Fit3(dU[p][w], tU[0], tU[1], tU[2], Form("U%d_%d", p, w), flFix, lcC ? lcConstraint : -1.) : chi2Fit(dU[p][w], tU[0], clU, Form("U%d_%d", p, w));
      if(flFix >= 0.) printf("           untagged light fixed at the PYTHIA fraction %.3f\n", flFix);
      const double NT = dT[p][w]->Integral(), NU = dU[p][w]->Integral();
      const double A = RT[p][w].pur*NT, B = RU[p][w].pur*NU;
      const double dA2 = pow(RT[p][w].epur*NT, 2) + RT[p][w].pur*RT[p][w].pur*NT, dB2 = pow(RU[p][w].epur*NU, 2) + RU[p][w].pur*RU[p][w].pur*NU;
      const double e = A + B > 0. ? A/(A + B) : 0., ee = A + B > 0. ? sqrt(B*B*dA2 + A*A*dB2)/pow(A + B, 2) : 0.;
      const double bT = tT[0]->Integral(), bU = tU[0]->Integral(), eM = bT + bU > 0. ? bT/(bT + bU) : 0.;
      hD[p]->SetBinContent(w + 1, e); hD[p]->SetBinError(w + 1, ee); hM[p]->SetBinContent(w + 1, eM);
      hPA[p]->SetBinContent(w + 1, (A + B)/(NT + NU)); hPA[p]->SetBinError(w + 1, sqrt(pow(RT[p][w].epur*NT, 2) + pow(RU[p][w].epur*NU, 2))/(NT + NU));
      hFT[p]->SetBinContent(w + 1, RT[p][w].pur); hFT[p]->SetBinError(w + 1, RT[p][w].epur); hFU[p]->SetBinContent(w + 1, RU[p][w].pur); hFU[p]->SetBinError(w + 1, RU[p][w].epur);
      auto poor = [](const Fit &r){ return !r.ok || (r.ndf > 0 && r.chi2/r.ndf > 2.5); };
      auto atLim = [](const Fit &r){ return r.pur < 0.005 || r.pur > 0.995; };
      bad[p][w] = poor(RT[p][w]) || poor(RU[p][w]) || atLim(RU[p][w]);
      printf("  %3.0f-%3.0f  %.3f+-%.3f (%7.0f) %4.0f/%d | %.3f+-%.3f (%7.0f) %4.0f/%d | %.3f +- %.3f | %.3f | %.2f%s%s\n", lo, hi,
             RT[p][w].pur, RT[p][w].epur, NT, RT[p][w].chi2, RT[p][w].ndf, RU[p][w].pur, RU[p][w].epur, NU, RU[p][w].chi2, RU[p][w].ndf,
             e, ee, eM, eM > 0. ? e/eM : 0., bad[p][w] ? "  (OPEN: poor fit / untagged at limit)" : "", atLim(RT[p][w]) ? "  (tagged at limit)" : "");
      if(sepCL){ const double sT = tT[0]->Integral() + tT[1]->Integral() + tT[2]->Integral(), sU = tU[0]->Integral() + tU[1]->Integral() + tU[2]->Integral();
        printf("           fit b / c / light: tagged %.3f %.3f %.3f ; untagged %.3f %.3f %.3f   PYTHIA: tagged %.3f %.3f %.3f ; untagged %.3f %.3f %.3f\n",
               RT[p][w].frac[0], RT[p][w].frac[1], RT[p][w].frac[2], RU[p][w].frac[0], RU[p][w].frac[1], RU[p][w].frac[2],
               tT[0]->Integral()/sT, tT[1]->Integral()/sT, tT[2]->Integral()/sT, tU[0]->Integral()/sU, tU[1]->Integral()/sU, tU[2]->Integral()/sU); }
    }
  }
  {
    TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagEffFromIP3DFits_PF_pp%s.root", repo, sfx.Data()), "RECREATE");
    for(int p = 0; p < NWP; p++){ hD[p]->Write(); hM[p]->Write(); hFT[p]->Write(); hFU[p]->Write(); hPA[p]->Write(); }
    TNamed info("info", Form("pp PF CSVv2 b-tag efficiency from ln|IP3D| fits (%s, raw PYTHIA) to tagged and untagged jets. data: %s. templates: %s", sepCL ? "b / c / light free" : "b vs c+light at the PYTHIA ratio", dataName, mcName)); info.Write();
    fo->Close();
  }

  // ---- efficiency: top eps_b (IP3D-inferred filled, ptRel-inferred open, MC lines), bottom data / MC
  {
    TCanvas *cv = new TCanvas("cvE", "", 1500, 1300);
    const double lm = 0.13, rm = 0.03, bm = 0.11, tm = 0.07, yS = bm + 0.32*(1. - bm - tm);
    TPad *pt = new TPad("pt", "", 0., yS, 1., 1.), *pb = new TPad("pb", "", 0., 0., 1., yS);
    pt->SetLeftMargin(lm); pt->SetRightMargin(rm); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
    pb->SetLeftMargin(lm); pb->SetRightMargin(rm); pb->SetTopMargin(0.); pb->SetBottomMargin(bm/yS);
    for(TPad *q : {pt, pb}){ q->SetTicks(1, 1); cv->cd(); q->Draw(); }
    const char *hexWP[NWP] = {okabeHex[5], okabeHex[1], okabeHex[2], okabeHex[6]};
    const int markWP[NWP] = {markFilledSquare, markFilledDiamond, markFilledCircle, 34}, openWP[NWP] = {25, 27, 24, 28};
    pt->cd(); TH1F *fr = gPad->DrawFrame(ed[0], 0., ed[NW], 1.55);
    fr->GetYaxis()->SetTitle("b-tag efficiency #varepsilon_{b}^{tag}"); fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleOffset(1.05);
    fr->GetYaxis()->SetLabelSize(0.048); fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->ChangeLabel(1, -1, 0.);
    pb->cd(); TH1F *f2 = gPad->DrawFrame(ed[0], 0.3, ed[NW], 1.5);
    f2->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)"); f2->GetYaxis()->SetTitle("data / MC");
    for(TAxis *ax : {f2->GetXaxis(), f2->GetYaxis()}){ ax->SetLabelSize(0.048*(1. - yS)/yS); ax->SetTitleSize(0.055*(1. - yS)/yS); }
    f2->GetYaxis()->SetTitleOffset(1.05*yS/(1. - yS)); f2->GetXaxis()->SetTitleOffset(1.0); f2->GetYaxis()->SetNdivisions(505);
    TLine *u = new TLine(ed[0], 1., ed[NW], 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
    pt->cd(); TLegend *lg = makeLegend(0.16, 0.62, 0.95, 0.86, 0.040); lg->SetNColumns(2);
    for(int p = 0; p < NWP; p++){
      const int c = TColor::GetColor(hexWP[p]);
      TH1D *m = hM[p]; styleLine(m, hexWP[p], 4); pt->cd(); m->Draw("HIST SAME");
      TGraphErrors *g = new TGraphErrors(), *gb = new TGraphErrors(), *r = new TGraphErrors(), *rb = new TGraphErrors(), *gP = new TGraphErrors(), *rP = new TGraphErrors();
      for(int w = 0; w < NW; w++){
        const double x = hD[p]->GetBinCenter(w + 1), v = hD[p]->GetBinContent(w + 1), ev = hD[p]->GetBinError(w + 1), mc = m->GetBinContent(w + 1);
        TGraphErrors *gg = g, *rr = r;   // every cell fails the fit-quality cut (untagged chi2/ndf 4-6): stated on the figure, not marked per point
        gg->SetPoint(gg->GetN(), x, v); gg->SetPointError(gg->GetN() - 1, 0., ev);
        if(mc > 0.){ rr->SetPoint(rr->GetN(), x, v/mc); rr->SetPointError(rr->GetN() - 1, 0., ev/mc); }
      }
      if(fP){ TH1 *ep = (TH1*) fP->Get(Form("h_effB_data_%s_pp", wpName[p])), *em = (TH1*) fP->Get(Form("h_effB_MC_%s_pp", wpName[p]));
        if(ep && em) for(int b = 1; b <= ep->GetNbinsX(); b++){ const double x = ep->GetBinCenter(b); if(x < ed[0] || x > ed[NW]) continue;
          gP->SetPoint(gP->GetN(), x, ep->GetBinContent(b)); gP->SetPointError(gP->GetN() - 1, 0., ep->GetBinError(b));
          if(em->GetBinContent(b) > 0.){ rP->SetPoint(rP->GetN(), x, ep->GetBinContent(b)/em->GetBinContent(b)); rP->SetPointError(rP->GetN() - 1, 0., ep->GetBinError(b)/em->GetBinContent(b)); } } }
      auto sty = [&](TGraphErrors *q, int mk, double sz){ q->SetMarkerColor(c); q->SetLineColor(c); q->SetMarkerStyle(mk); q->SetMarkerSize(sz); q->SetLineWidth(3); };
      sty(g, markWP[p], 2.4); sty(r, markWP[p], 2.4); sty(gb, openWP[p], 2.4); sty(rb, openWP[p], 2.4); sty(gP, openWP[p], 1.8); sty(rP, openWP[p], 1.8);
      gP->SetLineStyle(1); gP->SetLineWidth(2); rP->SetLineWidth(2);
      pt->cd(); if(gP->GetN()) gP->Draw("PZ SAME"); if(g->GetN()) g->Draw("PZ SAME"); if(gb->GetN()) gb->Draw("PZ SAME");
      pb->cd(); if(rP->GetN()) rP->Draw("PZ SAME"); if(r->GetN()) r->Draw("PZ SAME"); if(rb->GetN()) rb->Draw("PZ SAME");
      TH1D *k = (TH1D*) m->Clone(Form("lk%d", p)); styleH(k, hexWP[p], markWP[p], 2.4); k->SetLineWidth(4); lg->AddEntry(k, Form("CSVv2 > %.2f", cutV[p]), "lp");
    }
    TH1D *k1 = new TH1D("ek1", "", 1, 0, 1), *k2 = new TH1D("ek2", "", 1, 0, 1), *k3 = new TH1D("ek3", "", 1, 0, 1);
    styleH(k1, hexData, markFilledCircle, 2.2); k1->SetLineWidth(3); styleH(k2, hexData, 24, 1.8); k2->SetLineWidth(2); styleLine(k3, hexData, 4);
    lg->AddEntry(k1, "data, ln|IP_{3D}| fits", "pe"); lg->AddEntry(k2, "data, #it{p}_{T}^{rel} fits", "pe"); lg->AddEntry(k3, "MC (PYTHIA templates)", "l");
    pt->cd(); lg->Draw(); gPad->RedrawAxis(); pb->cd(); gPad->RedrawAxis();
    pt->cd(); { TLatex n; n.SetNDC(); n.SetTextFont(42); n.SetTextSize(0.036); n.SetTextAlign(11);
      double cLo = 1e9, cHi = 0.; for(int q = 0; q < NWP; q++) for(int w = 0; w < NW; w++) if(RU[q][w].ndf > 0){ cLo = TMath::Min(cLo, RU[q][w].chi2/RU[q][w].ndf); cHi = TMath::Max(cHi, RU[q][w].chi2/RU[q][w].ndf); }
      n.DrawLatex(0.16, 0.05, Form("ln|IP_{3D}|, raw templates, %s%s; untagged #chi^{2}/ndf %.1f-%.1f", sepCL ? "b / c / light free" : "c / light at PYTHIA ratio", fixL ? Form(", untagged light = PYTHIA from %.0f GeV", fixLightAbove) : (lcC ? Form(", light/c = PYTHIA #pm %.0f%%", 100.*lcConstraint) : ""), cLo, cHi)); }
    cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(61); a.SetTextSize(0.040); a.DrawLatex(lm, 1. - tm + 0.02, "CMS"); a.SetTextFont(52); a.SetTextSize(0.032); a.DrawLatex(lm + 0.095, 1. - tm + 0.02, "Internal");
    a.SetTextFont(42); a.SetTextAlign(31); a.DrawLatex(1. - rm, 1. - tm + 0.02, "pp 5.02 TeV, muon-tagged PF jets, raw IP templates");
    savePdfTight(cv, figDir + "tagEffFromIP3DFits_pp" + sfx + ".pdf");
  }
  // ---- the fits at every working point: tagged (top) and untagged (bottom) per window
  for(int p = 0; p < NWP; p++){
    TCanvas *cv = new TCanvas(Form("cvF%d", p), "", 2600, 1300);
    GridPads g = makeGridPads(cv, NW, 2, 0.06, 0.01, 0.10, 0.10);
    for(int row = 0; row < 2; row++) for(int w = 0; w < NW; w++){
      g.at(w, row)->cd();
      TH1D *dd = row == 0 ? dT[p][w] : dU[p][w]; const Fit &R = row == 0 ? RT[p][w] : RU[p][w];
      const double nd = dd->Integral(); TH1D *d = (TH1D*) dd->Clone(Form("fd%d_%d_%d", p, row, w)); d->Scale(1./nd);
      THStack *st = new THStack(Form("fs%d_%d_%d", p, row, w), ""); double ym = d->GetMaximum();
      TH1D *tot = nullptr;
      for(int F = nT - 1; F >= 0; F--){ TH1D *c = (TH1D*) R.pred[F]->Clone(Form("fc%d_%d_%d_%d", p, row, w, F)); c->Scale(1./nd); const int col = nT == 3 ? colF[F] : (F == 0 ? colF[0] : kAzure - 9); c->SetFillColor(col); c->SetLineColor(col); st->Add(c);
        if(!tot) tot = (TH1D*) c->Clone(Form("ft%d_%d_%d", p, row, w)); else tot->Add(c); }
      ym = TMath::Max(ym, tot->GetMaximum());
      TH1F *fr = gPad->DrawFrame(-10., 0., 0., 1.35*ym); g.styleFrame(fr, w, row, 0.055);
      fr->GetYaxis()->SetLabelSize(w == 0 ? 0.055 : 0.);
      st->Draw("HIST SAME"); styleH(d, hexData, markFilledCircle, 1.3); d->SetLineWidth(2); d->Draw("E1 X0 SAME"); gPad->RedrawAxis();
      if(row == 0) g.text(w, row, 0.08, Form("%.0f-%.0f GeV", wLo[w], wHi[w]), 0.065, 62);
      g.text(w, row, row == 0 ? 0.18 : 0.08, Form("f_{b} = %.2f #pm %.2f", R.pur, R.epur), 0.055);
      g.text(w, row, row == 0 ? 0.28 : 0.18, Form("#chi^{2}/ndf = %.0f/%d", R.chi2, R.ndf), 0.050);
    }
    cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(62); a.SetTextSize(0.028); a.SetTextAngle(90); a.SetTextAlign(22);
    const double yMidR = g.bm + 0.75*(1. - g.bm - g.tm), yMidR2 = g.bm + 0.25*(1. - g.bm - g.tm);
    a.DrawLatex(0.012, yMidR, Form("tagged, CSVv2 > %.2f", cutV[p])); a.DrawLatex(0.012, yMidR2, Form("untagged, CSVv2 < %.2f", cutV[p]));
    a.SetTextAngle(0); a.SetTextFont(42); a.SetTextAlign(31); a.DrawLatex(1. - 0.01, 0.025, "muon ln(|IP_{3D}| [cm])");
    TLegend *lg = makeLegend(0.40, 0.92, 0.95, 0.96, 0.028); lg->SetNColumns(nT + 1);
    TH1D *k0 = new TH1D(Form("fk0_%d", p), "", 1, 0, 1); styleH(k0, hexData, markFilledCircle, 1.3); lg->AddEntry(k0, "data", "pe");
    { TH1D *k = new TH1D(Form("fk1_%d", p), "", 1, 0, 1); k->SetFillColor(colF[0]); k->SetLineColor(colF[0]); lg->AddEntry(k, "b jets", "f");
      if(nT == 3) for(int F = 1; F < NF; F++){ TH1D *kk = new TH1D(Form("fk%d_%d", F + 1, p), "", 1, 0, 1); kk->SetFillColor(colF[F]); kk->SetLineColor(colF[F]); lg->AddEntry(kk, Form("%s jets", flName[F]), "f"); }
      else { TH1D *k2 = new TH1D(Form("fk2_%d", p), "", 1, 0, 1); k2->SetFillColor(kAzure - 9); k2->SetLineColor(kAzure - 9); lg->AddEntry(k2, "c + light jets", "f"); } }
    lg->Draw();
    g.cmsLabel(cv, "Internal", "", 1.1);
    savePdfTight(cv, figDir + "tagUntagIP3DFits_pp_wp" + TString::Format("%.2f", cutV[p]).ReplaceAll(".", "p") + sfx + ".pdf");
  }
  printf("\nfigures in %s\n", figDir.Data());
}
