// b-purity C-FRACTION systematic REMEASURED with template toys and SMOOTHED OVER JET pT (2026-11-19, user: "c-fraction
// systematic: we need to remeasure and smooth it out"). Same recipe as the purity JES / JER (refitPurityJESJER_migrate_PF.C,
// smoothPurityJESJER_PF.C):
//   per system and window the nominal 2D fit (pmig::pfit: 4-category HistFactory, or the simple surface fit with
//   PURITY_FIT_SURFACE, see refitPurityJESJER_migrate_PF.C) with the c template yield x m, m = 0.8, 0.9, 1.1, 1.2
//   (scaleFl, as systematics_CSVv2_2D_PF.C), data fixed; signed shift d_m = P(m) / P - 1
//   template toys: every template cell w x Poisson(N_eff) (pmig::fluct via an identity migration), the SAME fluctuated
//   templates for the nominal and the four c scalings of a toy; toy RMS of each d_m
//   smoothing: per system and m, d_m(pT) = a + b ln(pT / 100 GeV) over 80-300 GeV, weights 1 / sigma^2 with sigma = the
//   RELATIVE STAT. ERROR OF THE NOMINAL PURITY in the window (2026-11-19, user: "inversely weighted by the size of their stat
//   error"; nToy = 0, no toys, the default); with nToy > 0 sigma = the toy RMS of d_m with a 0.25% floor (the first version); the stored signed
//   h_varRel_cMult_<k> (k = 0..3 for m = 0.8, 0.9, 1.1, 1.2) = the fit at each bin centre (pT clamped to 80-300, buffer
//   bins take the edge values), h_sysRel_cMult = max_k |fit|
// toy = 0 reproduces the stored cMult of the purity file (checked, printed).
// Writes a SOURCE file for src/systematics/replacePuritySources_PF.C (copies the purity files with these sources swapped
// in and the totals rebuilt), and a figure (points +- toy RMS or purity stat. error, fits, the assigned
// uncertainty as a gray band; 2026-12-07 user, which replaced the dashed envelope and the "current" overlay).
// Usage, from src/plots/bPurity/:
//   root -l -b -q -e '#define BJET_PT_7BINS 1' 'refitPurityCMult_PF.C(0, "_csvV2_2D7bins")'  (no toys, purity stat.-error weights; outputs _statW)
// 3rd argument src (2026-11-19, user: the pp purity systematic "still looks jagged", from g->bb): "cMult" (default) or "bGS"
//   (g->bb share x 0.94 / 1.41 of the nominal natural x 1.175, templates rebuilt, as systematics_CSVv2_2D_PF.C), same
//   smoothing; outputs purityBGS_smooth_PF..., h_varRel_bGS_<k>, h_sysRel_bGS.
// src "fakeMuJet" (2026-11-19, user: "same with uncorrelated mu jet pairs systematic"): the PbPb purity without the
//   per-event mu-jet pair subtraction (fakeSubPerEvt = false), one variation, unsigned in the purity files (the shift is
//   positive everywhere); pp written as 0.
// src "lightMult" (2026-11-22, the simple surface fit's correlated source, user 2026-11-16: light x 0.8-1.2 replaces
//   the c yield): light template yield x m, same smoothing, stored under the chain's names h_sysRel_cMult / h_varRel_cMult_<k>
//   (output purityLightMult_smooth_PF...).
// 4th argument envelope = true: the monotonic envelope below replaces |fit| where the fit crosses zero (outputs _env).
// Output: rootFiles/systematics/purity<CMult|BGS>_smooth_PF[_7bins]_<statW|toys<n>>.root, figures/bPurity/PFJets_PbPb/csvV2/purity<CMult|BGS>/
#include "refitPurityJESJER_migrate_PF.C"
#include "smoothPurityJESJER_PF.C"
#include "TBox.h"

void refitPurityCMult_PF(int nToy = 0, TString purTag = "_csvV2_2D7bins", TString src = "cMult", bool envelope = false){
  const bool isGS = src == "bGS", isFake = src == "fakeMuJet", isLight = src == "lightMult";
  if(!isGS && !isFake && !isLight && src != "cMult"){ printf("ERROR: src cMult, lightMult, bGS or fakeMuJet\n"); return; }
  const TString Src = isGS ? "BGS" : isFake ? "FakeMuJet" : isLight ? "LightMult" : "CMult";
  const TString key = isLight ? TString("cMult") : src;   // histogram names: the light yield is stored as the chain's correlated c / light source
  using namespace csys2d; using namespace pmig;
  RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);
  setvbuf(stdout, nullptr, _IOLBF, 0);
  if(!setFitCats()){ printf("ERROR: categories\n"); return; }
  setJetCollection("PFJets"); initPlotStyle();
  nFit = (int)(5./ptRelBW + 0.5); gsMult = 1.175;
  dPP = jeuDelta("/home/clayton/Analysis/code/bJetRaaAnalysis/JetEnergyCorrections/Spring18_ppRef5TeV_V6_MC_Uncertainty_AK4PF.txt");
  dAA = dPP;   // unused by the identity migration
  fDpp = TFile::Open(Form("%s/%s", repo, dataName)); fMpp = TFile::Open(Form("%s/%s", repo, mcName)); fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  TFile *fS0[NS]; for(int s = 0; s < NS; s++){ fS0[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s]))); fS[s] = fS0[s]; }
  TFile *fPpp = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_total_PFJets_pp%s.root", repo, purTag.Data()));
  TFile *fPAA = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_PFJets_PbPb%s.root", repo, purTag.Data()));
  if(!fDpp || !fMpp || !fDAA || !fS0[0] || !fS0[1] || !fS0[2] || !fPpp || !fPAA){ printf("ERROR: inputs\n"); return; }
  const int NM = isGS ? 2 : isFake ? 1 : 4; const double multC[4] = {0.8, 0.9, 1.1, 1.2}, multG[2] = {0.94, 1.41}, multF[1] = {0.}; const double *mult = isGS ? multG : isFake ? multF : multC;
  const double gsNom = 1.175;
  // d[toy][m][sy][w], toy 0 = the unfluctuated templates
  double relStat[NSY][NW] = {};   // relative stat. error of the nominal purity (toy 0)
  std::vector<std::vector<std::vector<std::vector<double>>>> d(nToy + 1, std::vector<std::vector<std::vector<double>>>(NM, std::vector<std::vector<double>>(NSY, std::vector<double>(NW, 0.))));
  TFile *fMpp0 = fMpp;
  for(int t = 0; t <= nToy; t++){
    TMemFile *mpp = nullptr, *mAA[NS] = {};
    if(t > 0){
      mpp = migVariant(fMpp0, true, 0, 0., 5000 + 10*t, t); if(!mpp) return;
      for(int s = 0; s < NS; s++){ mAA[s] = migVariant(fS0[s], false, 0, 0., 5000 + 10*t + s + 1, t); if(!mAA[s]) return; }
      fMpp = mpp; for(int s = 0; s < NS; s++) fS[s] = mAA[s];
    }
    for(int sy = 0; sy < NSY; sy++) for(int w = 0; w < NW; w++){
      Win X; if(!build(sy, w, X)) return;
      const PE r0 = pfit(X); const double p0 = r0.p; if(t == 0) relStat[sy][w] = p0 > 0. ? r0.e/p0 : 0.;
      for(int k = 0; k < NM; k++){
        if(isGS){ gsMult = mult[k]; Win Y; const bool ok = build(sy, w, Y); gsMult = gsNom; if(!ok) return; d[t][k][sy][w] = pfit(Y).p/p0 - 1.; }
        else if(isFake){ if(sy == 0){ d[t][k][sy][w] = 0.; continue; }   // PbPb only: the purity WITHOUT the per-event mu-jet pair subtraction
          fakeSubPerEvt = false; Win Y; const bool ok = build(sy, w, Y); fakeSubPerEvt = true; if(!ok) return; d[t][k][sy][w] = pfit(Y).p/p0 - 1.; }
        else { Win Y = X; scaleFl(Y, isLight ? 2 : 1, mult[k]); d[t][k][sy][w] = pfit(Y).p/p0 - 1.; } }
    }
    if(t > 0){ fMpp = fMpp0; for(int s = 0; s < NS; s++) fS[s] = fS0[s]; mpp->Close(); delete mpp; for(int s = 0; s < NS; s++){ mAA[s]->Close(); delete mAA[s]; } printf("toy %d / %d done\n", t, nToy); }
  }

  const bool b7 = NW == 8;
  const TString tag = TString(b7 ? "_7bins" : "") + (nToy > 0 ? TString(Form("_toys%d", nToy)) : TString("_statW")) + (envelope ? "_env" : "") + fitTag;
  // ENVELOPE (2026-11-19, user: "make an envelope that takes care of the crossing zero point. It should progress smoothly
  // (or approximately smooth / monotonic) with jet pT"): |fit| is convex in ln pT (a line, or a V where it crosses zero), so
  // the CHORD of |fit| between the first and the last reported window centre (85 and 175 GeV on the 7-bin axis, 90 and 175
  // on 4 bins), straight in ln pT, lies on or above |fit| and is monotonic; envelope E = max(|fit|, chord), the chord held at
  // its end values outside the reported range (where |fit| takes over again). Without a zero crossing |fit| is itself a
  // line and E = |fit|. The stored signed variation is sign(fit) x E, so the opposite-signed multipliers still give +-E.
  int wA = 0, wB = 0; for(int w = 0; w < NW; w++) if(wHi[w] <= 200. + 1e-6) wB = w;
  const double xA = 0.5*(wLo[wA] + wHi[wA]), xB = 0.5*(wLo[wB] + wHi[wB]);
  auto envOf = [&](const psm::Fit &f, double x){ const double a = fabs(psm::val(f, xA)), b = fabs(psm::val(f, xB)), xc = TMath::Max(xA, TMath::Min(xB, x));
    const double chord = a + (b - a)*log(xc/xA)/log(xB/xA); return TMath::Max(fabs(psm::val(f, x)), chord); };
  TFile *fo = TFile::Open(Form("%s/rootFiles/systematics/purity%s_smooth_PF%s.root", repo, Src.Data(), tag.Data()), "RECREATE");
  std::vector<double> ed; for(int w = 0; w < NW; w++) ed.push_back(wLo[w]); ed.push_back(wHi[NW - 1]);
  const char *sysTag[NSY] = {"pp", "C1", "C2", "C3", "C4"};   // sy index
  const int order[NSY] = {0, 4, 3, 2, 1}; const char *name[NSY] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  TCanvas *cv = new TCanvas("cvCM", "", 2200, 700);
  GridPads g = makeGridPads(cv, 5, 1, 0.082, 0.024, 0.22, 0.13);
  printf("\n%s source: d_m = P(var x m) / P - 1 (%%), +- the fit sigma (toy RMS or purity stat. error), and the smooth fit a + b ln(pT/100)\n", src.Data());
  for(int q = 0; q < NSY; q++){
    const int sy = order[q]; const TString sx = sy == 0 ? TString("") : TString(Form("_%s", sysTag[sy]));
    TFile *ft = sy == 0 ? fPpp : fPAA;
    TH1 *tpl = (TH1*) ft->Get("h_sysRel_" + key + sx); if(!tpl){ printf("ERROR: h_sysRel_%s%s\n", key.Data(), sx.Data()); return; }
    TH1D *oS = new TH1D("h_sysRel_" + key + sx, "smoothed " + src + ";jet p_{T} (GeV);relative", tpl->GetNbinsX(), tpl->GetXaxis()->GetXbins()->GetArray()); oS->SetDirectory(fo);
    g.at(q, 0)->cd();
    TH1F *fr = gPad->DrawFrame(80., -10., 300., 16.); g.styleFrame(fr, q, 0, 0.075);
    std::vector<std::pair<TObject*, TString>> later;   // drawn after the assigned band, which needs every variation first
    printf("  %s\n", name[q]);
    for(int k = 0; k < NM; k++){
      TH1D *y = new TH1D(Form("h_shift_%s_%d%s", key.Data(), k, sx.Data()), ";jet p_{T} (GeV);P(var) / P - 1", NW, ed.data()), *e = (TH1D*) y->Clone(Form("h_sigma_%s_%d%s", key.Data(), k, sx.Data()));
      y->SetDirectory(fo); e->SetDirectory(fo);
      for(int w = 0; w < NW; w++){
        double m1 = 0., m2 = 0.; for(int t = 1; t <= nToy; t++){ m1 += d[t][k][sy][w]; m2 += d[t][k][sy][w]*d[t][k][sy][w]; }
        const double r = nToy > 1 ? sqrt(TMath::Max(0., (m2 - m1*m1/nToy)/(nToy - 1))) : relStat[sy][w];
        y->SetBinContent(w + 1, d[0][k][sy][w]); e->SetBinContent(w + 1, r);
      }
      psm::Fit f = psm::fit(y, e, nToy > 1 ? 0.0025 : 0.);   // toys: 0.25% floor in quadrature; no toys: the purity stat. error alone
      TH1D *oV = new TH1D(Form("h_varRel_%s_%d%s", key.Data(), k, sx.Data()), Form("smoothed %s x %.2f;jet p_{T} (GeV);P_{var} / P - 1", src.Data(), mult[k]), tpl->GetNbinsX(), tpl->GetXaxis()->GetXbins()->GetArray()); oV->SetDirectory(fo);
      TH1 *cur = (TH1*) ft->Get(Form("h_varRel_%s_%d%s", key.Data(), k, sx.Data()));
      if(isFake) cur = tpl;   // unsigned |without / with - 1| (the subtraction lowers P, so the shift is positive)
      for(int i = 1; i <= oV->GetNbinsX(); i++){ const double x = oV->GetBinCenter(i), vf = psm::val(f, x), v = envelope ? (vf < 0. ? -1. : 1.)*envOf(f, x) : vf; oV->SetBinContent(i, v); oV->SetBinError(i, psm::err(f, x)); oS->SetBinContent(i, TMath::Max(oS->GetBinContent(i), fabs(v))); }
      printf("    %s x %.2f  fit a %+5.2f +- %4.2f  b %+5.2f +- %4.2f  chi2 %4.1f / %d |", isGS ? "g->bb" : isFake ? "no pair sub. (x)" : isLight ? "light" : "c", mult[k], 100*f.a, 100*sqrt(f.caa), 100*f.b, 100*sqrt(f.cbb), f.chi2, f.ndf);
      for(int w = 0; w < NW; w++) printf(" %+5.2f+-%4.2f", 100*y->GetBinContent(w + 1), 100*e->GetBinContent(w + 1));
      double maxDiff = 0.; if(cur) for(int w = 0; w < NW; w++){ const double xc = 0.5*(wLo[w] + wHi[w]); maxDiff = TMath::Max(maxDiff, fabs(cur->GetBinContent(cur->FindBin(xc)) - d[0][k][sy][w])); }
      printf("  [stored - remeasured max %.1e]\n", maxDiff);
      // draw m = 0.8 and 1.2 only (0.9 / 1.1 are half of them)
      if(k == 0 || (k == NM - 1 && NM > 1)){
        const char *hx = k == 0 ? okabeHex[5] : okabeHex[1];
        const int NP = 50; TGraph *ln = new TGraph(NP); TGraphErrors *bd = new TGraphErrors(NP);
        for(int j = 0; j < NP; j++){ const double x = 80. + 220.*j/(NP - 1); ln->SetPoint(j, x, 100*psm::val(f, x)); bd->SetPoint(j, x, 100*psm::val(f, x)); bd->SetPointError(j, 0., 100*psm::err(f, x)); }
        (void) bd;   // no band: with stat.-error weights it spans the panel
        ln->SetLineColor(TColor::GetColor(hx)); ln->SetLineWidth(4); later.push_back({ln, "L SAME"});
        TGraphErrors *pt = new TGraphErrors(); for(int w = 0; w < NW; w++){ pt->SetPoint(w, 0.5*(wLo[w] + wHi[w]), 100*y->GetBinContent(w + 1)); pt->SetPointError(w, 0., 100*e->GetBinContent(w + 1)); }
        pt->SetMarkerStyle(k == 0 ? 20 : 21); pt->SetMarkerSize(1.6); pt->SetMarkerColor(TColor::GetColor(hx)); pt->SetLineColor(TColor::GetColor(hx)); pt->SetLineWidth(1); later.push_back({pt, "P SAME"});
      }
    }
    // assigned uncertainty (+- the stored h_sysRel) over the reported 80-300 GeV, behind the fits and points
    for(int i = 1; i <= oS->GetNbinsX(); i++){ const double lo = oS->GetXaxis()->GetBinLowEdge(i), hi = oS->GetXaxis()->GetBinUpEdge(i), v = 100*oS->GetBinContent(i);
      if(lo < 80. - 1e-6 || hi > 300. + 1e-6 || v <= 0.) continue;
      TBox *bx = new TBox(lo, -v, hi, v); bx->SetFillColorAlpha(TColor::GetColor("#808080"), 0.35); bx->SetLineWidth(0); bx->Draw(); }
    TLine l0; l0.SetLineColor(kGray + 2); l0.SetLineStyle(2); l0.SetLineWidth(2); l0.DrawLine(80., 0., 300., 0.);
    for(auto &o : later) o.first->Draw(o.second);
    gPad->RedrawAxis(); g.text(q, 0, 0.11, name[q], 0.095, 62);
    printf("    assigned |max| at bin centres:"); for(int i = 1; i <= oS->GetNbinsX(); i++) printf(" %.2f", 100*oS->GetBinContent(i)); printf("  (current:"); for(int i = 1; i <= tpl->GetNbinsX(); i++) printf(" %.2f", 100*tpl->GetBinContent(i)); printf(")\n");
  }
  g.at(0, 0)->cd();
  { TLegend *lg = makeLegend(g.frameLeft(0) + 0.04, 0.575, 0.99, 0.735);
    lg->SetTextSize(0.056); lg->SetMargin(0.15);   // pp shifts stay within +-4%: the top of the panel is free
    TGraphErrors *a = new TGraphErrors(), *b = new TGraphErrors(); a->SetMarkerStyle(20); b->SetMarkerStyle(21); a->SetMarkerColor(TColor::GetColor(okabeHex[5])); b->SetMarkerColor(TColor::GetColor(okabeHex[1]));
    a->SetMarkerSize(1.6); b->SetMarkerSize(1.6); a->SetLineColor(TColor::GetColor(okabeHex[5])); b->SetLineColor(TColor::GetColor(okabeHex[1])); a->SetLineWidth(4); b->SetLineWidth(4);
    const char *vlab = isGS ? "g#rightarrowb#bar{b}" : isLight ? "light" : "c";
    if(isFake) lg->AddEntry(a, "no pair subtraction", "pl");
    else { lg->AddEntry(a, Form("%s #times %.2f", vlab, mult[0]), "pl"); lg->AddEntry(b, Form("%s #times %.2f", vlab, mult[NM - 1]), "pl"); }
    TBox *bk = new TBox(0, 0, 1, 1); bk->SetFillColorAlpha(TColor::GetColor("#808080"), 0.35); bk->SetLineWidth(0); lg->AddEntry(bk, "assigned uncertainty", "f");
    lg->Draw(); }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "purity shift (%)", 0.085, 0.028, 0.03);
  g.cmsLabel(cv, "Internal", isGS ? "b purity, g#rightarrowb#bar{b} share varied, data fixed" : isFake ? "b purity, no #mu-jet pair subtraction" : isLight ? "b purity, light-template yield varied, data fixed" : "b purity, c-template yield varied, data fixed", 1.8);
  const TString dir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/purity%s/", repo, Src.Data()); gSystem->mkdir(dir, true);
  savePdfTight(cv, dir + "purity" + Src + "_smooth" + tag + ".pdf");
  fo->Write(); fo->Close();
  printf("wrote rootFiles/systematics/purity%s_smooth_PF%s.root\n", Src.Data(), tag.Data());
}
