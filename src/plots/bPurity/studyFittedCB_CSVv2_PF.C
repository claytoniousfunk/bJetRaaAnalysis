// FITTED c / b of the CSVv2-tagged muon jets in DATA against the MC truth, vs jet pT, pp and the four PbPb classes
// (2026-11-10, user: step 3 of Olga's 2026-11-03 proposal to fix c / b in the high jet-pT windows -- "check it in pp:
// in the lower windows, where the fit still separates b from c (the first three), compare the fitted data c/b with
// MC. If they agree, the MC pT dependence can be trusted").
//
// Fit: the nominal CSVv2-cut ptRel fit (fitPtRelCSVv2Cut_pp_PF.C / fitPtRelCSVv2Cut_PF_PbPb.C: tagged jets, 0-5 GeV,
// Poisson + Barlow-Beeston lite, nominal templates with the g->bb share x 1.175, PbPb data minus the uncorrelated
// muon-jet pairs), windows built by buildPP / buildPb of fitPtRelCSVv2Cut_lowPt_PF.C (60-70 and 70-80 GeV included).
// The nominal fit floats f_b with c / light at the MC ratio; here the LIGHT fraction is pinned at its MC value instead
// (iterated: r = (1 - f_b - f_l) / (1 - f_b)), so c takes everything that is not b:
//   c / b (data) = (1 - f_b - f_l^MC) / f_b,  error = (1 - f_l^MC) sigma(f_b) / f_b^2
// The nominal convention, (1 - f_b) r_MC / f_b, is printed beside it. MC truth c / b: the natural-share truth of
// studyMCTruthFlavorFractions_CSVv2_PF.C (rootFiles/bPurityResults/truthFlavorFractions_PF_wp<cut>.root, run first).
// Data / MC is fitted with a constant over 80-150 GeV (the three "first" windows) and over 60-150 GeV, and with a straight
// line in ln pT over 60-300 and 80-300 GeV (zero slope = the MC pT dependence holds; windows with an error > 1 skipped).
//
// Figure figures/bPurity/PFJets_PbPb/csvV2/truthFractions/fittedCB_dataVsMC_wp<cut>.pdf: columns pp, 50-80 ... 0-10%;
// top c / b data (fit) and MC truth, bottom data / MC with the 80-150 GeV constant (its value printed in each panel;
// 3rd arg true = PYTHIA pp truth for every system, so that constant is the step-4 K, outputs _ppMC); output
// rootFiles/bPurityResults/fittedCB_PF_wp<cut>.root (h_cbData_<sys>, h_cbMC_<sys>, h_cbRatio_<sys>, h_fbData_<sys>, h_flMC_<sys>).
// 2nd argument: g->bb share of the b FIT template, "" = nominal natural x 1.175 (relative), "abs" = natural + 0.175
// (absolute, the 2026-11-02 to 11-09 nominal; outputs suffixed _gsAbs), "nat" = natural (_gsNat). MC truth is natural always.
// Usage, from src/plots/bPurity/:  root -l -b -q 'studyFittedCB_CSVv2_PF.C(0.54)'
#include "fitPtRelCSVv2Cut_lowPt_PF.C"

namespace fcb {
using namespace p2d;
const int NWT = 7;
const double wL[NWT] = {60., 70., 80., 100., 120., 150., 200.}, wH[NWT] = {70., 80., 100., 120., 150., 200., 300.};
struct Out { double cb = 0., ecb = 0., cbNom = 0., fb = 0., efb = 0., fl = 0., dev = 0., kAll = 0.; int ndf = 0, status = -1; };
// tagged-jet fit of window X with the light fraction pinned at MC
Out fitCB(const Win &X){
  using namespace p2d;
  Win P = pcut::passWin(X);
  const double tot = P.t[0].tot + P.t[1].tot + P.t[2].tot, fl = tot > 0. ? P.t[2].tot/tot : 0., rMC = P.rc;
  Result R = fitWin(models[0], P, P.d);
  Out o; o.cbNom = R.pur > 0. ? (1. - R.pur)*rMC/R.pur : 0.;
  for(int it = 0; it < 4; it++){
    const double fb = TMath::Min(0.999, TMath::Max(0.001, R.pur));
    P.rc = TMath::Max(0., TMath::Min(1., (1. - fb - fl)/(1. - fb)));
    R = fitWin(models[0], P, P.d);
  }
  o.fb = R.pur; o.efb = R.epur; o.fl = fl; o.dev = R.dev; o.ndf = R.ndf; o.status = R.status;
  o.kAll = X.nData > 0. && X.t[0].eps[1] > 0. ? (P.nData/X.nData)/X.t[0].eps[1] : 0.;   // f_pass / eps_b(MC): all-jet purity = P_tag x kAll
  o.cb = R.pur > 0. ? (1. - R.pur - fl)/R.pur : 0.; o.ecb = R.pur > 0. ? (1. - fl)*R.epur/(R.pur*R.pur) : 0.;
  return o;
}
// weighted constant over windows w1..w2 of data / MC
void constFit(const double *v, const double *e, int w1, int w2, double &c, double &ec, double &chi2, int &ndf){
  double S = 0., Sy = 0.; for(int w = w1; w <= w2; w++){ const double q = 1./(e[w]*e[w]); S += q; Sy += q*v[w]; }
  c = Sy/S; ec = 1./sqrt(S); chi2 = 0.; for(int w = w1; w <= w2; w++) chi2 += pow((v[w] - c)/e[w], 2); ndf = w2 - w1;
}
}

void studyFittedCB_CSVv2_PF(double wp = 0.54, TString gsMode = "", bool ppMC = false){
  using namespace plow; using namespace pcut; using namespace fcb;
  nFit = nPR;   // 0-5 GeV, the nominal fit range (nPR bins: BJET_PTREL_BIN, 10 at 0.5 GeV)
  TString gsTag; if(!setGSMode(gsMode, gsTag)) return;
  gsTag += fitEngineTag();   // 2026-11-11: BJET_PTREL_LIGHT / BJET_PTREL_BIN / BJET_PTREL_FIT variants -> own outputs (e.g. _lightFixMC_bin0p2)
  setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  const int NR = 1 + NC;
  const char *rName[NR] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}, *rTag[NR] = {"pp", "C4", "C3", "C2", "C1"};
  const TString wpS = TString::Format("%.2f", wp), wpTag = TString("wp") + TString(wpS).ReplaceAll(".", "p");
  TFile *fT = TFile::Open(Form("%s/rootFiles/bPurityResults/truthFlavorFractions_PF_%s.root", repo, wpTag.Data()));
  if(!fT || fT->IsZombie()){ printf("ERROR: run studyMCTruthFlavorFractions_CSVv2_PF.C(%.2f) first\n", wp); return; }
  Out O[NR][NWT]; double mc[NR][NWT] = {}, emc[NR][NWT] = {};
  for(int r = 0; r < NR; r++){ TH1 *h = (TH1*) fT->Get(Form("h_cb_tag_%s", rTag[r])); if(!h){ printf("ERROR: h_cb_tag_%s\n", rTag[r]); return; }
    for(int w = 0; w < NWT; w++){ mc[r][w] = h->GetBinContent(w + 1); emc[r][w] = h->GetBinError(w + 1); } }
  // ppMC (2026-11-10, user): every system compared with the PYTHIA pp truth, so the 80-150 GeV data / MC constant is
  // exactly the K of studyExtrapolateCB_CSVv2_PF.C's "K x pp MC"; outputs suffixed _ppMC
  if(ppMC){ for(int r = 1; r < NR; r++) for(int w = 0; w < NWT; w++){ mc[r][w] = mc[0][w]; emc[r][w] = emc[0][w]; } gsTag += "_ppMC"; }
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
    if(!fD || !fM || fD->IsZombie() || fM->IsZombie()){ printf("ERROR: pp inputs\n"); return; }
    for(int w = 0; w < NWT; w++){ Win X; if(!buildPP(fD, fM, wL[w], wH[w], X)) return; O[0][w] = fitCB(X); }
  }
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
    for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
    if(!fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: PbPb inputs\n"); return; }
    for(int i = 0; i < NC; i++){ const int c = NC - 1 - i;
      for(int w = 0; w < NWT; w++){ Win X; double nb = 0., nl = 0.; if(!buildPb(fD, c, wL[w], wH[w], X, nb, nl)) return; O[1 + i][w] = fitCB(X); } }
  }

  double rv[NR][NWT], re[NR][NWT], cst[NR][2], ecst[NR][2];
  printf("\nCSVv2 > %s, tagged jets, fit 0-5 GeV, light pinned at MC: c / b data (fit) | nominal convention | MC truth | data / MC | f_b | dev/ndf\n", wpS.Data());
  for(int r = 0; r < NR; r++){
    printf("%s\n", rName[r]);
    for(int w = 0; w < NWT; w++){ const Out &o = O[r][w];
      rv[r][w] = mc[r][w] > 0. ? o.cb/mc[r][w] : 0.; re[r][w] = mc[r][w] > 0. ? fabs(rv[r][w])*sqrt(pow(o.ecb/o.cb, 2) + pow(emc[r][w]/mc[r][w], 2)) : 0.;
      printf("  %3.0f-%3.0f  %.3f +- %.3f | %.3f | %.3f +- %.3f | %.2f +- %.2f | f_b %.3f +- %.3f (f_l %.3f) | %.1f/%d%s\n", wL[w], wH[w], o.cb, o.ecb, o.cbNom, mc[r][w], emc[r][w],
             rv[r][w], re[r][w], o.fb, o.efb, o.fl, o.dev, o.ndf, o.status ? Form(" (status %d)", o.status) : "");
    }
    double c, ec, chi2; int ndf;
    constFit(rv[r], re[r], 2, 4, c, ec, chi2, ndf); cst[r][0] = c; ecst[r][0] = ec;
    printf("  data / MC constant 80-150 GeV: %.3f +- %.3f, chi2 %.1f/%d (p %.2f)", c, ec, chi2, ndf, TMath::Prob(chi2, ndf));
    constFit(rv[r], re[r], 0, 4, c, ec, chi2, ndf); cst[r][1] = c; ecst[r][1] = ec;
    printf(" | 60-150 GeV: %.3f +- %.3f, chi2 %.1f/%d (p %.2f)\n", c, ec, chi2, ndf, TMath::Prob(chi2, ndf));
    // does the MC pT dependence hold? data / MC = a + s ln(pT / 100 GeV); s = 0 if it does
    for(int w1 : {0, 2}){
      double S = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0;
      for(int w = w1; w < NWT; w++){ if(re[r][w] <= 0. || re[r][w] > 1.) continue;   // windows at a fit limit carry no information
        const double x = log(sqrt(wL[w]*wH[w])/100.), q = 1./(re[r][w]*re[r][w]); S += q; Sx += q*x; Sy += q*rv[r][w]; Sxx += q*x*x; Sxy += q*x*rv[r][w]; }
      const double D = S*Sxx - Sx*Sx, sl = (S*Sxy - Sx*Sy)/D, es = sqrt(S/D);
      printf("    data / MC slope per unit ln pT over %.0f-300 GeV: %+.3f +- %.3f (%+.1f sigma)\n", wL[w1], sl, es, sl/es);
    }
  }

  // ---- output
  const TString outF = Form("%s/rootFiles/bPurityResults/fittedCB_PF_%s%s.root", repo, wpTag.Data(), gsTag.Data());
  TFile *fo = TFile::Open(outF, "RECREATE");
  double edges[NWT + 1]; for(int w = 0; w < NWT; w++) edges[w] = wL[w]; edges[NWT] = wH[NWT - 1];
  for(int r = 0; r < NR; r++){
    TH1D *a = new TH1D(Form("h_cbData_%s", rTag[r]), "fitted c/b, CSVv2-tagged, light pinned at MC;jet p_{T} (GeV)", NWT, edges);
    TH1D *b = new TH1D(Form("h_cbMC_%s", rTag[r]), "MC truth c/b, CSVv2-tagged;jet p_{T} (GeV)", NWT, edges);
    TH1D *q = new TH1D(Form("h_cbRatio_%s", rTag[r]), "c/b data / MC;jet p_{T} (GeV)", NWT, edges);
    for(int w = 0; w < NWT; w++){ a->SetBinContent(w + 1, O[r][w].cb); a->SetBinError(w + 1, O[r][w].ecb); b->SetBinContent(w + 1, mc[r][w]); b->SetBinError(w + 1, emc[r][w]);
      q->SetBinContent(w + 1, rv[r][w]); q->SetBinError(w + 1, re[r][w]); }
    TH1D *hb = new TH1D(Form("h_fbData_%s", rTag[r]), "fitted tagged b fraction f_b (light pinned at MC);jet p_{T} (GeV)", NWT, edges);
    TH1D *hl = new TH1D(Form("h_flMC_%s", rTag[r]), "MC light fraction of the tagged jets (fit templates);jet p_{T} (GeV)", NWT, edges);
    TH1D *hk = new TH1D(Form("h_kAll_%s", rTag[r]), "f_{pass} / #epsilon_{b}(MC): all-jet purity = P_{tag} x this;jet p_{T} (GeV)", NWT, edges);
    for(int w = 0; w < NWT; w++){ hb->SetBinContent(w + 1, O[r][w].fb); hb->SetBinError(w + 1, O[r][w].efb); hl->SetBinContent(w + 1, O[r][w].fl); hk->SetBinContent(w + 1, O[r][w].kAll); }
    for(TH1D *h : {a, b, q, hb, hl, hk}){ h->SetDirectory(nullptr); fo->cd(); h->Write(); }
  }
  fo->cd(); TNamed info("info", Form("fitted c/b (CSVv2 > %s, nominal ptRel fit with the light fraction pinned at MC) vs MC truth c/b (natural g->bb share)", wpS.Data())); info.Write();
  fo->Close(); printf("\nwrote %s\n", outF.Data());

  // ---- figure
  const int NROW = 2;
  const double lm = 0.075, rm = 0.015, bm = 0.13, tm = 0.09, T = 0.036, fTop = 0.58;
  const double iw = (1. - lm - rm)/NR, hTop = (1. - bm - tm)*fTop, hBot = (1. - bm - tm)*(1. - fTop);
  TCanvas *cv = new TCanvas("cvFCB", "", 2600, 1300);
  const int colD = TColor::GetColor(okabeHex[5]), colM = TColor::GetColor(okabeHex[1]);
  TLegend *lg = nullptr;
  for(int row = 0; row < NROW; row++) for(int r = 0; r < NR; r++){
    const double x1 = r == 0 ? 0. : lm + r*iw, x2 = r == NR - 1 ? 1. : lm + (r + 1)*iw;
    const double y2 = row == 0 ? 1. : 1. - tm - hTop, y1 = row == 0 ? 1. - tm - hTop : 0.;
    const double pw = x2 - x1, ph = y2 - y1, sz = T/ph;
    cv->cd(); TPad *p = new TPad(Form("pc_%d_%d", row, r), "", x1, y1, x2, y2); p->Draw(); p->cd();
    p->SetLeftMargin(r == 0 ? lm/pw : 0.); p->SetRightMargin(r == NR - 1 ? rm/pw : 0.);
    p->SetTopMargin(row == 0 ? tm/ph : 0.); p->SetBottomMargin(row == 1 ? bm/ph : 0.); p->SetTicks(1, 1);
    TH1F *fr = gPad->DrawFrame(50., 0., 310., row == 0 ? 1.3 : 2.4);
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(42); }
    fr->GetYaxis()->SetLabelSize(r == 0 ? 0.85*sz : 0.); fr->GetXaxis()->SetLabelSize(row == 1 ? 0.85*sz : 0.);
    fr->GetYaxis()->SetNdivisions(505); fr->GetXaxis()->SetNdivisions(503);
    if(row == 1) fr->GetYaxis()->ChangeLabel(-1, -1, 0.);
    if(r != NR - 1) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);
    fr->GetXaxis()->SetTickLength(16./(ph*cv->GetWh())); fr->GetYaxis()->SetTickLength(16./(pw*cv->GetWw()));
    if(row == 0){
      TGraphErrors *gm = new TGraphErrors(), *gd = new TGraphErrors();
      for(int w = 0; w < NWT; w++){ const double xc = 0.5*(wL[w] + wH[w]), xe = 0.5*(wH[w] - wL[w]);
        gm->SetPoint(w, xc, mc[r][w]); gm->SetPointError(w, xe, emc[r][w]); gd->SetPoint(w, xc, O[r][w].cb); gd->SetPointError(w, xe, O[r][w].ecb); }
      gm->SetMarkerStyle(21); gm->SetMarkerSize(3.0); gm->SetMarkerColor(colM); gm->SetLineColor(colM); gm->SetLineWidth(3);
      gd->SetMarkerStyle(20); gd->SetMarkerSize(3.4); gd->SetMarkerColor(colD); gd->SetLineColor(colD); gd->SetLineWidth(3);
      gm->Draw("P SAME"); gd->Draw("P SAME");
      if(r == 0){ lg = new TLegend(0.40, 1. - 0.80*tm, 0.99, 1. - 0.15*tm); lg->SetNColumns(2); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(T);
        lg->AddEntry(gd, "data (fit)", "pe"); lg->AddEntry(gm, ppMC ? "MC truth (PYTHIA pp)" : "MC truth", "pe"); }
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.85*sz); la.SetTextAlign(13); la.DrawLatex((r == 0 ? lm/pw : 0.) + 0.05, 1. - tm/ph - 0.05, rName[r]);
    } else {
      TLine *u = new TLine(50., 1., 310., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
      TLine *k = new TLine(80., cst[r][0], 150., cst[r][0]); k->SetLineColor(kGray + 2); k->SetLineWidth(4); k->Draw();
      TGraphErrors *g = new TGraphErrors();
      for(int w = 0; w < NWT; w++){ g->SetPoint(w, 0.5*(wL[w] + wH[w]), rv[r][w]); g->SetPointError(w, 0.5*(wH[w] - wL[w]), re[r][w]); }
      g->SetMarkerStyle(20); g->SetMarkerSize(3.4); g->SetMarkerColor(kBlack); g->SetLineColor(kBlack); g->SetLineWidth(3); g->Draw("P SAME");
      // the 80-150 GeV constant (gray line) as a number: K with ppMC (2026-11-10, user)
      TLatex lk; lk.SetNDC(); lk.SetTextFont(42); lk.SetTextSize(1.0*sz); lk.SetTextAlign(13); lk.SetTextColor(kGray + 3);
      lk.DrawLatex((r == 0 ? lm/pw : 0.) + 0.05, 0.95, Form("%s = %.2f #pm %.2f", ppMC ? "K" : "data / MC", cst[r][0], ecst[r][0]));
    }
    gPad->RedrawAxis();
  }
  cv->cd(); lg->Draw();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(T); a.SetTextAngle(90); a.SetTextAlign(22);
  a.DrawLatex(0.018, 1. - tm - 0.5*hTop, "c / b"); a.DrawLatex(0.018, bm + 0.5*hBot, "data / MC");
  a.SetTextAngle(0); a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.012, "jet #it{p}_{T} (GeV)");
  a.SetTextAlign(11); a.SetTextFont(61); a.SetTextSize(1.2*T); a.DrawLatex(lm, 1. - 0.62*tm, "CMS");
  a.SetTextFont(52); a.SetTextSize(T); a.DrawLatex(lm + 0.058, 1. - 0.62*tm, "Internal");
  a.SetTextFont(42); a.DrawLatex(lm + 0.13, 1. - 0.62*tm, Form("CSVv2 > %s", wpS.Data()));
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/truthFractions/", repo); gSystem->mkdir(outDir, true);
  savePdfTight(cv, outDir + "fittedCB_dataVsMC_" + wpTag + gsTag + ".pdf");
  printf("figure %sfittedCB_dataVsMC_%s%s.pdf\n", outDir.Data(), wpTag.Data(), gsTag.Data());
}
