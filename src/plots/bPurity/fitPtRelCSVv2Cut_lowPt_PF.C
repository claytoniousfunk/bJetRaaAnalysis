// ptRel fits after a CSVv2 cut extended to LOW jet pT, pp and the four PbPb classes (2026-10-26, user:
// "lets check the csvv2 + ptrel fits down to lower pt. See how low you can go and show me what the fits
// look like"). Same fit, templates and purity definition as fitPtRelCSVv2Cut_pp_PF.C and
// fitPtRelCSVv2Cut_PF_PbPb.C (included): P_tag from the tagged-jet ptRel fit (0-fitMax GeV), and
// P_all^corr = P_tag f_pass / eps_b(MC). Only the jet-pT windows differ: those macros fix them at 80-300 GeV,
// here every window is built from its own edges, 10 GeV wide from 20 to 80 GeV, then the usual 80-300.
//
// REACH. pp data have no muon-tagged jets below 50 GeV in the SingleMuon scan, so pp starts at 50 GeV; PbPb
// data go down to the scan's 20 GeV floor. Judged per window by: template statistics (effective b and light
// entries), the tagged-fit error, its deviance, and for PbPb the closure on PYTHIA+HYDJET DiJet as
// pseudo-data (pull with DiJet's own statistics, as fitPtRelCSVv2Cut_PF_PbPb.C).
// CAVEAT, PbPb: the CSVv2 PYTHIA+HYDJET scans exist only with pThat > 30. The nominal PbPb fit uses pThat 15
// below 80 GeV (caloJetBPurityFit_PbPb.h phPThat30MinJetPt) because low-pT windows lose genuine jets from
// pThat 15-30 events; below ~50 GeV the templates and the DiJet flavor fractions here are biased by the cut.
// pp templates: no axis smearing since 2026-11-02 (with ppAxisSmear the sigma is tabulated only from 80 GeV,
// axisSigmaPPPFFor; lower windows take its 80-100 GeV value).
//
// Output: rootFiles/bPurityResults/ptRelCSVv2Cut_lowPt_PF_wp<cut>_fit<max>.root (h_purCorr_<sys>,
//         h_purTag_<sys>, h_purTagMC_<sys>, h_purAllMC_<sys>, h_devNdf_<sys>, h_pull_<sys>; sys = pp, C1..C4)
//         figures/bPurity/PFJets_PbPb/csvV2/lowPt/{fits_<sys>,purity}_wp<cut>_fit<max>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'fitPtRelCSVv2Cut_lowPt_PF.C(0.84, 5.0, true)'
//   (3rd argument: draw the fit figures)
#include "fitPtRelCSVv2Cut_PF_PbPb.C"

namespace plow {
using namespace pbc;
const int NL = 11;
const double lEdge[NL + 1] = {20., 30., 40., 50., 60., 70., 80., 100., 120., 150., 200., 300.};
const double ppMin = 50.;   // no pp data below

// pp window [lo, hi): buildWindows of fitPtRelCSVv2_2D_pp_PF.C for one window
bool buildPP(TFile *fD, TFile *fM, double lo, double hi, Win &X){
  X = Win(); X.sigma = ppAxisSmear ? axisSigmaPPPFFor(TMath::Max(lo, 80.), TMath::Max(hi, 100.)) : 0.;
  double dE2[KMAX][NPR] = {};
  if(!fillCounts(fD, {h3}, lo, hi, X.d, dE2)) return false;
  for(int F = 0; F < NF; F++){
    double ratio[NPR]; if(!smearRatio(fM, flMembers[F], lo, hi, X.sigma, ratio)) return false;
    if(F == 0){   // g->bb share gsShare(natural), as buildWindows
      double nFC[KMAX][NPR] = {}, eFC[KMAX][NPR] = {}, nGS[KMAX][NPR] = {}, eGS[KMAX][NPR] = {};
      if(!fillCounts(fM, {Form("%s_bJets", h3)}, lo, hi, nFC, eFC, ratio)) return false;
      if(!fillCounts(fM, {Form("%s_bGSJets", h3)}, lo, hi, nGS, eGS, ratio)) return false;
      double tFC = 0., tGS = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ tFC += nFC[k][j]; tGS += nGS[k][j]; }
      const double g = tGS/(tFC + tGS), g2 = gsShare(g), sF = (1. - g2)/(1. - g), sG = g > 0. ? g2/g : 0.;
      for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ X.t[0].n[k][j] = sF*nFC[k][j] + sG*nGS[k][j]; X.t[0].e2[k][j] = sF*sF*eFC[k][j] + sG*sG*eGS[k][j]; }
    } else {
      std::vector<TString> nm; for(const char *fl : flMembers[F]) nm.push_back(Form("%s_%s", h3, fl));
      if(!fillCounts(fM, nm, lo, hi, X.t[F].n, X.t[F].e2, ratio)) return false;
    }
    for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ if(X.t[F].n[k][j] < 0.) X.t[F].n[k][j] = 0.; X.t[F].tot += X.t[F].n[k][j]; }
    for(int k = 0; k < K; k++){ double s = 0; for(int j = 0; j < nPR; j++) s += X.t[F].n[k][j]; X.t[F].eps[k] = X.t[F].tot > 0. ? s/X.t[F].tot : 0.; }
  }
  X.truthB = X.t[0].tot/(X.t[0].tot + X.t[1].tot + X.t[2].tot);
  X.rc = X.t[1].tot/(X.t[1].tot + X.t[2].tot);
  for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) X.nData += X.d[k][j];
  return true;
}
// PbPb class c, window [lo, hi): buildCls of fitPtRelCSVv2Cut_PF_PbPb.C with explicit edges
bool buildPb(TFile *fD, int c, double lo, double hi, Win &X, double &nEffB, double &nEffL){
  X = Win(); X.sigma = 0.;
  double dE2[KMAX][NPR] = {};
  if(!fillCounts(fD, names(h3, {""}, c), lo, hi, X.d, dE2)) return false;
  const double nRaw = applyFakeSub(fD, c, lo, hi, X); if(nRaw < 0.) return false;   // per-event uncorrelated muon-jet pairs (fitPtRelCSVv2Cut_PF_PbPb.C)
  Arr dj[NG], sh[NG];
  for(int G = 0; G < NG; G++){ if(!fillArr(fS[0], names(h3, gMembers[G], c), lo, hi, dj[G])) return false; if(!combined(G, c, lo, hi, sh[G])) return false; }
  const double yFC = dj[0].tot(), yGS = dj[1].tot(), yB = yFC + yGS, gs = yB > 0. ? gsShare(yGS/yB) : 0.;
  const double yF[NF] = {yB, dj[2].tot(), dj[3].tot()};
  for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){
    const double bn = (1. - gs)*sh[0].n[k][j] + gs*sh[1].n[k][j], be = (1. - gs)*(1. - gs)*sh[0].e2[k][j] + gs*gs*sh[1].e2[k][j];
    X.t[0].n[k][j] = yF[0]*bn; X.t[0].e2[k][j] = yF[0]*yF[0]*be;
    X.t[1].n[k][j] = yF[1]*sh[2].n[k][j]; X.t[1].e2[k][j] = yF[1]*yF[1]*sh[2].e2[k][j];
    X.t[2].n[k][j] = yF[2]*sh[3].n[k][j]; X.t[2].e2[k][j] = yF[2]*yF[2]*sh[3].e2[k][j];
  }
  for(int F = 0; F < NF; F++){ for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ if(X.t[F].n[k][j] < 0.) X.t[F].n[k][j] = 0.; X.t[F].tot += X.t[F].n[k][j]; }
    for(int k = 0; k < K; k++){ double s = 0; for(int j = 0; j < nPR; j++) s += X.t[F].n[k][j]; X.t[F].eps[k] = X.t[F].tot > 0. ? s/X.t[F].tot : 0.; } }
  X.truthB = X.t[0].tot/(X.t[0].tot + X.t[1].tot + X.t[2].tot);
  X.rc = X.t[1].tot/(X.t[1].tot + X.t[2].tot);
  X.nData = nRaw;   // the UNSUBTRACTED total (applyFakeSub)
  nEffB = 0.; nEffL = 0.;
  for(int s = 0; s < NS; s++){ Arr a, l; fillArr(fS[s], names(h3, {"bJets", "bGSJets"}, c), lo, hi, a); nEffB += a.neff();
                               fillArr(fS[s], names(h3, gMembers[3], c), lo, hi, l); nEffL += l.neff(); }
  return true;
}
// the true b fraction of the TAGGED jets in X
double tagTruth(const Win &X){
  const double b = X.t[0].eps[1]*X.t[0].tot, a = b + X.t[1].eps[1]*X.t[1].tot + X.t[2].eps[1]*X.t[2].tot; return a > 0. ? b/a : 0.;
}
} // namespace plow

void fitPtRelCSVv2Cut_lowPt_PF(double wp = 0.84, double fitMax = 5.0, bool drawFits = true){
  using namespace plow; using namespace pcut;
  nFit = (int)(fitMax/ptRelBW + 0.5);
  setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  TFile *fDpp = TFile::Open(Form("%s/%s", repo, dataName)), *fMpp = TFile::Open(Form("%s/%s", repo, mcName)), *fDpb = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  TFile *fPPnom = TFile::Open(Form("%s/rootFiles/systematics/bPuritySys_total_PFJets_pp.root", repo)), *fPbNom = TFile::Open(Form("%s/%s", repo, nomPurPath));
  if(!fDpp || !fMpp || !fDpb || !fS[0] || !fS[1] || !fS[2] || !fPPnom || !fPbNom){ printf("ERROR: inputs\n"); return; }
  const TString tag = TString::Format("wp%s_fit%g", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data(), fitMax) + fitEngineTag();
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/lowPt/", repo); gSystem->mkdir(outDir, true);
  const Model &M1 = models[0];
  const int NSYS = 5; const char *sysTag[NSYS] = {"pp", "C4", "C3", "C2", "C1"}, *sysName[NSYS] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  const int sysCls[NSYS] = {-1, 3, 2, 1, 0};

  TH1D *hCorr[NSYS], *hTag[NSYS], *hTagMC[NSYS], *hAllMC[NSYS], *hDev[NSYS], *hPull[NSYS], *hNom[NSYS];
  Win Pw[NSYS][NL]; Result Rt[NSYS][NL]; bool ok[NSYS][NL] = {};
  for(int s = 0; s < NSYS; s++){
    auto bk = [&](const char *n){ TH1D *h = new TH1D(Form("%s_%s", n, sysTag[s]), "", NL, lEdge); h->SetDirectory(nullptr); return h; };
    hCorr[s] = bk("h_purCorr"); hTag[s] = bk("h_purTag"); hTagMC[s] = bk("h_purTagMC"); hAllMC[s] = bk("h_purAllMC"); hDev[s] = bk("h_devNdf"); hPull[s] = bk("h_pull"); hNom[s] = bk("h_purNominal");
    TH1 *nP = s == 0 ? (TH1*) fPPnom->Get("h_bPurity_nominal") : (TH1*) fPbNom->Get(Form("h_bPurity_nominal_%s", sysTag[s]));
    printf("\n==== %s, CSVv2 > %.2f, fit 0-%.1f GeV\n", sysName[s], wp, fitMax);
    printf("  window  | tagged data | b Neff  light Neff | f_pass eps_b eps_c eps_l | P_tag fit       P_tag MC | P_all^corr      MC truth | nominal | dev/ndf | closure (fit-truth, pull)\n");
    for(int w = 0; w < NL; w++){
      const double lo = lEdge[w], hi = lEdge[w+1];
      if(s == 0 && lo < ppMin - 1e-6){ printf("  %3.0f-%3.0f | no pp data\n", lo, hi); continue; }
      Win X; double nB = 0., nL = 0.;
      if(s == 0){ if(!buildPP(fDpp, fMpp, lo, hi, X)) return;
                  Arr a, l; fillArr(fMpp, {Form("%s_bJets", h3), Form("%s_bGSJets", h3)}, lo, hi, a); nB = a.neff();
                  std::vector<TString> ln; for(const char *fl : flMembers[2]) ln.push_back(Form("%s_%s", h3, fl)); fillArr(fMpp, ln, lo, hi, l); nL = l.neff(); }
      else if(!buildPb(fDpb, sysCls[s], lo, hi, X, nB, nL)) return;
      if(X.nData <= 0. || X.t[0].tot <= 0.){ printf("  %3.0f-%3.0f | empty\n", lo, hi); continue; }
      Win P = passWin(X); P.truthB = tagTruth(X);
      Result rT = fitWin(M1, P, P.d);
      const double fPass = P.nData/X.nData, eB = X.t[0].eps[1], corr = rT.pur*fPass/eB, ecorr = rT.epur*fPass/eB;
      const double pN = nP && lo >= nP->GetXaxis()->GetXmin() - 1e-6 ? nP->GetBinContent(nP->FindBin(0.5*(lo + hi))) : -1.;
      // closure (PbPb): DiJet all flavors as pseudo-data at the data's size, pull with DiJet's effective statistics
      double clos = 0., pull = 0.;
      if(s > 0){
        Win Y = X; double ps[KMAX][NPR] = {}, pe[KMAX][NPR] = {};
        fillCounts(fS[0], names(h3, {"allJets"}, sysCls[s]), lo, hi, ps, pe);
        double nA = 0., nP2 = 0., vP = 0.; for(int j = 0; j < nPR; j++){ nA += ps[0][j] + ps[1][j]; nP2 += ps[1][j]; vP += pe[1][j]; }
        if(nA > 0. && nP2 > 0.){
          for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) Y.d[k][j] = ps[k][j]*X.nData/nA;
          Win Q = passWin(Y); Result rc = fitWin(M1, Q, Q.d);
          const double tr = tagTruth(X), nEff = vP > 0. ? nP2*nP2/vP : 0., e = nEff > 0. ? rc.epur*sqrt(Q.nData/nEff) : 0.;
          clos = rc.pur - tr; pull = e > 0. ? clos/e : 0.;
        }
      }
      printf("  %3.0f-%3.0f | %9.0f   | %6.0f  %6.0f    | %.3f  %.3f %.3f %.3f | %.3f +- %.3f  %.3f   | %.3f +- %.3f  %.3f   | %s | %5.1f/%d | %s\n",
             lo, hi, P.nData, nB, nL, fPass, eB, X.t[1].eps[1], X.t[2].eps[1], rT.pur, rT.epur, P.truthB, corr, ecorr, X.truthB,
             pN >= 0. ? Form("%.3f", pN) : "  -  ", rT.dev, rT.ndf, s > 0 ? Form("%+.3f, %+.1f", clos, pull) : "-");
      hCorr[s]->SetBinContent(w + 1, corr); hCorr[s]->SetBinError(w + 1, ecorr); hTag[s]->SetBinContent(w + 1, rT.pur); hTag[s]->SetBinError(w + 1, rT.epur);
      hTagMC[s]->SetBinContent(w + 1, P.truthB); hAllMC[s]->SetBinContent(w + 1, X.truthB); hDev[s]->SetBinContent(w + 1, rT.ndf > 0 ? rT.dev/rT.ndf : 0.);
      hPull[s]->SetBinContent(w + 1, pull); if(pN >= 0.) hNom[s]->SetBinContent(w + 1, pN);
      Pw[s][w] = P; Rt[s][w] = rT; ok[s][w] = true;
    }
  }
  {
    TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/ptRelCSVv2Cut_lowPt_PF_%s.root", repo, tag.Data()), "RECREATE");
    for(int s = 0; s < NSYS; s++) for(TH1D *h : {hCorr[s], hTag[s], hTagMC[s], hAllMC[s], hDev[s], hPull[s], hNom[s]}) h->Write();
    TNamed info("info", Form("ptRel fit after CSVv2 > %.2f, fit 0-%.1f GeV, jet pT 20-300 GeV (pp from 50). pp: %s / %s; PbPb: %s / %s (DiJet, BJet, MuJet; pThat > 30 only)", wp, fitMax, dataName, mcName, dataPbPb, phFmt));
    info.Write(); fo->Close();
  }

  // ---- summary: all-jet purity vs jet pT, pp and the classes, 20-300 GeV
  {
    TCanvas *cv = new TCanvas("cvS", "", 2300, 700);
    GridPads g = makeGridPads(cv, NSYS, 1, 0.05, 0.01, 0.25, 0.10);
    TLegend *lg = nullptr;
    for(int s = 0; s < NSYS; s++){
      g.at(s, 0)->cd();
      TH1F *fr = gPad->DrawFrame(20., 0., 300., 1.05); g.styleFrame(fr, s, 0, 0.055);
      TBox *bx = new TBox(20., 0., 50., 1.05); bx->SetFillColorAlpha(kGray, 0.35); bx->SetLineWidth(0); if(s > 0) bx->Draw();   // pThat > 30 templates
      styleLine(hAllMC[s], "#8C8C8C", 4); hAllMC[s]->SetLineStyle(7); hAllMC[s]->Draw("HIST SAME");
      TH1D *nm = (TH1D*) hNom[s]->Clone(Form("nm%d", s)); nm->SetDirectory(nullptr);
      for(int i = 1; i <= NL; i++) if(nm->GetBinContent(i) <= 0.) nm->SetBinContent(i, -1.);
      styleH(nm, hexData, markFilledCircle, 2.2); nm->Draw("P X0 SAME");
      styleH(hCorr[s], okabeHex[1], markFilledDiamond, 2.6); hCorr[s]->SetLineWidth(3); hCorr[s]->Draw("E1 X0 SAME");
      gPad->RedrawAxis();
      g.text(s, 0, 0.09, sysName[s], 0.065, 62);
      if(s == 0){ cv->cd(); lg = makeLegend(0.10, 0.005, 0.95, 0.075, 0.045); lg->SetNColumns(3);
        lg->AddEntry(hCorr[s], Form("CSVv2 > %.2f: #it{P}_{tag} #it{f}_{pass} / #varepsilon_{b}^{MC}", wp), "pe"); lg->AddEntry(nm, "nominal #it{p}_{T}^{rel} fit", "p"); lg->AddEntry(hAllMC[s], "MC b fraction", "l"); }
    }
    cv->cd(); lg->Draw();
    g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "b purity", 0.050, 0.020, 0.09);
    g.cmsLabel(cv, "Internal", Form("5.02 TeV,  CSVv2 > %.2f,  fit #it{p}_{T}^{rel} < %.0f GeV,  shaded: PbPb templates pThat > 30 only", wp, fitMax), 1.1);
    savePdfTight(cv, outDir + "purity_" + tag + ".pdf");
  }
  if(!drawFits) return;
  // ---- the tagged-jet fits, 20-100 GeV (pp 50-100), one figure per system; fit / data below
  const int colF[NF] = {kRed - 4, kGreen + 2, kBlue - 4};   // b, c, light (user, 2026-10-22)
  const int NLOW = 7;   // windows 20-30 .. 80-100
  for(int s = 0; s < NSYS; s++){
    std::vector<int> ws; for(int w = 0; w < NLOW; w++) if(ok[s][w]) ws.push_back(w);
    if(ws.empty()) continue;
    const int nP = ws.size();
    TCanvas *cv = new TCanvas(Form("cvF%d", s), "", 450*nP + 300, 950);
    const double lm = 0.06, rm = 0.02, bm = 0.13, tm = 0.09;
    GridPads g = makeGridPads(cv, nP, 2, lm, rm, bm, tm);
    const double inner = 1. - bm - tm, yS = bm + 0.30*inner;
    for(int iw = 0; iw < nP; iw++){
      const int w = ws[iw];
      cur = &M1; cw = &Pw[s][w]; cd = Pw[s][w].d; Kf = 1;
      double mu[KMAX][NPR], va[KMAX][NPR], comp[NF][KMAX][NPR];
      const int nSave = nFit; expectAll(Rt[s][w].par, mu, va, comp);
      double muIn = 0.; for(int j = 0; j < nSave; j++) muIn += mu[0][j];
      nFit = nPR; expectAll(Rt[s][w].par, mu, va, comp);
      double muIn2 = 0.; for(int j = 0; j < nSave; j++) muIn2 += mu[0][j];
      nFit = nSave; const double rs = muIn2 > 0. ? muIn/muIn2 : 1.;
      TH1D *hd = new TH1D(Form("ld%d_%d", s, w), "", nPR, 0., 5.), *ht = new TH1D(Form("lt%d_%d", s, w), "", nPR, 0., 5.), *hc[NF];
      hd->SetDirectory(nullptr); ht->SetDirectory(nullptr);
      for(int F = 0; F < NF; F++){ hc[F] = new TH1D(Form("lc%d_%d_%d", s, w, F), "", nPR, 0., 5.); hc[F]->SetDirectory(nullptr); }
      double ymax = 0.;
      for(int j = 0; j < nPR; j++){
        const double d = Pw[s][w].d[0][j];
        hd->SetBinContent(j + 1, 1e-3*d); hd->SetBinError(j + 1, 1e-3*sqrt(d));
        for(int F = 0; F < NF; F++) hc[F]->SetBinContent(j + 1, 1e-3*comp[F][0][j]*rs);
        ht->SetBinContent(j + 1, 1e-3*mu[0][j]*rs); ymax = TMath::Max(ymax, 1e-3*TMath::Max(d, mu[0][j]*rs));
      }
      TPad *pt = g.at(iw, 0), *pb = g.at(iw, 1);
      const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
      pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
      pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
      pt->cd();
      TH1F *fr = gPad->DrawFrame(0., 0., 5., 1.35*ymax); g.styleFrame(fr, iw, 0, 0.05);
      fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(0.050);
      THStack *st = new THStack(Form("lst%d_%d", s, w), "");
      for(int F = NF - 1; F >= 0; F--){ hc[F]->SetFillColor(colF[F]); hc[F]->SetLineColor(colF[F]); st->Add(hc[F]); }
      st->Draw("HIST SAME");
      styleH(hd, hexData, markFilledCircle, 1.8); hd->SetLineWidth(3); hd->Draw("E1 X0 SAME");
      gPad->RedrawAxis();
      g.text(iw, 0, 0.10, Form("%.0f-%.0f GeV", lEdge[w], lEdge[w+1]), 0.060);
      g.text(iw, 0, 0.19, Form("tagged purity %.2f #pm %.2f", Rt[s][w].pur, Rt[s][w].epur), 0.052);
      g.text(iw, 0, 0.27, Form("#chi^{2}-like dev. %.1f / %d", Rt[s][w].dev, Rt[s][w].ndf), 0.052);
      if(iw == nP - 1){ TLegend *lg = makeLegend(0.50, 0.30, 0.97, 0.66, 0.060); lg->AddEntry(hd, "data", "pe"); for(int F = 0; F < NF; F++) lg->AddEntry(hc[F], Form("%s jets", flLabel[F]), "f"); lg->Draw(); }
      pb->cd();
      TH1F *fr2 = gPad->DrawFrame(0., 0.6, 5., 1.4); g.styleFrame(fr2, iw, 1, 0.12);
      fr2->GetYaxis()->SetNdivisions(203); fr2->GetXaxis()->SetTickLength(0.07);
      fr2->GetYaxis()->SetLabelSize(iw == 0 ? 0.12 : 0.); fr2->GetXaxis()->SetLabelSize(0.12);
      TLine *u = new TLine(0., 1., 5., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
      TH1D *r = (TH1D*) ht->Clone(Form("lr%d_%d", s, w)); r->SetDirectory(nullptr);
      for(int j = 1; j <= nPR; j++){ const double d = hd->GetBinContent(j);
        if(d > 0.){ r->SetBinContent(j, ht->GetBinContent(j)/d); r->SetBinError(j, ht->GetBinContent(j)/d*hd->GetBinError(j)/d); } else { r->SetBinContent(j, -999.); r->SetBinError(j, 0.); } }
      styleH(r, hexData, markFilledCircle, 1.6); r->SetLineWidth(3); r->Draw("E1 X0 SAME");
    }
    cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.045);
    a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.012, "muon #it{p}_{T}^{rel} (GeV)");
    a.SetTextAngle(90); a.DrawLatex(0.016, 1. - tm, Form("10^{3} jets per %g GeV", ptRelBW)); a.DrawLatex(0.016, yS - 0.01, "fit / data");
    g.cmsLabel(cv, "Internal", Form("%s (5.02 TeV), %s,  CSVv2 > %.2f", s == 0 ? "pp" : "PbPb", sysName[s], wp), 1.3);
    savePdfTight(cv, outDir + Form("fits_%s_", sysTag[s]) + tag + ".pdf");
  }
  printf("\nfigures in %s\n", outDir.Data());
}
