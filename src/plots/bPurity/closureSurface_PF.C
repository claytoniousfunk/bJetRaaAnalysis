// CLOSURE of the NOMINAL b-purity fit, the SIMPLE SURFACE FIT (25 CSVv2 x 25 ptRel cells, f_b free, c / light at MC,
// Poisson + Barlow-Beeston lite; ssurf::psimple of systematics_simpleSurface_PF.C), pp and the four PbPb classes, 7-bin
// windows 80-300 GeV (2026-12-06, user: "rerun the closure tests with the nominal surface poisson + BB fit"). Copy of
// closure2D_HF_PF.C (the same four tests for the 4-category HistFactory fit) with the surface fit in place of fitHF.
// Templates at the NATURAL g->bb share (the pseudo-data have it; the 1.175 factor is a correction to data):
//   (1) Asimov: the templates mixed at their true fractions at the data's size, no fluctuations (must close exactly).
//   (2) Poisson toys of (1) (nToy per window), templates fixed: mean bias, RMS, pull mean / width with the fit's own error.
//   (3) PbPb: the PYTHIA+HYDJET DiJet all-flavor map as pseudo-data (its shape at the data's size), against DiJet's true
//       b fraction; error = the fit error rescaled to DiJet's effective statistics. pp: PYTHIA is the template sample
//       itself, no independent pseudo-data.
//   (4) STRESS TEST of the tagger shapes: Asimov pseudo-data in which a fraction 1 - SF_b of the b jets with
//       CSVv2 > 0.56 (bins 14-24; 0.54 falls inside the 0.52-0.56 bin) is moved below 0.56, spread over bins 0-13 in
//       the b template's own CSVv2 shape per ptRel bin (SF_b = 0.9, 0.8), fitted with the unmodified MC templates;
//       also with the template errors zeroed (no BB factors, h_sf0p*_noBB), since the BB factors can absorb the mismatch.
// Output: rootFiles/bPurityResults/closureSurface_PF_7bins.root (h_{asimov,toyBias,toyRMS,toyPullMean,toyPullWidth,
//         dijet,dijetNeff,sf0p9,sf0p8}_<sys>, fitted - true purity; h_truth_ / h_dijetTruth_<sys>), figure
//         figures/bPurity/PFJets_PbPb/csvV2/closureSurface_7bins.pdf, drawn as (fitted - true) / true in % (2026-12-07, user)
// Usage, from src/plots/bPurity/:  root -l -b -q -e '#define BJET_PT_7BINS 1' 'closureSurface_PF.C(200)'   (-1 = redraw)
//   BJET_SS_ENGINE must be unset (Poisson + BB).
#include "../../systematics/systematics_simpleSurface_PF.C"
#include "../../../headers/plotting/gridPads.h"
#include "TLegend.h"
#include "TLine.h"

void closureSurface_PF(int nToy = 200, unsigned seed = 4357){
  using namespace ssurf;
  setvbuf(stdout, nullptr, _IOLBF, 0);
  if(tvfEng || bcFree || plainL){ printf("ERROR: unset BJET_SS_ENGINE / BJET_SS_FREE / BJET_SS_LIKELIHOOD (nominal Poisson + BB)\n"); return; }
  setUniform(); nFit = nPR;
  gsMult = 0.; gsShift = 0.;   // natural g->bb share
  setJetCollection("PFJets"); initPlotStyle();
  fDpp = TFile::Open(Form("%s/%s", repo, dataName)); fMpp = TFile::Open(Form("%s/%s", repo, mcName)); fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDpp || !fMpp || !fDAA || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  const int kCut = 14;   // first CSVv2 bin above the loose working point: [0.56, 0.60)
  enum { kAs, kTB, kTR, kPM, kPW, kDJ, kDJN, kS9, kS8, kS9p, kS8p, kTr, kDJT, NH };
  const char *hn[NH] = {"asimov", "toyBias", "toyRMS", "toyPullMean", "toyPullWidth", "dijet", "dijetNeff", "sf0p9", "sf0p8", "sf0p9_noBB", "sf0p8_noBB", "truth", "dijetTruth"};
  TH1D *H[NH][NSY];
  for(int q = 0; q < NH; q++) for(int sy = 0; sy < NSY; sy++) H[q][sy] = book(Form("h_%s_%s", hn[q], syTag[sy]));
  const TString outRoot = Form("%s/rootFiles/bPurityResults/closureSurface_PF%s.root", repo, ptBinTag());
  if(nToy < 0){
    TFile *fi = TFile::Open(outRoot); if(!fi){ printf("ERROR: no stored closure file\n"); return; }
    for(int q = 0; q < NH; q++) for(int sy = 0; sy < NSY; sy++){ TH1D *h = (TH1D*) fi->Get(H[q][sy]->GetName()); if(!h){ printf("ERROR: %s\n", H[q][sy]->GetName()); return; } H[q][sy] = (TH1D*) h->Clone(); H[q][sy]->SetDirectory(nullptr); }
    fi->Close();
  }
  TRandom3 rng(seed);
  double one[NF][KMAX]; for(int F = 0; F < NF; F++) for(int k = 0; k < KMAX; k++) one[F][k] = 1.;
  for(int ix = 0; ix < NSY && nToy >= 0; ix++){
    const int sy = order[ix];
    printf("\n==== %s (fitted - true purity; natural g->bb share; Poisson + BB surface fit)\n", syName[sy]);
    printf("  window   truth  | Asimov   | toys: bias    RMS    fit err  pull mean / width | DiJet: fit-true (err at DiJet stat, pull; N_eff) | stress SF_b 0.9 / 0.8, relative (fit without BB factors)\n");
    for(int w = 0; w < NW; w++){
      static Win X; if(!build(sy, w, X)) return;
      double nD = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) nD += X.d[k][j];
      X.nData = nD;   // f_b of the fitted (PbPb: pair-subtracted) jets
      static Win A; A = X; static double mu[KMAX][NPR];
      const double tr = asimov(A, one, mu);
      for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) A.d[k][j] = mu[k][j];
      const Fit fa = psimple(A);
      H[kAs][sy]->SetBinContent(w + 1, fa.fb - tr); H[kAs][sy]->SetBinError(w + 1, fa.efb);
      H[kTr][sy]->SetBinContent(w + 1, tr); H[kDJT][sy]->SetBinContent(w + 1, X.truthB);
      // (2) toys
      double sb = 0., sb2 = 0., sp = 0., sp2 = 0., se = 0.; int n = 0;
      for(int t = 0; t < nToy; t++){
        static Win T; T = A; double st = 0.;
        for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ T.d[k][j] = mu[k][j] > 0. ? rng.Poisson(mu[k][j]) : 0.; st += T.d[k][j]; }
        T.nData = st;
        const Fit r = psimple(T);
        if(r.status != 0 || !(r.efb > 0.)) continue;
        const double b = r.fb - tr, p = b/r.efb;
        sb += b; sb2 += b*b; sp += p; sp2 += p*p; se += r.efb; n++;
      }
      const double mb = n ? sb/n : 0., rms = n > 1 ? sqrt(TMath::Max(0., sb2/n - mb*mb)) : 0., mp = n ? sp/n : 0., wp = n > 1 ? sqrt(TMath::Max(0., sp2/n - mp*mp)) : 0.;
      H[kTB][sy]->SetBinContent(w + 1, mb); H[kTB][sy]->SetBinError(w + 1, n ? rms/sqrt(n) : 0.);
      H[kTR][sy]->SetBinContent(w + 1, rms); H[kPM][sy]->SetBinContent(w + 1, mp); H[kPW][sy]->SetBinContent(w + 1, wp);
      // (3) DiJet pseudo-data (PbPb)
      double dj = 0., djE = 0., djPull = 0., nEff = 0.;
      if(sy > 0){
        static double ps[KMAX][NPR], pe[KMAX][NPR];
        for(int k = 0; k < KMAX; k++) for(int j = 0; j < NPR; j++){ ps[k][j] = 0.; pe[k][j] = 0.; }
        if(!fillCounts(fS[0], pbc::names(h3, {"allJets"}, sy - 1), wLo[w], wHi[w], ps, pe)) return;
        double nAll = 0., vAll = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ nAll += ps[k][j]; vAll += pe[k][j]; }
        static Win Dj; Dj = X; double sdj = 0.;
        for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ Dj.d[k][j] = nAll > 0. ? ps[k][j]*nD/nAll : 0.; sdj += Dj.d[k][j]; }
        Dj.nData = sdj;
        const Fit r = psimple(Dj);
        nEff = vAll > 0. ? nAll*nAll/vAll : 0.;
        dj = r.fb - X.truthB; djE = nEff > 0. ? r.efb*sqrt(nD/nEff) : 0.; djPull = djE > 0. ? dj/djE : 0.;
        H[kDJ][sy]->SetBinContent(w + 1, dj); H[kDJ][sy]->SetBinError(w + 1, djE); H[kDJN][sy]->SetBinContent(w + 1, nEff);
      }
      // (4) stress: b jets above CSVv2 0.56 moved below it in b's own shape there, b total conserved, MC templates in the fit
      double st[2] = {}, stp[2] = {};
      for(int s = 0; s < 2; s++){
        const double sf = s == 0 ? 0.9 : 0.8;
        static Win Y; Y = X;
        for(int j = 0; j < nPR; j++){
          double moved = 0., low = 0.;
          for(int k = kCut; k < K; k++){ const double m = (1. - sf)*Y.t[0].n[k][j]; Y.t[0].n[k][j] -= m; moved += m; }
          for(int k = 0; k < kCut; k++) low += Y.t[0].n[k][j];
          for(int k = 0; k < kCut; k++) Y.t[0].n[k][j] += low > 0. ? moved*Y.t[0].n[k][j]/low : (k == 0 ? moved : 0.);
        }
        static double ds[KMAX][NPR]; const double ts = asimov(Y, one, ds);
        static Win Z; Z = X; double sz = 0.;
        for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ Z.d[k][j] = ds[k][j]; sz += ds[k][j]; }
        Z.nData = sz;
        const Fit r = psimple(Z);
        st[s] = r.fb - ts;
        H[s == 0 ? kS9 : kS8][sy]->SetBinContent(w + 1, st[s]);
        // reference: the same pseudo-data fitted with the template errors zeroed (plain Poisson, no BB factors)
        static Win Zp; Zp = Z; for(int F = 0; F < NF; F++) for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) Zp.t[F].e2[k][j] = 0.;
        stp[s] = psimple(Zp).fb - ts;
        H[s == 0 ? kS9p : kS8p][sy]->SetBinContent(w + 1, stp[s]);
      }
      printf("  %3.0f-%3.0f  %.3f  | %+.4f  | %+.4f  %.4f  %.4f   %+.2f / %.2f (%d toys) |", wLo[w], wHi[w], tr, fa.fb - tr, mb, rms, n ? se/n : 0., mp, wp, n);
      if(sy > 0) printf(" %+.3f (%.3f, %+.1f; %.0f)", dj, djE, djPull, nEff); else printf(" --                         ");
      printf(" | %+.0f%% / %+.0f%% (no BB %+.0f%% / %+.0f%%)\n", 100.*st[0]/tr, 100.*st[1]/tr, 100.*stp[0]/tr, 100.*stp[1]/tr);
    }
  }
  if(nToy >= 0){
    TFile *fo = TFile::Open(outRoot, "RECREATE");
    for(int q = 0; q < NH; q++) for(int sy = 0; sy < NSY; sy++) H[q][sy]->Write();
    TNamed info("info", Form("closure of the simple surface purity fit (Poisson + BB), natural g->bb share, %d Poisson toys per window, DiJet pseudo-data, SF_b stress above CSVv2 0.56; fitted - true purity. pp %s / %s, PbPb templates %s", nToy, dataName, mcName, phFmt));
    info.Write(); fo->Close();
  }
  // ---- everything RELATIVE to the true purity, in percent (2026-12-07, user)
  printf("\nRELATIVE summary, (fitted - true) / true in %%\n");
  double yMax = 0.;
  for(int ix = 0; ix < NSY; ix++){
    const int sy = order[ix];
    double bLo = 1e9, bHi = -1e9, bR = 0., wLoP = 1e9, wHiP = 0., rLo = 1e9, rHi = 0., dLo = 1e9, dHi = -1e9, pMax = 0., eMax = 0.;
    for(int w = 1; w <= NW; w++){
      const double tr = H[kTr][sy]->GetBinContent(w), td = H[kDJT][sy]->GetBinContent(w), b = H[kTB][sy]->GetBinContent(w), r = H[kTR][sy]->GetBinContent(w);
      bLo = std::min(bLo, 100.*b/tr); bHi = std::max(bHi, 100.*b/tr); if(r > 0.) bR = std::max(bR, fabs(b)/r);
      rLo = std::min(rLo, 100.*r/tr); rHi = std::max(rHi, 100.*r/tr);
      wLoP = std::min(wLoP, H[kPW][sy]->GetBinContent(w)); wHiP = std::max(wHiP, H[kPW][sy]->GetBinContent(w));
      H[kAs][sy]->SetBinContent(w, 100.*H[kAs][sy]->GetBinContent(w)/tr); H[kAs][sy]->SetBinError(w, 100.*H[kAs][sy]->GetBinError(w)/tr);
      H[kTB][sy]->SetBinContent(w, 100.*b/tr); H[kTB][sy]->SetBinError(w, 100.*H[kTB][sy]->GetBinError(w)/tr); H[kTR][sy]->SetBinContent(w, 100.*r/tr);
      yMax = std::max(yMax, fabs(100.*b/tr) + 100.*r/tr);
      if(sy > 0){
        const double d = H[kDJ][sy]->GetBinContent(w), e = H[kDJ][sy]->GetBinError(w);
        dLo = std::min(dLo, 100.*d/td); dHi = std::max(dHi, 100.*d/td); if(e > 0.) pMax = std::max(pMax, fabs(d)/e); eMax = std::max(eMax, 100.*e/td);
        H[kDJ][sy]->SetBinContent(w, 100.*d/td); H[kDJ][sy]->SetBinError(w, 100.*e/td);
        yMax = std::max(yMax, fabs(100.*d/td) + 100.*e/td);
      }
    }
    printf("  %-8s toy bias %+.2f to %+.2f (max |bias| / RMS %.2f), RMS %.1f-%.1f, pull width %.2f-%.2f", syName[sy], bLo, bHi, bR, rLo, rHi, wLoP, wHiP);
    if(sy > 0) printf(" | DiJet %+.1f to %+.1f, largest error %.0f, largest |pull| %.1f", dLo, dHi, eMax, pMax);
    printf("\n");
  }
  // ---- figure: 1x5 row; toys (mean, band = toy RMS), Asimov, DiJet pseudo-data (bars at DiJet's statistics)
  TCanvas *cv = new TCanvas("cvCl", "", 2300, 900);
  GridPads g = makeGridPads(cv, NSY, 1, 0.065, 0.01, 0.16, 0.10);
  const double yr = 10.*ceil(1.08*yMax/10.);
  for(int ix = 0; ix < NSY; ix++){
    const int sy = order[ix];
    g.at(ix, 0)->cd();
    TH1F *fr = gPad->DrawFrame(80., -yr, 300., yr); g.styleFrame(fr, ix, 0, 0.055);
    fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(ix == 0 ? 34 : 0);
    fr->GetXaxis()->SetLabelFont(43); fr->GetXaxis()->SetLabelSize(34);
    TLine *z = new TLine(80., 0., 300., 0.); z->SetLineStyle(2); z->SetLineWidth(2); z->SetLineColor(kGray + 2); z->Draw();
    TH1D *toy = (TH1D*) H[kTB][sy]->Clone(Form("toyDraw%d", sy)); toy->SetDirectory(nullptr);
    for(int w = 1; w <= NW; w++) toy->SetBinError(w, H[kTR][sy]->GetBinContent(w));
    toy->SetFillColorAlpha(kGray + 1, 0.45); toy->SetLineWidth(0); toy->SetMarkerSize(0); toy->Draw("E2 SAME");
    TH1D *as = (TH1D*) H[kAs][sy]->Clone(Form("asDraw%d", sy)); as->SetDirectory(nullptr); for(int w = 1; w <= NW; w++) as->SetBinError(w, 0.);
    styleH(as, hexData, markOpenSquare, 2.2); as->Draw("P X0 SAME");
    if(sy > 0){ styleH(H[kDJ][sy], okabeHex[6], markFilledCircle, 2.2); H[kDJ][sy]->SetLineWidth(3); H[kDJ][sy]->Draw("E1 X0 SAME"); }
    gPad->RedrawAxis();
    g.text(ix, 0, 0.10, syName[sy], 0.065, 62);
    if(ix == 0){
      TLegend *lg = makeLegend(0.24, 0.20, 0.98, 0.42, 0.055);
      lg->AddEntry(toy, "toys: mean #pm RMS", "f");
      lg->AddEntry(as, "simple closure", "p");
      TH1D *dl = new TH1D("dl", "", 1, 0., 1.); styleH(dl, okabeHex[6], markFilledCircle, 2.2); dl->SetLineWidth(3);
      lg->AddEntry(dl, "DiJet as pseudo-data", "pe"); lg->Draw();
    }
  }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "(fitted #minus true) / true (%)", 0.05, 0.02, 0.02);
  g.cmsLabel(cv, "Internal", "Simulation   surface fit, Poisson + BB", 1.0);
  savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/csvV2/closureSurface%s.pdf", repo, ptBinTag()));
}
