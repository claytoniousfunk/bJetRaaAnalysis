// PROTOTYPE (2026-12-04, user: "show the template surface stack vs data in a 3d-looking plot"): the nominal
// SURFACE fit of ONE system and jet-pT window as a perspective view of the 25 x 25 muon ptRel x CSVv2 plane,
// the fitted b / c / light components stacked as towers (Okabe-Ito, as plotFitSurface_PF.C) with the data
// as translucent gray boxes on the same cells, drawn by hand through the pad view (ROOT's lego shading is
// opaque; markers, then a smooth surface, earlier on 2026-12-04; DATA_ALPHA sets the opacity), and beside it the flat map of (data - fit) / sqrt(fit) per cell.
// Same fit and drawn model as plotFitSurface_PF.C (copied setup; ssurf::psimple, Barlow-Beeston factors at 1).
// Output: figures/bPurity/PFJets_PbPb/csvV2/fitSurface3D/fitSurface3D_<sys>_<lo>to<hi>.pdf
// Usage, from src/plots/bPurity/ (BJET_SS_ENGINE unset):
//   root -l -b -q -e '#define BJET_PT_7BINS 1' 'plotFitSurface3D_PF.C("pp", 100.)'
#include "../../systematics/systematics_simpleSurface_PF.C"
#include "THStack.h"
#include "TPolyMarker3D.h"
#include "TExec.h"
#include "TView.h"
#include "TPolyLine.h"
#include <algorithm>
#ifndef DATA_ALPHA
#define DATA_ALPHA 0.30
#endif

void plotFitSurface3D_PF(TString sysWant = "pp", double loWant = 100., double theta = 28., double phi = 222.){
  using namespace ssurf;
  setUniform(); nFit = nPR; gsMult = 1.175;
  setJetCollection("PFJets"); initPlotStyle();
  fDpp = TFile::Open(Form("%s/%s", repo, dataName)); fMpp = TFile::Open(Form("%s/%s", repo, mcName)); fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDpp || !fMpp || !fDAA || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  if(tvfEng){ printf("ERROR: unset BJET_SS_ENGINE\n"); return; }
  int sy = -1, w = -1;
  for(int i = 0; i < NSY; i++) if(sysWant == syTag[i]) sy = i;
  for(int i = 0; i < NW; i++) if(fabs(wLo[i] - loWant) < 0.5) w = i;
  if(sy < 0 || w < 0){ printf("ERROR: system %s or window from %g not found\n", sysWant.Data(), loWant); return; }
  const char *longName[NSY] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/fitSurface3D/", repo); gSystem->mkdir(outDir, true);

  static Win X; if(!build(sy, w, X)) return;
  static Win Y; Y = X;
  for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) if(Y.t[0].n[k][j] + Y.t[1].n[k][j] + Y.t[2].n[k][j] <= 0.) Y.d[k][j] = 0.;
  const Fit r = psimple(X, true);
  double N = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) N += Y.d[k][j];
  const double fb = r.fb, tB = Y.t[0].tot, tN = Y.t[1].tot + Y.t[2].tot;
  printf("%s %.0f-%.0f GeV: f_b %.3f, purity %.3f +- %.3f\n", longName[sy], wLo[w], wHi[w], fb, r.p, r.e);

  const double xHi = nPR*ptRelBW, pMax = 5.;
  // z in thousands when large (a ROOT x10^n on a lego axis lands on the frame)
  const int zEx = N > 2e4 ? 3 : 0; const double zSc = pow(10., -zEx);
  TH2D *hc[NF], *hd = new TH2D("hd3", "", nPR, 0., xHi, K, 0., 1.), *hp = (TH2D*) hd->Clone("hp3");
  for(int F = 0; F < NF; F++) hc[F] = (TH2D*) hd->Clone(Form("hc3_%d", F));
  for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){
    const double lb = N*fb*Y.t[0].n[k][j]/tB, lc = N*(1. - fb)*Y.t[1].n[k][j]/tN, ll = N*(1. - fb)*Y.t[2].n[k][j]/tN, lam = lb + lc + ll;
    hd->SetBinContent(j + 1, k + 1, zSc*Y.d[k][j]);
    hc[0]->SetBinContent(j + 1, k + 1, zSc*lb); hc[1]->SetBinContent(j + 1, k + 1, zSc*lc); hc[2]->SetBinContent(j + 1, k + 1, zSc*ll);
    hp->SetBinContent(j + 1, k + 1, lam > 0. ? TMath::Max(-pMax + 1e-3, TMath::Min(pMax - 1e-3, (Y.d[k][j] - lam)/sqrt(lam))) : -99.);   // clamped: COLZ leaves cells beyond the range blank
  }

  TCanvas *cv = new TCanvas("cv3", "", 1800, 820);
  TPad *pl = new TPad("pl", "", 0., 0., 0.58, 0.93), *pr = new TPad("pr", "", 0.58, 0., 1., 0.93);
  pl->Draw(); pr->Draw();
  // left: stacked towers, b on top (drawn last) so the b-rich high-CSVv2 / high-ptRel corner reads at once
  pl->cd(); pl->SetTheta(theta); pl->SetPhi(phi); pl->SetLeftMargin(0.13); pl->SetRightMargin(0.03); pl->SetBottomMargin(0.12); pl->SetTopMargin(0.03);
  const int colF[NF] = {TColor::GetColor(okabeHex[1]), TColor::GetColor(okabeHex[5]), TColor::GetColor(okabeHex[2])};
  THStack *st = new THStack("st3", "");
  for(int F = NF - 1; F >= 0; F--){ hc[F]->SetFillColor(colF[F]); hc[F]->SetLineColor(kGray + 2); hc[F]->SetLineWidth(1); st->Add(hc[F]); }
  st->Draw("LEGO1 0");
  for(TAxis *ax : {st->GetXaxis(), st->GetYaxis(), st->GetZaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(24); ax->SetTitleFont(43); ax->SetTitleSize(28); ax->SetNdivisions(505); }
  st->GetXaxis()->SetTitle("muon #it{p}_{T}^{rel} (GeV)"); st->GetYaxis()->SetTitle("CSVv2");
  st->GetZaxis()->SetTitle(zEx ? Form("muon-tagged jets per cell (10^{%d})", zEx) : "muon-tagged jets per cell");
  st->GetXaxis()->SetTitleOffset(2.2); st->GetYaxis()->SetTitleOffset(2.2); st->GetZaxis()->SetTitleOffset(1.8);
  st->Draw("LEGO1 0");
  // data as translucent gray towers over the stacked fit (2026-12-04, user; markers, then a smooth surface, before)
  // ROOT's lego painter shades box faces with opaque colours, so the data boxes are drawn by hand: every
  // face of every non-empty cell projected through the pad's 3D view as a translucent gray polygon,
  // back to front (the stack stays visible through them)
  pl->Update();
  if(TView *vw = pl->GetView()){
    struct Face { double d; double u[4], v[4]; bool top; };
    std::vector<Face> faces;
    const double ph = phi*TMath::DegToRad(), th = theta*TMath::DegToRad();
    // viewing direction in normalized box coordinates, for the back-to-front order
    const double ex = cos(th)*cos(ph), ey = cos(th)*sin(ph), ez = sin(th);
    const double xr = xHi, yr = 1., zr = st->GetMaximum();
    for(int i = 1; i <= nPR; i++) for(int k = 1; k <= K; k++){
      const double z = hd->GetBinContent(i, k); if(z <= 0.) continue;
      const double x0 = hd->GetXaxis()->GetBinLowEdge(i), x1 = hd->GetXaxis()->GetBinUpEdge(i);
      const double y0 = hd->GetYaxis()->GetBinLowEdge(k), y1 = hd->GetYaxis()->GetBinUpEdge(k);
      const double c[6][4][3] = {
        {{x0,y0,z},{x1,y0,z},{x1,y1,z},{x0,y1,z}},       // top
        {{x0,y0,0},{x1,y0,0},{x1,y0,z},{x0,y0,z}},       // y0 side
        {{x0,y1,0},{x1,y1,0},{x1,y1,z},{x0,y1,z}},       // y1 side
        {{x0,y0,0},{x0,y1,0},{x0,y1,z},{x0,y0,z}},       // x0 side
        {{x1,y0,0},{x1,y1,0},{x1,y1,z},{x1,y0,z}},       // x1 side
        {{x0,y0,0},{x1,y0,0},{x1,y1,0},{x0,y1,0}} };     // bottom
      for(int f = 0; f < 5; f++){
        Face F; F.top = f == 0; double cx = 0., cy = 0., cz = 0.;
        for(int q = 0; q < 4; q++){
          double w[3] = {c[f][q][0], c[f][q][1], c[f][q][2]}, n[3]; vw->WCtoNDC(w, n); F.u[q] = n[0]; F.v[q] = n[1];
          cx += w[0]/xr/4.; cy += w[1]/yr/4.; cz += w[2]/zr/4.;
        }
        F.d = cx*ex + cy*ey + cz*ez; faces.push_back(F);
      }
    }
    std::sort(faces.begin(), faces.end(), [](const Face &a, const Face &b){ return a.d < b.d; });
    const int gry = TColor::GetColor("#7a7a7a"), edge = TColor::GetColor("#3c3c3c");
    for(const Face &F : faces){
      double u[5], v[5]; for(int q = 0; q < 4; q++){ u[q] = F.u[q]; v[q] = F.v[q]; } u[4] = u[0]; v[4] = v[0];
      TPolyLine *pf = new TPolyLine(5, u, v); pf->SetFillColorAlpha(gry, F.top ? DATA_ALPHA : 0.6*DATA_ALPHA); pf->Draw("f");
      TPolyLine *pe = new TPolyLine(5, u, v); pe->SetLineColorAlpha(edge, 0.35); pe->SetLineWidth(1); pe->Draw();
    }
  }
  { TLegend *lg = makeLegend(0.70, 0.74, 0.98, 0.99, 0.042); TH1D *dm = new TH1D("dm3", "", 1, 0, 1); styleH(dm, hexData, markFilledCircle, 1.4);
    TH1D *ds = new TH1D("ds3", "", 1, 0, 1); ds->SetFillColorAlpha(TColor::GetColor("#7a7a7a"), DATA_ALPHA); ds->SetLineColor(kBlack); lg->AddEntry(ds, "data", "f"); for(int F = 0; F < NF; F++) lg->AddEntry(hc[F], Form("%s jets", flLabel[F]), "f"); lg->Draw(); }
  // right: (data - fit) / sqrt(fit), cells without simulation blank
  pr->cd(); pr->SetLeftMargin(0.14); pr->SetRightMargin(0.18); pr->SetBottomMargin(0.13); pr->SetTopMargin(0.06);
  gStyle->SetPalette(kCividis); gStyle->SetNumberContours(64);
  hp->SetMinimum(-pMax); hp->SetMaximum(pMax);
  hp->GetXaxis()->SetTitle("muon #it{p}_{T}^{rel} (GeV)"); hp->GetYaxis()->SetTitle("CSVv2"); hp->GetZaxis()->SetTitle("(data #minus fit) / #sqrt{fit}");
  for(TAxis *ax : {hp->GetXaxis(), hp->GetYaxis(), hp->GetZaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(24); ax->SetTitleFont(43); ax->SetTitleSize(28); }
  hp->GetXaxis()->SetTitleOffset(1.3); hp->GetYaxis()->SetTitleOffset(1.5); hp->GetZaxis()->SetTitleOffset(1.5);
  hp->Draw("COLZ");
  { TExec *exR = new TExec("exR3", "gStyle->SetPalette(kCividis);"); exR->Draw(); }
  hp->Draw("COLZ SAME");
  cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(61); t.SetTextSize(0.045); t.DrawLatex(0.02, 0.945, "CMS");
  t.SetTextFont(52); t.SetTextSize(0.036); t.DrawLatex(0.068, 0.945, "Internal");
  t.SetTextFont(42); t.SetTextSize(0.034); t.SetTextAlign(31);
  t.DrawLatex(0.98, 0.945, Form("%s,  %.0f < #it{p}_{T}^{jet} < %.0f GeV,  #it{b} purity %.3f #pm %.3f", longName[sy], wLo[w], wHi[w], r.p, r.e));
  savePdfTight(cv, outDir + Form("fitSurface3D_%s_%.0fto%.0f.pdf", syTag[sy], wLo[w], wHi[w]));
}
