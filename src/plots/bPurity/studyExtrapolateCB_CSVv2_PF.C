// EXTRAPOLATED c / b of the CSVv2-tagged muon jets into the high jet-pT windows, pp and the four PbPb classes
// (2026-11-10, user: step 4 of Olga's 2026-11-03 proposal -- "take the pT dependence from MC/pp, normalize it to the
// data's fitted c/b in the first three windows, and extrapolate to the last two").
//
// Inputs, no refit: rootFiles/bPurityResults/fittedCB_PF_wp<cut><gsTag>.root of studyFittedCB_CSVv2_PF.C (run first with
// the same g->bb mode): fitted data c / b (tagged jets, light pinned at MC), MC truth c / b (natural share), fitted f_b,
// MC light fraction f_l.
// Per system, with a SHAPE S(pT):
//   K = weighted mean over 80-100, 100-120, 120-150 GeV of (data c / b) / S          (errors: data (+) shape)
//   c / b (150-200, 200-300) = K S,  error = K S (+) [sigma_K / K, sigma_S / S]
// Shapes: "own MC" = the system's MC truth c / b; "pp MC" = PYTHIA pp truth (the best-measured MC trend, used for every
// system); "pp data" = the pp fitted c / b (printout only, PbPb).
// Compared with the free fit in the same windows (pull), and turned into the TAGGED b purity it implies: with the light
// fraction pinned the tagged fit has a single parameter, so fixing c / b fixes it, P_tag = (1 - f_l) / (1 + c / b)
// (this is step 5 in this fit model: the refit with c / b fixed has no free parameter left). P_tag fixed / free is the
// factor the all-jet purity, and R_Z(b) of that system, would move by (f_pass and eps_b unchanged).
//
// Figure figures/bPurity/PFJets_PbPb/csvV2/truthFractions/extrapolatedCB_wp<cut><gsTag>.pdf: columns pp, 50-80 ... 0-10%;
// top c / b: free fit and K x pp MC (own-MC shape in the printout and output file only), extrapolation region shaded;
// bottom tagged b purity, free vs c / b fixed at K x pp MC.
// Output rootFiles/bPurityResults/extrapolatedCB_PF_wp<cut><gsTag>.root.
// Usage, from src/plots/bPurity/:  root -l -b -q 'studyExtrapolateCB_CSVv2_PF.C(0.54, "abs")'   ("" = nominal g->bb x 1.175)
#include "../../../headers/plotting/plotStyle.h"
const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";

namespace xcb {
const int NWT = 7, NR = 5, W1 = 2, W2 = 4;   // normalization windows 80-150 GeV
const double wL[NWT] = {60., 70., 80., 100., 120., 150., 200.}, wH[NWT] = {70., 80., 100., 120., 150., 200., 300.};
const char *rName[NR] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}, *rTag[NR] = {"pp", "C4", "C3", "C2", "C1"};
struct Ext { double K = 0., eK = 0., chi2 = 0., p[NWT] = {}, ep[NWT] = {}; };
// normalize shape s (errors es) to data d (errors ed) over W1..W2; prediction K s at every window
Ext extrap(const double *d, const double *ed, const double *s, const double *es){
  Ext X; double S = 0., Sy = 0.; double r[NWT], er[NWT];
  for(int w = W1; w <= W2; w++){ r[w] = d[w]/s[w]; er[w] = fabs(r[w])*sqrt(pow(ed[w]/d[w], 2) + pow(es[w]/s[w], 2)); const double q = 1./(er[w]*er[w]); S += q; Sy += q*r[w]; }
  X.K = Sy/S; X.eK = 1./sqrt(S);
  for(int w = W1; w <= W2; w++) X.chi2 += pow((r[w] - X.K)/er[w], 2);
  for(int w = 0; w < NWT; w++){ X.p[w] = X.K*s[w]; X.ep[w] = X.p[w]*sqrt(pow(X.eK/X.K, 2) + pow(es[w]/s[w], 2)); }
  return X;
}
}

void studyExtrapolateCB_CSVv2_PF(double wp = 0.54, TString gsMode = "abs", TString fitTag = ""){   // fitTag: the fit variant of studyFittedCB_CSVv2_PF.C (its fitEngineTag(), e.g. "_lightFixMC_bin0p2")
  using namespace xcb;
  initPlotStyle();
  const TString gsTag = TString(gsMode == "abs" ? "_gsAbs" : gsMode == "nat" ? "_gsNat" : "") + fitTag;
  const TString wpS = TString::Format("%.2f", wp), wpTag = TString("wp") + TString(wpS).ReplaceAll(".", "p");
  TFile *fI = TFile::Open(Form("%s/rootFiles/bPurityResults/fittedCB_PF_%s%s.root", repo, wpTag.Data(), gsTag.Data()));
  if(!fI || fI->IsZombie()){ printf("ERROR: run studyFittedCB_CSVv2_PF.C(%.2f, \"%s\") first\n", wp, gsMode.Data()); return; }
  double d[NR][NWT], ed[NR][NWT], m[NR][NWT], em[NR][NWT], fb[NR][NWT], efb[NR][NWT], fl[NR][NWT];
  for(int r = 0; r < NR; r++){
    TH1 *a = (TH1*) fI->Get(Form("h_cbData_%s", rTag[r])), *b = (TH1*) fI->Get(Form("h_cbMC_%s", rTag[r]));
    TH1 *c = (TH1*) fI->Get(Form("h_fbData_%s", rTag[r])), *l = (TH1*) fI->Get(Form("h_flMC_%s", rTag[r]));
    if(!a || !b || !c || !l){ printf("ERROR: %s histograms missing (rerun studyFittedCB_CSVv2_PF.C)\n", rTag[r]); return; }
    for(int w = 0; w < NWT; w++){ d[r][w] = a->GetBinContent(w + 1); ed[r][w] = a->GetBinError(w + 1); m[r][w] = b->GetBinContent(w + 1); em[r][w] = b->GetBinError(w + 1);
      fb[r][w] = c->GetBinContent(w + 1); efb[r][w] = c->GetBinError(w + 1); fl[r][w] = l->GetBinContent(w + 1); }
  }
  const int NS = 3; const char *sN[NS] = {"own MC", "pp MC", "pp data"};
  Ext E[NR][NS];
  for(int r = 0; r < NR; r++){
    E[r][0] = extrap(d[r], ed[r], m[r], em[r]);
    E[r][1] = extrap(d[r], ed[r], m[0], em[0]);
    E[r][2] = extrap(d[r], ed[r], d[0], ed[0]);
  }
  auto pTag = [&](int r, int w, double cb, double ecb, double &e){ const double f = 1. - fl[r][w]; e = f*ecb/pow(1. + cb, 2); return f/(1. + cb); };

  printf("\nc / b extrapolated from 80-150 GeV (g->bb template: %s), CSVv2 > %s\n", gsMode == "abs" ? "natural + 0.175" : gsMode == "nat" ? "natural" : "natural x 1.175", wpS.Data());
  for(int r = 0; r < NR; r++){
    printf("%s\n", rName[r]);
    for(int s = 0; s < NS; s++){ if(r == 0 && s > 0) continue;
      printf("  shape %-8s K = %.3f +- %.3f (chi2 %.1f/2)\n", sN[s], E[r][s].K, E[r][s].eK, E[r][s].chi2); }
    for(int w = W2 + 1; w < NWT; w++){
      printf("  %3.0f-%3.0f GeV: free fit c/b %.3f +- %.3f, P_tag %.3f +- %.3f\n", wL[w], wH[w], d[r][w], ed[r][w], fb[r][w], efb[r][w]);
      for(int s = 0; s < NS; s++){ if(r == 0 && s > 0) continue;
        const Ext &X = E[r][s]; double eP = 0.; const double P = pTag(r, w, X.p[w], X.ep[w], eP);
        printf("      %-8s c/b %.3f +- %.3f (free - extrap: %+.1f sigma) -> P_tag %.3f +- %.3f, fixed / free %.3f\n", sN[s], X.p[w], X.ep[w],
               (d[r][w] - X.p[w])/sqrt(ed[r][w]*ed[r][w] + X.ep[w]*X.ep[w]), P, eP, P/fb[r][w]);
      }
    }
  }

  // ---- output
  TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/extrapolatedCB_PF_%s%s.root", repo, wpTag.Data(), gsTag.Data()), "RECREATE");
  double edges[NWT + 1]; for(int w = 0; w < NWT; w++) edges[w] = wL[w]; edges[NWT] = wH[NWT - 1];
  const char *sT[NS] = {"ownMC", "ppMC", "ppData"};
  for(int r = 0; r < NR; r++) for(int s = 0; s < NS; s++){
    TH1D *h = new TH1D(Form("h_cbExtrap_%s_%s", sT[s], rTag[r]), Form("c/b = K x %s shape, K from 80-150 GeV;jet p_{T} (GeV)", sN[s]), NWT, edges);
    TH1D *hp = new TH1D(Form("h_pTagFixed_%s_%s", sT[s], rTag[r]), Form("tagged b purity at c/b = K x %s shape;jet p_{T} (GeV)", sN[s]), NWT, edges);
    for(int w = 0; w < NWT; w++){ double eP = 0.; const double P = pTag(r, w, E[r][s].p[w], E[r][s].ep[w], eP);
      h->SetBinContent(w + 1, E[r][s].p[w]); h->SetBinError(w + 1, E[r][s].ep[w]); hp->SetBinContent(w + 1, P); hp->SetBinError(w + 1, eP); }
    h->SetDirectory(nullptr); hp->SetDirectory(nullptr); fo->cd(); h->Write(); hp->Write();
  }
  fo->cd(); TNamed info("info", Form("c/b extrapolated from 80-150 GeV, CSVv2 > %s, input fittedCB_PF_%s%s.root", wpS.Data(), wpTag.Data(), gsTag.Data())); info.Write(); fo->Close();

  // ---- figure
  const double lm = 0.075, rm = 0.015, bm = 0.13, tm = 0.10, T = 0.036, fTop = 0.55;
  const double iw = (1. - lm - rm)/NR, hTop = (1. - bm - tm)*fTop, hBot = (1. - bm - tm)*(1. - fTop);
  TCanvas *cv = new TCanvas("cvXCB", "", 2600, 1400);
  const int colD = TColor::GetColor(okabeHex[5]), colO = TColor::GetColor(okabeHex[1]), colP = TColor::GetColor(okabeHex[1]);   // orange: the K x pp MC series against the blue data
  TLegend *lg = nullptr;
  for(int row = 0; row < 2; row++) for(int r = 0; r < NR; r++){
    const double x1 = r == 0 ? 0. : lm + r*iw, x2 = r == NR - 1 ? 1. : lm + (r + 1)*iw;
    const double y2 = row == 0 ? 1. : 1. - tm - hTop, y1 = row == 0 ? 1. - tm - hTop : 0.;
    const double pw = x2 - x1, ph = y2 - y1, sz = T/ph;
    cv->cd(); TPad *p = new TPad(Form("px_%d_%d", row, r), "", x1, y1, x2, y2); p->Draw(); p->cd();
    p->SetLeftMargin(r == 0 ? lm/pw : 0.); p->SetRightMargin(r == NR - 1 ? rm/pw : 0.);
    p->SetTopMargin(row == 0 ? tm/ph : 0.); p->SetBottomMargin(row == 1 ? bm/ph : 0.); p->SetTicks(1, 1);
    const double yHi = row == 0 ? 1.6 : 1.05;
    TH1F *fr = gPad->DrawFrame(50., 0., 310., yHi);
    for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(42); }
    fr->GetYaxis()->SetLabelSize(r == 0 ? 0.85*sz : 0.); fr->GetXaxis()->SetLabelSize(row == 1 ? 0.85*sz : 0.);
    fr->GetYaxis()->SetNdivisions(505); fr->GetXaxis()->SetNdivisions(503);
    if(row == 1) fr->GetYaxis()->ChangeLabel(-1, -1, 0.);
    if(r != NR - 1) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);
    fr->GetXaxis()->SetTickLength(16./(ph*cv->GetWh())); fr->GetYaxis()->SetTickLength(16./(pw*cv->GetWw()));
    TBox *bx = new TBox(150., 0., 300., yHi); bx->SetFillColorAlpha(kGray, 0.35); bx->SetLineWidth(0); bx->Draw();
    TBox *bn = new TBox(80., 0., 150., yHi); bn->SetFillStyle(0); bn->SetLineColor(kGray + 1); bn->SetLineStyle(2); bn->SetLineWidth(2); bn->Draw();
    auto mk = [&](int col, int st, double ms){ TGraphErrors *g = new TGraphErrors(); g->SetMarkerStyle(st); g->SetMarkerSize(ms); g->SetMarkerColor(col); g->SetLineColor(col); g->SetLineWidth(3); return g; };
    TGraphErrors *gD = mk(colD, 20, 3.4), *gO = mk(colO, 21, 3.0), *gP = mk(colP, 21, 3.0);
    for(int w = 0; w < NWT; w++){
      const double xc = 0.5*(wL[w] + wH[w]), xe = 0.5*(wH[w] - wL[w]);
      if(row == 0){
        gD->SetPoint(w, xc, d[r][w]); gD->SetPointError(w, xe, ed[r][w]);
        gO->SetPoint(w, xc, E[r][0].p[w]); gO->SetPointError(w, xe, E[r][0].ep[w]);
        gP->SetPoint(w, xc, E[r][1].p[w]); gP->SetPointError(w, xe, E[r][1].ep[w]);
      } else {
        gD->SetPoint(w, xc, fb[r][w]); gD->SetPointError(w, xe, efb[r][w]);
        double e0 = 0., e1 = 0.; const double P0 = pTag(r, w, E[r][0].p[w], E[r][0].ep[w], e0), P1 = pTag(r, w, E[r][1].p[w], E[r][1].ep[w], e1);
        if(w > W2){ gO->SetPoint(gO->GetN(), xc, P0); gO->SetPointError(gO->GetN() - 1, xe, e0); gP->SetPoint(gP->GetN(), xc, P1); gP->SetPointError(gP->GetN() - 1, xe, e1); }
      }
    }
    gP->Draw("P SAME"); gD->Draw("P SAME");   // 2026-11-10 (user): K x pp MC only in the figure; own-MC numbers stay in the printout and file
    if(row == 0 && r == 1){ lg = new TLegend(0.40, 1. - 0.95*tm, 0.99, 1. - 0.10*tm); lg->SetNColumns(2); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(T);
      lg->AddEntry(gD, "data, free fit", "pe"); lg->AddEntry(gP, "K #times pp MC", "pe"); }
    gPad->RedrawAxis();
    if(row == 0){ TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.85*sz); la.SetTextAlign(13); la.DrawLatex((r == 0 ? lm/pw : 0.) + 0.05, 1. - tm/ph - 0.05, rName[r]); }
  }
  cv->cd(); lg->Draw();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(T); a.SetTextAngle(90); a.SetTextAlign(22);
  a.DrawLatex(0.018, 1. - tm - 0.5*hTop, "c / b"); a.DrawLatex(0.018, bm + 0.5*hBot, "tagged b purity");
  a.SetTextAngle(0); a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.012, "jet #it{p}_{T} (GeV)");
  a.SetTextAlign(11); a.SetTextFont(61); a.SetTextSize(1.2*T); a.DrawLatex(0.005, 1. - 0.45*tm, "CMS");
  a.SetTextFont(52); a.SetTextSize(T); a.DrawLatex(0.005, 1. - 0.85*tm, "Internal");
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/truthFractions/", repo); gSystem->mkdir(outDir, true);
  savePdfTight(cv, outDir + "extrapolatedCB_" + wpTag + gsTag + ".pdf");
  printf("figure %sextrapolatedCB_%s%s.pdf\n", outDir.Data(), wpTag.Data(), gsTag.Data());
}
