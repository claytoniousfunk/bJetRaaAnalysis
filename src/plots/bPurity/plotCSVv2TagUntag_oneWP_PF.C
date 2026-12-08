// One CSVv2 working point (2026-10-27, user: "include the purity for tagged/untagged for loose, then show the loose
// efficiency implied from tagged/untagged fits"). Copy of plotCSVv2TagEffFromFits_PF.C for a single working point,
// same fits (plotPtRelCSVv2Cut_fitGrid_PF.C, tagged and untagged ptRel fits 0-fitMax GeV, 60-300 GeV), two figures:
//   tagUntagPurity_wp<cut>_fit<max>.pdf   b purity of the TAGGED (CSVv2 > wp) and the UNTAGGED (CSVv2 < wp, incl. no
//                                         discriminant) jets from their own fits, data (markers, fit errors) and the
//                                         MC truth b fraction of the same templates (lines: PYTHIA in pp, the
//                                         PYTHIA+HYDJET DiJet fractions in PbPb)
//   tagEffFromFits_wp<cut>_fit<max>.pdf   eps_b^tag = f_b^tag N^tag / (f_b^tag N^tag + f_b^untag N^untag), data vs
//                                         the MC template eps_b, data / MC below
// Columns pp, PbPb 50-80 / 30-50 / 10-30 / 0-10%. In the PURITY figure a cell is OPEN when either fit has deviance / ndf > 2.5 or the
// untagged purity is at a limit (as plotCSVv2TagEffFromFits_PF.C); a tagged purity at a limit is also drawn open in
// the purity figure. The EFFICIENCY figure draws every cell solid (2026-10-29, user); the flags are still printed
// and stored (h_badE_ / h_badPTag_ / h_badPUntag_<sys>).
// Figures in figures/bPurity/PFJets_PbPb/csvV2/.
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotCSVv2TagUntag_oneWP_PF.C(0.54, 5.0)'
#include "plotPtRelCSVv2Cut_fitGrid_PF.C"
#include "TGraphErrors.h"

void plotCSVv2TagUntag_oneWP_PF(double wp = 0.54, double fitMax = 5.0){
  using namespace fgrid; using namespace plow; using namespace pcut;
  nFit = (int)(fitMax/ptRelBW + 0.5);
  setJetCollection("PFJets"); initPlotStyle();
  const Model &M1 = models[0];
  const int NCOL = 5; const char *colName[NCOL] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const int colCls[NCOL] = {-1, 3, 2, 1, 0};
  const int NGW = fgrid::NG;
  TFile *fDpp = TFile::Open(Form("%s/%s", repo, dataName)), *fMpp = TFile::Open(Form("%s/%s", repo, mcName)), *fDpb = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDpp || !fMpp || !fDpb || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  double edges[NGW + 1]; for(int w = 0; w < NGW; w++) edges[w] = gLo[w]; edges[NGW] = gHi[NGW - 1];
  const TString wpTag = TString::Format("wp%s", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data());

  // [col][0 = tagged, 1 = untagged]
  TH1D *hP[NCOL][2], *hPM[NCOL][2], *hE[NCOL], *hEM[NCOL], *hA[NCOL];   // hA = purity of ALL muon-tagged jets
  bool badP[NCOL][2][NGW] = {}, badE[NCOL][NGW] = {};
  auto poor = [](const Result &r){ return r.ndf > 0 && r.dev/r.ndf > 2.5; };
  auto atLim = [](const Result &r){ return r.pur < 0.005 || r.pur > 0.995; };
  setCats(Form("cut%.2f", wp));
  printf("\n==== CSVv2 %.2f, fit 0-%.1f GeV:  f_tag (MC) dev/ndf | f_untag (MC) dev/ndf | eps_b data | MC | data/MC\n", wp, fitMax);
  for(int col = 0; col < NCOL; col++) hA[col] = nullptr;
  for(int col = 0; col < NCOL; col++){
    for(int k = 0; k < 2; k++){
      hP[col][k] = new TH1D(Form("h_pur_%s_%d_%d", wpTag.Data(), col, k), "", NGW, edges); hP[col][k]->SetDirectory(nullptr);
      hPM[col][k] = new TH1D(Form("h_purMC_%s_%d_%d", wpTag.Data(), col, k), "", NGW, edges); hPM[col][k]->SetDirectory(nullptr);
    }
    hE[col] = new TH1D(Form("h_eff_%s_%d", wpTag.Data(), col), "", NGW, edges); hE[col]->SetDirectory(nullptr);
    hEM[col] = new TH1D(Form("h_effMC_%s_%d", wpTag.Data(), col), "", NGW, edges); hEM[col]->SetDirectory(nullptr);
    printf("  %s\n", colName[col]);
    for(int w = 0; w < NGW; w++){
      Win X; double nB = 0., nL = 0.;
      if(col == 0){ if(!buildPP(fDpp, fMpp, gLo[w], gHi[w], X)) return; }
      else if(!buildPb(fDpb, colCls[col], gLo[w], gHi[w], X, nB, nL)) return;
      Win T = catWin(X, 1), U = catWin(X, 0);
      Result rT = fitWin(M1, T, T.d), rU = fitWin(M1, U, U.d);
      // MC truth b fraction of the tagged / untagged jets
      double mc[2];
      for(int k = 0; k < 2; k++){ const int cat = k == 0 ? 1 : 0; double s = 0.; for(int F = 0; F < NF; F++) s += X.t[F].tot*X.t[F].eps[cat]; mc[k] = s > 0. ? X.t[0].tot*X.t[0].eps[cat]/s : 0.; }
      hP[col][0]->SetBinContent(w + 1, rT.pur); hP[col][0]->SetBinError(w + 1, rT.epur); hPM[col][0]->SetBinContent(w + 1, mc[0]);
      hP[col][1]->SetBinContent(w + 1, rU.pur); hP[col][1]->SetBinError(w + 1, rU.epur); hPM[col][1]->SetBinContent(w + 1, mc[1]);
      badP[col][0][w] = poor(rT) || atLim(rT); badP[col][1][w] = poor(rU) || atLim(rU);
      const double A = rT.pur*T.nData, B = rU.pur*U.nData;
      const double dA2 = pow(rT.epur*T.nData, 2) + rT.pur*rT.pur*T.nData, dB2 = pow(rU.epur*U.nData, 2) + rU.pur*rU.pur*U.nData;
      const double e = A + B > 0. ? A/(A + B) : 0., ee = A + B > 0. ? sqrt(B*B*dA2 + A*A*dB2)/pow(A + B, 2) : 0.;
      const double eM = X.t[0].eps[1];
      hE[col]->SetBinContent(w + 1, e); hE[col]->SetBinError(w + 1, ee); hEM[col]->SetBinContent(w + 1, eM);
      // all muon-tagged jets: (f_b^tag N^tag + f_b^untag N^untag) / N, the fit errors combined
      if(!hA[col]){ hA[col] = (TH1D*) hE[col]->Clone(Form("hA_%d", col)); hA[col]->SetDirectory(nullptr); hA[col]->Reset(); }
      hA[col]->SetBinContent(w + 1, (A + B)/(T.nData + U.nData)); hA[col]->SetBinError(w + 1, sqrt(pow(rT.epur*T.nData, 2) + pow(rU.epur*U.nData, 2))/(T.nData + U.nData));
      badE[col][w] = poor(rT) || poor(rU) || atLim(rU);
      printf("    %3.0f-%3.0f  %.3f+-%.3f (%.3f) %5.1f/%d | %.3f+-%.3f (%.3f) %5.1f/%d | %.3f +- %.3f | %.3f | %.2f%s\n", gLo[w], gHi[w],
             rT.pur, rT.epur, mc[0], rT.dev, rT.ndf, rU.pur, rU.epur, mc[1], rU.dev, rU.ndf, e, ee, eM, eM > 0. ? e/eM : 0., badE[col][w] ? "  (OPEN)" : "");
    }
  }
  {
    TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagUntag_PF_%s_fit%g.root", repo, wpTag.Data(), fitMax), "RECREATE");
    const char *cT[NCOL] = {"pp", "C4", "C3", "C2", "C1"};
    for(int col = 0; col < NCOL; col++){
      hP[col][0]->Write(Form("h_purTag_data_%s", cT[col])); hP[col][1]->Write(Form("h_purUntag_data_%s", cT[col]));
      hPM[col][0]->Write(Form("h_purTag_MC_%s", cT[col])); hPM[col][1]->Write(Form("h_purUntag_MC_%s", cT[col]));
      hA[col]->Write(Form("h_purAll_data_%s", cT[col])); hE[col]->Write(Form("h_effB_data_%s", cT[col])); hEM[col]->Write(Form("h_effB_MC_%s", cT[col]));
      // fit-quality flags (1 = open): efficiency, tagged purity, untagged purity
      { TH1D *f[3]; const char *fn[3] = {"h_badE", "h_badPTag", "h_badPUntag"};
        for(int q = 0; q < 3; q++){ f[q] = (TH1D*) hE[col]->Clone(Form("%s_%s", fn[q], cT[col])); f[q]->Reset(); }
        for(int w = 0; w < NGW; w++){ f[0]->SetBinContent(w + 1, badE[col][w]); f[1]->SetBinContent(w + 1, badP[col][0][w]); f[2]->SetBinContent(w + 1, badP[col][1][w]); }
        for(int q = 0; q < 3; q++) f[q]->Write(); }
    }
    fo->Close();
  }
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/", repo);
  // graphs: filled for measured cells, open for the rest
  auto drawData = [&](TH1D *h, const bool *bad, const char *hex, int mk, int mkOpen, TH1D *ref){
    TGraphErrors *gf = new TGraphErrors(), *go = new TGraphErrors();
    for(int w = 0; w < NGW; w++){
      double v = h->GetBinContent(w + 1), ev = h->GetBinError(w + 1);
      if(ref){ const double m = ref->GetBinContent(w + 1); if(m <= 0.) continue; v /= m; ev /= m; }
      TGraphErrors *gg = bad[w] ? go : gf; gg->SetPoint(gg->GetN(), h->GetBinCenter(w + 1), v); gg->SetPointError(gg->GetN() - 1, 0., ev);
    }
    const int c = TColor::GetColor(hex);
    for(auto *gg : {gf, go}){ gg->SetMarkerColor(c); gg->SetLineColor(c); gg->SetMarkerSize(2.4); gg->SetLineWidth(3); }
    gf->SetMarkerStyle(mk); go->SetMarkerStyle(mkOpen);
    if(gf->GetN()) gf->Draw("PZ SAME"); if(go->GetN()) go->Draw("PZ SAME");
  };

  // ---- figure 1: tagged / untagged purity
  {
    TCanvas *cv = new TCanvas("cvPur", "", 2400, 800);
    const double lm = 0.06, rm = 0.01, bm = 0.27, tm = 0.11;
    GridPads g = makeGridPads(cv, NCOL, 1, lm, rm, bm, tm);
    const char *hexK[2] = {okabeHex[1], okabeHex[5]}; const int mkK[2] = {markFilledCircle, markFilledSquare}, opK[2] = {24, 25};
    for(int col = 0; col < NCOL; col++){
      g.at(col, 0)->cd();
      TH1F *fr = gPad->DrawFrame(edges[0], 0., edges[NGW], 1.35); g.styleFrame(fr, col, 0, 0.05);
      fr->GetYaxis()->SetLabelSize(col == 0 ? 0.06 : 0.); fr->GetXaxis()->SetLabelSize(0.06);
      for(int k = 0; k < 2; k++){
        TH1D *m = hPM[col][k]; styleLine(m, hexK[k], 4); m->SetLineStyle(2); m->Draw("HIST SAME");
        drawData(hP[col][k], badP[col][k], hexK[k], mkK[k], opK[k], nullptr);
      }
      gPad->RedrawAxis(); g.text(col, 0, 0.08, colName[col], 0.065, 62);
    }
    cv->cd();
    TLegend *lg = makeLegend(0.06, 0.005, 0.99, 0.09, 0.034); lg->SetNColumns(3);
    for(int k = 0; k < 2; k++){
      TH1D *kd = new TH1D(Form("kd%d", k), "", 1, 0, 1), *km = new TH1D(Form("km%d", k), "", 1, 0, 1);
      styleH(kd, hexK[k], mkK[k], 2.2); kd->SetLineWidth(3); styleLine(km, hexK[k], 4); km->SetLineStyle(2);
      lg->AddEntry(kd, k == 0 ? Form("data, tagged (CSVv2 > %.2f)", wp) : Form("data, untagged (CSVv2 < %.2f)", wp), "pe");
      lg->AddEntry(km, k == 0 ? "MC truth, tagged" : "MC truth, untagged", "l");
      if(k == 0){ TH1D *ko = new TH1D("ko", "", 1, 0, 1); styleH(ko, hexData, 24, 2.2); ko->SetLineWidth(3); lg->AddEntry(ko, "open: dev./ndf > 2.5 or at a limit", "pe"); }
    }
    lg->Draw();
    TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.05);
    a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.14, "#it{p}_{T}^{jet} (GeV)");
    a.SetTextAngle(90); a.SetTextAlign(33); a.DrawLatex(0.012, 1. - tm, "b purity");
    g.cmsLabel(cv, "Internal", Form("5.02 TeV,  muon-tagged jets,  separate #it{p}_{T}^{rel} fits (< %.0f GeV) to the tagged and untagged jets", fitMax), 1.2);
    savePdfTight(cv, outDir + Form("tagUntagPurity_%s_fit%g.pdf", wpTag.Data(), fitMax));
  }
  // ---- figure 2: inferred b-tag efficiency, data vs MC, data / MC below
  {
    TCanvas *cv = new TCanvas("cvEff", "", 2400, 1150);
    const double lm = 0.06, rm = 0.01, bm = 0.21, tm = 0.08;
    GridPads g = makeGridPads(cv, NCOL, 2, lm, rm, bm, tm);
    const double inner = 1. - bm - tm, yS = bm + 0.38*inner;
    const char *hexW = okabeHex[5];
    for(int col = 0; col < NCOL; col++){
      TPad *pt = g.at(col, 0), *pb = g.at(col, 1);
      const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
      pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
      pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
      pt->cd();
      TH1F *fr = gPad->DrawFrame(edges[0], 0., edges[NGW], 1.15); g.styleFrame(fr, col, 0, 0.05);
      fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(col == 0 ? 0.06 : 0.); fr->GetYaxis()->ChangeLabel(1, -1, 0.);
      styleLine(hEM[col], hexW, 4); hEM[col]->Draw("HIST SAME");
      drawData(hE[col], badE[col], hexW, markFilledSquare, markFilledSquare, nullptr);   // efficiency: every cell solid (user, 2026-10-29)
      gPad->RedrawAxis(); g.text(col, 0, 0.09, colName[col], 0.070, 62);
      pb->cd();
      TH1F *fr2 = gPad->DrawFrame(edges[0], 0., edges[NGW], 1.5); g.styleFrame(fr2, col, 1, 0.05);
      fr2->GetYaxis()->SetLabelSize(col == 0 ? 0.075 : 0.); fr2->GetXaxis()->SetLabelSize(0.075); fr2->GetYaxis()->SetNdivisions(503); fr2->GetYaxis()->ChangeLabel(-1, -1, -1);
      TLine *u = new TLine(edges[0], 1., edges[NGW], 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
      drawData(hE[col], badE[col], hexW, markFilledSquare, markFilledSquare, hEM[col]);
      gPad->RedrawAxis();
    }
    cv->cd();
    TLegend *lg = makeLegend(0.06, 0.005, 0.99, 0.10, 0.032); lg->SetNColumns(2);
    { TH1D *k1 = new TH1D("tk1", "", 1, 0, 1), *k2 = new TH1D("tk2", "", 1, 0, 1);
      styleH(k1, hexW, markFilledSquare, 2.2); k1->SetLineWidth(3); styleLine(k2, hexW, 4);
      lg->AddEntry(k1, "data, from the tagged + untagged fits", "pe"); lg->AddEntry(k2, "MC (templates)", "l"); }
    lg->Draw();
    TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.034);
    a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.115, "#it{p}_{T}^{jet} (GeV)");
    a.SetTextAngle(90); a.DrawLatex(0.016, 1. - tm, "b-tag efficiency #varepsilon_{b}^{tag}"); a.DrawLatex(0.016, yS - 0.005, "data / MC");
    g.cmsLabel(cv, "Internal", Form("5.02 TeV,  CSVv2 > %.2f,  #varepsilon_{b}^{tag} = f_{b}^{tag}N^{tag} / (f_{b}^{tag}N^{tag} + f_{b}^{untag}N^{untag})", wp), 1.2);
    savePdfTight(cv, outDir + Form("tagEffFromFits_%s_fit%g.pdf", wpTag.Data(), fitMax));
  }
}
