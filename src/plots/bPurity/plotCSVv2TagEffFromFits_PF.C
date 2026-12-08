// CSVv2 b-tag efficiency of muon-tagged jets INFERRED FROM THE DATA by fitting the tagged and the untagged jets
// separately (2026-10-27, user: "calculate the inferred tagging efficiency e_b^tag = (f_b^tag N_data^tag) /
// (f_b^tag N_data^tag + f_b^untag N_data^untag). Make a plot"):
//   f_b^tag    b purity of the jets PASSING the cut (CSVv2 > wp), ptRel fit 0-fitMax GeV
//   f_b^untag  b purity of the jets FAILING it (CSVv2 < wp, incl. no discriminant), same fit, failing-jet templates
//   N^tag, N^untag  the data jets in each (ptRel 0-5 GeV)
// i.e. b jets that pass / all b jets, with each b count from its own fit. Unlike the "data-implied" efficiency of
// plotCSVv2Efficiency_PF.C (eps_b(MC) x P_CSVv2 / P_nominal) it does not use the nominal all-jet purity.
// The fits are those of plotPtRelCSVv2Cut_fitGrid_PF.C (included; tagged and untagged grids, same windows 60-300
// GeV). Error: the two fits' errors and Poisson N, taken as independent (disjoint jets; the shared MC template
// statistics are ignored). Every cell is drawn solid (2026-10-29, user); a cell is FLAGGED in the printout when either fit has deviance / ndf > 2.5 or the UNTAGGED purity is
// at a limit (0 or 1): there the efficiency is not a measurement (central PbPb 60-100 GeV untagged fits fail).
// A TAGGED purity at 1.0 is expected at tight cuts and kept filled; it makes the efficiency an upper bound.
// MC: eps_b of the templates (b jets passing / all), as the cut fits build them.
// Output: rootFiles/bPurityResults/csvV2TagEffFromFits_PF_fit<max>.root (h_effB_{data,MC}_<wp>_<sys>)
// Figure: figures/bPurity/PFJets_PbPb/csvV2/tagEffFromFits_allWPs_fit<max>.pdf
//   top: eps_b, data (markers) and MC (lines) per working point; bottom: data / MC
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotCSVv2TagEffFromFits_PF.C(5.0)'
#include "plotPtRelCSVv2Cut_fitGrid_PF.C"
#include "TGraphErrors.h"

void plotCSVv2TagEffFromFits_PF(double fitMax = 5.0){
  using namespace fgrid; using namespace plow; using namespace pcut;
  nFit = (int)(fitMax/ptRelBW + 0.5);
  setJetCollection("PFJets"); initPlotStyle();
  const Model &M1 = models[0];
  const int NWP = 4; const double cutV[NWP] = {0.54, 0.84, 0.90, 0.96}; const char *wpName[NWP] = {"loose", "medium", "shapes", "tight"};
  const int NCOL = 5; const char *colName[NCOL] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"}, *colTag[NCOL] = {"pp", "C4", "C3", "C2", "C1"};
  const int colCls[NCOL] = {-1, 3, 2, 1, 0};
  const int NGW = fgrid::NG;
  TFile *fDpp = TFile::Open(Form("%s/%s", repo, dataName)), *fMpp = TFile::Open(Form("%s/%s", repo, mcName)), *fDpb = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDpp || !fMpp || !fDpb || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  double edges[NGW + 1]; for(int w = 0; w < NGW; w++) edges[w] = gLo[w]; edges[NGW] = gHi[NGW - 1];

  TH1D *hD[NCOL][NWP], *hM[NCOL][NWP]; bool bad[NCOL][NWP][NGW] = {};
  auto poor = [](const Result &r){ return r.ndf > 0 && r.dev/r.ndf > 2.5; };
  auto atLim = [](const Result &r){ return r.pur < 0.005 || r.pur > 0.995; };
  for(int p = 0; p < NWP; p++){
    setCats(Form("cut%.2f", cutV[p]));
    printf("\n==== CSVv2 %.2f, fit 0-%.1f GeV:  f_tag (N_tag) | f_untag (N_untag) | eps_b data | eps_b MC | data/MC\n", cutV[p], fitMax);
    for(int col = 0; col < NCOL; col++){
      hD[col][p] = new TH1D(Form("h_effB_data_%s_%s", wpName[p], colTag[col]), "", NGW, edges);
      hM[col][p] = new TH1D(Form("h_effB_MC_%s_%s", wpName[p], colTag[col]), "", NGW, edges);
      hD[col][p]->SetDirectory(nullptr); hM[col][p]->SetDirectory(nullptr);
      printf("  %s\n", colName[col]);
      for(int w = 0; w < NGW; w++){
        Win X; double nB = 0., nL = 0.;
        if(col == 0){ if(!buildPP(fDpp, fMpp, gLo[w], gHi[w], X)) return; }
        else if(!buildPb(fDpb, colCls[col], gLo[w], gHi[w], X, nB, nL)) return;
        Win T = catWin(X, 1), U = catWin(X, 0);
        Result rT = fitWin(M1, T, T.d), rU = fitWin(M1, U, U.d);
        const double A = rT.pur*T.nData, B = rU.pur*U.nData;
        const double dA2 = pow(rT.epur*T.nData, 2) + rT.pur*rT.pur*T.nData, dB2 = pow(rU.epur*U.nData, 2) + rU.pur*rU.pur*U.nData;
        const double e = A + B > 0. ? A/(A + B) : 0., ee = A + B > 0. ? sqrt(B*B*dA2 + A*A*dB2)/pow(A + B, 2) : 0.;
        const double eM = X.t[0].eps[1];
        hD[col][p]->SetBinContent(w + 1, e); hD[col][p]->SetBinError(w + 1, ee); hM[col][p]->SetBinContent(w + 1, eM);
        bad[col][p][w] = poor(rT) || poor(rU) || atLim(rU);
        printf("    %3.0f-%3.0f  %.3f+-%.3f (%7.0f) %4.1f/%d | %.3f+-%.3f (%7.0f) %5.1f/%d | %.3f +- %.3f | %.3f | %.2f%s\n", gLo[w], gHi[w],
               rT.pur, rT.epur, T.nData, rT.dev, rT.ndf, rU.pur, rU.epur, U.nData, rU.dev, rU.ndf, e, ee, eM, eM > 0. ? e/eM : 0., bad[col][p][w] ? "  (OPEN: poor fit / untagged at limit)" : (atLim(rT) ? "  (tagged at limit: upper bound)" : ""));
      }
    }
  }
  {
    TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagEffFromFits_PF_fit%g.root", repo, fitMax), "RECREATE");
    for(int col = 0; col < NCOL; col++) for(int p = 0; p < NWP; p++){ hD[col][p]->Write(); hM[col][p]->Write(); }
    fo->Close();
  }

  TCanvas *cv = new TCanvas("cvTE", "", 2400, 1150);
  const double lm = 0.06, rm = 0.01, bm = 0.21, tm = 0.08;
  GridPads g = makeGridPads(cv, NCOL, 2, lm, rm, bm, tm);
  const double inner = 1. - bm - tm, yS = bm + 0.38*inner;
  const char *hexWP[NWP] = {okabeHex[5], okabeHex[1], okabeHex[2], okabeHex[6]};
  const int markWP[NWP] = {markFilledSquare, markFilledDiamond, markFilledCircle, 34}, openWP[NWP] = {25, 27, 24, 28};
  TLegend *lg = nullptr;
  for(int col = 0; col < NCOL; col++){
    TPad *pt = g.at(col, 0), *pb = g.at(col, 1);
    const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
    pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
    pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
    pt->cd();
    TH1F *fr = gPad->DrawFrame(edges[0], 0., edges[NGW], 1.15); g.styleFrame(fr, col, 0, 0.05);
    fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(col == 0 ? 0.06 : 0.); fr->GetYaxis()->ChangeLabel(1, -1, 0.);
    pb->cd();
    TH1F *fr2 = gPad->DrawFrame(edges[0], 0., edges[NGW], 1.5); g.styleFrame(fr2, col, 1, 0.05);
    fr2->GetYaxis()->SetLabelSize(col == 0 ? 0.075 : 0.); fr2->GetXaxis()->SetLabelSize(0.075); fr2->GetYaxis()->SetNdivisions(503); fr2->GetYaxis()->ChangeLabel(-1, -1, -1);
    TLine *u = new TLine(edges[0], 1., edges[NGW], 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
    for(int p = 0; p < NWP; p++){
      TH1D *hm = hM[col][p]; styleLine(hm, hexWP[p], 4);
      pt->cd(); hm->Draw("HIST SAME");
      // data as graphs, split into measured (filled) and not-a-measurement (open) cells; ratio the same
      TGraphErrors *dg = new TGraphErrors(), *db = new TGraphErrors(), *rg = new TGraphErrors(), *rb = new TGraphErrors();
      for(int w = 0; w < NGW; w++){
        const double x = hD[col][p]->GetBinCenter(w + 1), v = hD[col][p]->GetBinContent(w + 1), ev = hD[col][p]->GetBinError(w + 1), m = hm->GetBinContent(w + 1);
        TGraphErrors *gd = bad[col][p][w] ? db : dg, *gr = bad[col][p][w] ? rb : rg;
        gd->SetPoint(gd->GetN(), x, v); gd->SetPointError(gd->GetN() - 1, 0., ev);
        if(m > 0.){ gr->SetPoint(gr->GetN(), x, v/m); gr->SetPointError(gr->GetN() - 1, 0., ev/m); }
      }
      auto sty = [&](TGraphErrors *gg, int mk){ const int c = TColor::GetColor(hexWP[p]); gg->SetMarkerColor(c); gg->SetLineColor(c); gg->SetMarkerStyle(mk); gg->SetMarkerSize(2.2); gg->SetLineWidth(3); };
      sty(dg, markWP[p]); sty(rg, markWP[p]); sty(db, markWP[p]); sty(rb, markWP[p]);   // every cell solid (user, 2026-10-29); the flag is printed
      pt->cd(); if(dg->GetN()) dg->Draw("PZ SAME"); if(db->GetN()) db->Draw("PZ SAME");
      pb->cd(); if(rg->GetN()) rg->Draw("PZ SAME"); if(rb->GetN()) rb->Draw("PZ SAME");
      if(col == 0 && p == 0){ cv->cd(); lg = makeLegend(0.06, 0.005, 0.99, 0.10, 0.030); lg->SetNColumns(4); }
      if(col == 0) { TH1D *k = (TH1D*) hm->Clone(Form("lk%d", p)); k->SetDirectory(nullptr); styleH(k, hexWP[p], markWP[p], 2.2); k->SetLineWidth(4); lg->AddEntry(k, Form("CSVv2 > %.2f", cutV[p]), "lp"); }
    }
    pt->cd(); gPad->RedrawAxis(); g.text(col, 0, 0.09, colName[col], 0.070, 62);
    pb->cd(); gPad->RedrawAxis();
  }
  { TH1D *k1 = new TH1D("tkey1", "", 1, 0, 1), *k2 = new TH1D("tkey2", "", 1, 0, 1), *k3 = new TH1D("tkey3", "", 1, 0, 1);
    styleH(k1, hexData, markFilledCircle, 2.0); k1->SetLineWidth(3); styleLine(k2, hexData, 4); delete k3;
    lg->AddEntry(k1, "data, from the tagged + untagged fits", "pe"); lg->AddEntry(k2, "MC (templates)", "l"); }
  cv->cd(); lg->Draw();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.034);
  a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.115, "#it{p}_{T}^{jet} (GeV)");
  a.SetTextAngle(90); a.DrawLatex(0.016, 1. - tm, "b-tag efficiency #varepsilon_{b}^{tag}"); a.DrawLatex(0.016, yS - 0.005, "data / MC");
  g.cmsLabel(cv, "Internal", Form("5.02 TeV,  muon-tagged jets,  #varepsilon_{b}^{tag} = f_{b}^{tag}N^{tag} / (f_{b}^{tag}N^{tag} + f_{b}^{untag}N^{untag}),  fit #it{p}_{T}^{rel} < %.0f GeV", fitMax), 1.2);
  const TString out = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/tagEffFromFits_allWPs_fit%g.pdf", repo, fitMax);
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
