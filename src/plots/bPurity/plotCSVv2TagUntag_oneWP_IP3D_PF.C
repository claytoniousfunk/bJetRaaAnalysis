// One CSVv2 working point with muon ln|IP3D| fits instead of ptRel (2026-10-27, user: "now lets see the same
// results but using the ip3d fits"). Same two figures as plotCSVv2TagUntag_oneWP_PF.C, the fits as
// plotCSVv2TagEffFromIP3DFits_pp_PF.C (included): b / c / light free with a light / c prior of relative width lcPrior
// (default 20%, the variant behind the IP3D b-fraction study), raw PYTHIA IP templates, chi2 scan.
//   tagUntagPurityIP3D_wp<cut>.pdf   b purity of the tagged (CSVv2 > wp) and untagged jets from their own IP3D fits,
//                                    data vs the PYTHIA truth b fraction of the templates
//   tagEffFromIP3DFits_wp<cut>.pdf   eps_b^tag = f_b^tag N^tag / (f_b^tag N^tag + f_b^untag N^untag), data vs the
//                                    PYTHIA eps_b, data / MC below; the ptRel-fit result of plotCSVv2TagUntag_oneWP_PF.C
//                                    drawn for comparison (black circles); every point solid (2026-10-29, user)
// Columns pp, PbPb 50-80 / 30-50 / 10-30 / 0-10%, 60-300 GeV.
// PbPb: the 2026-10-27 SingleMuon scan (doMuonIP3DMaps), ultraFine slices summed into the class, fitted with the pp
// PYTHIA templates: there is NO PYTHIA+HYDJET IP3D scan yet. So the PbPb CSVv2 split of the templates (and the MC
// eps_b line) is pp PYTHIA's, not P+H's, and the PbPb vertex / IP resolution is not modelled. Provisional.
// A cell is OPEN when either fit has chi2 / ndf > 2.5 or the untagged purity is at a limit. The raw templates are
// narrower than the data (studyMuonIP3DFit_pp_PF.C: ~8 um), so many untagged fits in pp exceed 2.5.
// Output rootFiles/bPurityResults/csvV2TagUntagIP3D_PF_wp<cut>_lcPrior<pc>.root, figures in
// figures/bPurity/PFJets_PbPb/csvV2/.
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotCSVv2TagUntag_oneWP_IP3D_PF.C(0.54, 0.2)'
#include "plotCSVv2TagEffFromIP3DFits_pp_PF.C"
#include "TGraphErrors.h"

namespace tuip {
const char *dataPbPbIP = "rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-27_ultraFineCentBins.root";
const int NCOL = 5; const char *colName[NCOL] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"}, *colTag[NCOL] = {"pp", "C4", "C3", "C2", "C1"};
const int slc[NCOL][2] = {{0, 0}, {11, 16}, {7, 10}, {3, 6}, {1, 2}};
}

void plotCSVv2TagUntag_oneWP_IP3D_PF(double wp = 0.54, double lcPrior = 0.2){
  using namespace ipeff; using namespace tuip;
  initPlotStyle();
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName)), *fPb = TFile::Open(Form("%s/%s", repo, dataPbPbIP));
  if(!fD || !fM || !fPb){ printf("ERROR: inputs\n"); return; }
  const TString wpTag = TString::Format("wp%s", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data());
  const TString sfx = lcPrior > 0. ? TString::Format("_lcPrior%.0f", 100.*lcPrior) : TString("");
  TFile *fPt = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagUntag_PF_%s_fit5.root", repo, wpTag.Data()));
  if(!fPt) printf("NOTE: no ptRel result for %s; run plotCSVv2TagUntag_oneWP_PF.C(%.2f, 5.0) for the comparison\n", wpTag.Data(), wp);
  const double cMin = -11., cMax = 1.001;
  double ed[NW + 1]; for(int w = 0; w < NW; w++) ed[w] = wLo[w]; ed[NW] = wHi[NW - 1];

  TH1D *hP[NCOL][2], *hPM[NCOL][2], *hE[NCOL], *hEM[NCOL], *hA[NCOL];   // hA = purity of ALL muon-tagged jets
  bool badP[NCOL][2][NW] = {}, badE[NCOL][NW] = {};
  auto poor = [](const Fit &r){ return !r.ok || (r.ndf > 0 && r.chi2/r.ndf > 2.5); };
  auto atLim = [](const Fit &r){ return r.pur < 0.005 || r.pur > 0.995; };
  // MC templates do not depend on the column: build once per window
  TH1D *tT[NW][NF], *tU[NW][NF];
  for(int w = 0; w < NW; w++) for(int F = 0; F < NF; F++){
    tT[w][F] = windowCSV(fM, mcNames(hIP, F), wLo[w], wHi[w], wp, cMax, Form("tuT%d_%d", w, F));
    tU[w][F] = windowCSV(fM, mcNames(hIP, F), wLo[w], wHi[w], cMin, wp, Form("tuU%d_%d", w, F));
    if(!tT[w][F] || !tU[w][F]) return;
  }
  printf("\n==== CSVv2 %.2f, ln|IP3D| fits (b / c / light, light/c prior %.0f%%):  f_tag (MC) chi2/ndf | f_untag (MC) chi2/ndf | eps_b data | MC | data/MC\n", wp, 100.*lcPrior);
  for(int col = 0; col < NCOL; col++) hA[col] = nullptr;
  for(int col = 0; col < NCOL; col++){
    for(int k = 0; k < 2; k++){
      hP[col][k] = new TH1D(Form("h_purIP_%d_%d", col, k), "", NW, ed); hPM[col][k] = new TH1D(Form("h_purIPMC_%d_%d", col, k), "", NW, ed);
      hP[col][k]->SetDirectory(nullptr); hPM[col][k]->SetDirectory(nullptr);
    }
    hE[col] = new TH1D(Form("h_effIP_%d", col), "", NW, ed); hEM[col] = new TH1D(Form("h_effIPMC_%d", col), "", NW, ed);
    hE[col]->SetDirectory(nullptr); hEM[col]->SetDirectory(nullptr);
    std::vector<TString> dn; if(col == 0) dn.push_back(hIP); else for(int i = slc[col][0]; i <= slc[col][1]; i++) dn.push_back(Form("%s_C%d", hIP, i));
    TFile *fData = col == 0 ? fD : fPb;
    printf("  %s\n", colName[col]);
    for(int w = 0; w < NW; w++){
      TH1D *dT = windowCSV(fData, dn, wLo[w], wHi[w], wp, cMax, Form("duT%d_%d", col, w)), *dU = windowCSV(fData, dn, wLo[w], wHi[w], cMin, wp, Form("duU%d_%d", col, w));
      if(!dT || !dU) return;
      Fit rT = chi2Fit3(dT, tT[w][0], tT[w][1], tT[w][2], Form("uT%d_%d", col, w), -1., lcPrior);
      Fit rU = chi2Fit3(dU, tU[w][0], tU[w][1], tU[w][2], Form("uU%d_%d", col, w), -1., lcPrior);
      const double sT = tT[w][0]->Integral() + tT[w][1]->Integral() + tT[w][2]->Integral(), sU = tU[w][0]->Integral() + tU[w][1]->Integral() + tU[w][2]->Integral();
      const double mcT = sT > 0. ? tT[w][0]->Integral()/sT : 0., mcU = sU > 0. ? tU[w][0]->Integral()/sU : 0.;
      const double NT = dT->Integral(), NU = dU->Integral(), A = rT.pur*NT, B = rU.pur*NU;
      const double dA2 = pow(rT.epur*NT, 2) + rT.pur*rT.pur*NT, dB2 = pow(rU.epur*NU, 2) + rU.pur*rU.pur*NU;
      const double e = A + B > 0. ? A/(A + B) : 0., ee = A + B > 0. ? sqrt(B*B*dA2 + A*A*dB2)/pow(A + B, 2) : 0.;
      const double bT = tT[w][0]->Integral(), bU = tU[w][0]->Integral(), eM = bT + bU > 0. ? bT/(bT + bU) : 0.;
      hP[col][0]->SetBinContent(w + 1, rT.pur); hP[col][0]->SetBinError(w + 1, rT.epur); hPM[col][0]->SetBinContent(w + 1, mcT);
      hP[col][1]->SetBinContent(w + 1, rU.pur); hP[col][1]->SetBinError(w + 1, rU.epur); hPM[col][1]->SetBinContent(w + 1, mcU);
      hE[col]->SetBinContent(w + 1, e); hE[col]->SetBinError(w + 1, ee); hEM[col]->SetBinContent(w + 1, eM);
      // all muon-tagged jets: (f_b^tag N^tag + f_b^untag N^untag) / N, the fit errors combined
      if(!hA[col]){ hA[col] = (TH1D*) hE[col]->Clone(Form("hA_%d", col)); hA[col]->SetDirectory(nullptr); hA[col]->Reset(); }
      hA[col]->SetBinContent(w + 1, (A + B)/(NT + NU)); hA[col]->SetBinError(w + 1, sqrt(pow(rT.epur*NT, 2) + pow(rU.epur*NU, 2))/(NT + NU));
      badP[col][0][w] = poor(rT) || atLim(rT); badP[col][1][w] = poor(rU) || atLim(rU);
      badE[col][w] = poor(rT) || poor(rU) || atLim(rU);
      printf("    %3.0f-%3.0f  %.3f+-%.3f (%.3f) %4.0f/%d | %.3f+-%.3f (%.3f) %4.0f/%d | %.3f +- %.3f | %.3f | %.2f%s\n", wLo[w], wHi[w],
             rT.pur, rT.epur, mcT, rT.chi2, rT.ndf, rU.pur, rU.epur, mcU, rU.chi2, rU.ndf, e, ee, eM, eM > 0. ? e/eM : 0., badE[col][w] ? "  (OPEN)" : "");
      for(int F = 0; F < NF; F++){ delete rT.pred[F]; delete rU.pred[F]; }
      delete dT; delete dU;
    }
  }
  {
    TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2TagUntagIP3D_PF_%s%s.root", repo, wpTag.Data(), sfx.Data()), "RECREATE");
    for(int col = 0; col < NCOL; col++){
      hP[col][0]->Write(Form("h_purTag_data_%s", colTag[col])); hP[col][1]->Write(Form("h_purUntag_data_%s", colTag[col]));
      hPM[col][0]->Write(Form("h_purTag_MC_%s", colTag[col])); hPM[col][1]->Write(Form("h_purUntag_MC_%s", colTag[col]));
      hA[col]->Write(Form("h_purAll_data_%s", colTag[col])); hE[col]->Write(Form("h_effB_data_%s", colTag[col])); hEM[col]->Write(Form("h_effB_MC_%s", colTag[col]));
      // fit-quality flags (1 = open): efficiency, tagged purity, untagged purity
      { TH1D *f[3]; const char *fn[3] = {"h_badE", "h_badPTag", "h_badPUntag"};
        for(int q = 0; q < 3; q++){ f[q] = (TH1D*) hE[col]->Clone(Form("%s_%s", fn[q], colTag[col])); f[q]->Reset(); }
        for(int w = 0; w < NW; w++){ f[0]->SetBinContent(w + 1, badE[col][w]); f[1]->SetBinContent(w + 1, badP[col][0][w]); f[2]->SetBinContent(w + 1, badP[col][1][w]); }
        for(int q = 0; q < 3; q++) f[q]->Write(); }
    }
    fo->Close();
  }
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/", repo);
  auto drawData = [&](TH1D *h, const bool *bad, const char *hex, int mk, int mkOpen, TH1D *ref, double sz){
    TGraphErrors *gf = new TGraphErrors(), *go = new TGraphErrors();
    for(int w = 0; w < h->GetNbinsX(); w++){
      const double x = h->GetBinCenter(w + 1); if(x < ed[0] || x > ed[NW]) continue;
      double v = h->GetBinContent(w + 1), ev = h->GetBinError(w + 1);
      if(ref){ const double m = ref->GetBinContent(ref->FindBin(x)); if(m <= 0.) continue; v /= m; ev /= m; }
      TGraphErrors *gg = (bad && bad[w]) ? go : gf; gg->SetPoint(gg->GetN(), x, v); gg->SetPointError(gg->GetN() - 1, 0., ev);
    }
    const int c = TColor::GetColor(hex);
    for(auto *gg : {gf, go}){ gg->SetMarkerColor(c); gg->SetLineColor(c); gg->SetMarkerSize(sz); gg->SetLineWidth(3); }
    gf->SetMarkerStyle(mk); go->SetMarkerStyle(mkOpen);
    if(gf->GetN()) gf->Draw("PZ SAME"); if(go->GetN()) go->Draw("PZ SAME");
  };
  const char *note = "PbPb: pp PYTHIA templates (no PYTHIA+HYDJET IP3D scan yet)";

  // ---- figure 1: tagged / untagged purity
  {
    TCanvas *cv = new TCanvas("cvPurIP", "", 2400, 800);
    const double lm = 0.06, rm = 0.01, bm = 0.27, tm = 0.11;
    GridPads g = makeGridPads(cv, NCOL, 1, lm, rm, bm, tm);
    const char *hexK[2] = {okabeHex[1], okabeHex[5]}; const int mkK[2] = {markFilledCircle, markFilledSquare}, opK[2] = {24, 25};
    for(int col = 0; col < NCOL; col++){
      g.at(col, 0)->cd();
      TH1F *fr = gPad->DrawFrame(ed[0], 0., ed[NW], 1.35); g.styleFrame(fr, col, 0, 0.05);
      fr->GetYaxis()->SetLabelSize(col == 0 ? 0.06 : 0.); fr->GetXaxis()->SetLabelSize(0.06);
      for(int k = 0; k < 2; k++){
        TH1D *m = hPM[col][k]; styleLine(m, hexK[k], 4); m->SetLineStyle(2); m->Draw("HIST SAME");
        drawData(hP[col][k], badP[col][k], hexK[k], mkK[k], opK[k], nullptr, 2.4);
      }
      gPad->RedrawAxis(); g.text(col, 0, 0.08, colName[col], 0.065, 62);
    }
    cv->cd();
    TLegend *lg = makeLegend(0.06, 0.005, 0.99, 0.09, 0.034); lg->SetNColumns(3);
    for(int k = 0; k < 2; k++){
      TH1D *kd = new TH1D(Form("ikd%d", k), "", 1, 0, 1), *km = new TH1D(Form("ikm%d", k), "", 1, 0, 1);
      styleH(kd, hexK[k], mkK[k], 2.2); kd->SetLineWidth(3); styleLine(km, hexK[k], 4); km->SetLineStyle(2);
      lg->AddEntry(kd, k == 0 ? Form("data, tagged (CSVv2 > %.2f)", wp) : Form("data, untagged (CSVv2 < %.2f)", wp), "pe");
      lg->AddEntry(km, k == 0 ? "PYTHIA truth, tagged" : "PYTHIA truth, untagged", "l");
      if(k == 0){ TH1D *ko = new TH1D("iko", "", 1, 0, 1); styleH(ko, hexData, 24, 2.2); ko->SetLineWidth(3); lg->AddEntry(ko, "open: #chi^{2}/ndf > 2.5 or at a limit", "pe"); }
      else { TH1D *kn = new TH1D("ikn", "", 1, 0, 1); kn->SetLineColor(0); lg->AddEntry(kn, note, ""); }
    }
    lg->Draw();
    TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.05);
    a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.14, "#it{p}_{T}^{jet} (GeV)");
    a.SetTextAngle(90); a.SetTextAlign(33); a.DrawLatex(0.012, 1. - tm, "b purity");
    g.cmsLabel(cv, "Internal", Form("5.02 TeV,  separate muon ln|IP_{3D}| fits (b / c / light, light/c #pm %.0f%%) to the tagged and untagged jets", 100.*lcPrior), 1.2);
    savePdfTight(cv, outDir + Form("tagUntagPurityIP3D_%s%s.pdf", wpTag.Data(), sfx.Data()));
  }
  // ---- figure 2: inferred b-tag efficiency, IP3D (filled) and ptRel (open, grey), data / MC below
  {
    TCanvas *cv = new TCanvas("cvEffIP", "", 2400, 1150);
    const double lm = 0.06, rm = 0.01, bm = 0.21, tm = 0.08;
    GridPads g = makeGridPads(cv, NCOL, 2, lm, rm, bm, tm);
    const double inner = 1. - bm - tm, yS = bm + 0.38*inner;
    const char *hexW = okabeHex[5], *hexPt = okabeHex[0];
    for(int col = 0; col < NCOL; col++){
      TH1 *ptD = fPt ? (TH1*) fPt->Get(Form("h_effB_data_%s", colTag[col])) : nullptr, *ptM = fPt ? (TH1*) fPt->Get(Form("h_effB_MC_%s", colTag[col])) : nullptr;
      TPad *pt = g.at(col, 0), *pb = g.at(col, 1);
      const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
      pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
      pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
      pt->cd();
      TH1F *fr = gPad->DrawFrame(ed[0], 0., ed[NW], 1.15); g.styleFrame(fr, col, 0, 0.05);
      fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(col == 0 ? 0.06 : 0.); fr->GetYaxis()->ChangeLabel(1, -1, 0.);
      styleLine(hEM[col], hexW, 4); hEM[col]->Draw("HIST SAME");
      if(ptD) drawData((TH1D*) ptD, nullptr, hexPt, markFilledCircle, markFilledCircle, nullptr, 2.0);
      drawData(hE[col], badE[col], hexW, markFilledSquare, markFilledSquare, nullptr, 2.4);
      gPad->RedrawAxis(); g.text(col, 0, 0.09, colName[col], 0.070, 62);
      pb->cd();
      TH1F *fr2 = gPad->DrawFrame(ed[0], 0., ed[NW], 1.5); g.styleFrame(fr2, col, 1, 0.05);
      fr2->GetYaxis()->SetLabelSize(col == 0 ? 0.075 : 0.); fr2->GetXaxis()->SetLabelSize(0.075); fr2->GetYaxis()->SetNdivisions(503); fr2->GetYaxis()->ChangeLabel(-1, -1, -1);
      TLine *u = new TLine(ed[0], 1., ed[NW], 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
      if(ptD && ptM) drawData((TH1D*) ptD, nullptr, hexPt, markFilledCircle, markFilledCircle, (TH1D*) ptM, 2.0);
      drawData(hE[col], badE[col], hexW, markFilledSquare, markFilledSquare, hEM[col], 2.4);
      gPad->RedrawAxis();
    }
    cv->cd();
    TLegend *lg = makeLegend(0.06, 0.0, 0.92, 0.10, 0.026); lg->SetNColumns(2);
    { TH1D *k1 = new TH1D("itk1", "", 1, 0, 1), *k2 = new TH1D("itk2", "", 1, 0, 1), *k3 = new TH1D("itk3", "", 1, 0, 1), *k4 = new TH1D("itk4", "", 1, 0, 1), *k5 = new TH1D("itk5", "", 1, 0, 1);
      styleH(k1, hexW, markFilledSquare, 2.2); k1->SetLineWidth(3); styleLine(k2, hexW, 4); delete k3;
      styleH(k4, hexPt, markFilledCircle, 2.0); k4->SetLineWidth(3); k5->SetLineColor(0);
      lg->AddEntry(k1, "data, ln|IP_{3D}| fits", "pe"); lg->AddEntry(k2, "MC (PYTHIA templates)", "l"); lg->AddEntry(k4, "data, #it{p}_{T}^{rel} fits (vs its own MC below)", "pe"); lg->AddEntry(k5, note, ""); }
    lg->Draw();
    TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.034);
    a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.115, "#it{p}_{T}^{jet} (GeV)");
    a.SetTextAngle(90); a.DrawLatex(0.016, 1. - tm, "b-tag efficiency #varepsilon_{b}^{tag}"); a.DrawLatex(0.016, yS - 0.005, "data / MC");
    g.cmsLabel(cv, "Internal", Form("5.02 TeV,  CSVv2 > %.2f,  #varepsilon_{b}^{tag} = f_{b}^{tag}N^{tag} / (f_{b}^{tag}N^{tag} + f_{b}^{untag}N^{untag})", wp), 1.2);
    savePdfTight(cv, outDir + Form("tagEffFromIP3DFits_%s%s.pdf", wpTag.Data(), sfx.Data()));
  }
}
