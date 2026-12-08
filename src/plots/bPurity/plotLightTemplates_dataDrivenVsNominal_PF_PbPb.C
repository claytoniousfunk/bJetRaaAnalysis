// PbPb PF light templates: the data-driven one (every charged track of the jets in
// MinBias data, reweighted in track pT to the 0-80% P+H light-muon pT;
// studyDataDrivenLightAllTrk_PF_PbPb.C, included, so it is exactly the fitted one)
// against the nominal light template (pp PYTHIA light smeared by the class's fitted
// axis sigma, kLightSmearedPP), with the nominal b template (flavor creation + g->bb at
// the nominal share) for reference, and the P+H light-jet muon ptRel of the class (reco
// level, no extra smearing: the object the light template stands in for; 2026-10-21, user
// asked for it despite its statistics). 2026-10-21, user. Copy of the drawing in
// plotDataDrivenLightAllTrk_PF_PbPb.C rearranged: one page per jet-pT window, classes
// peripheral to central across, so each template's centrality evolution reads along a row.
// All templates in the fit binning (range05), unit area over 0-5 GeV, per GeV; the
// dotted line marks the nominal fit edge (fitEdgeFixed). Bottom: ratio to the P+H light
// muons, data-driven (points) and nominal (line), errors including the P+H statistics.
// Output: figures/bPurity/PFJets_PbPb/dataDrivenLight/lightTemplates_dataDrivenVsNominal_PbPb.pdf
//         (pages 80-100, 100-120, 120-150, 150-200, 200-300 GeV)
// Argument: PF fit bin width (nominal 0.5 GeV; 0.1 = the scan binning, _bin0p1 in the name).
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotLightTemplates_dataDrivenVsNominal_PF_PbPb.C(0.1)'
#include "studyDataDrivenLightAllTrk_PF_PbPb.C"

void plotLightTemplates_dataDrivenVsNominal_PF_PbPb(double fitBin = 0.5){
  setJetCollection("PFJets"); RooMsgService::instance().setGlobalKillBelow(RooFit::FATAL); initPlotStyle(); gStyle->SetEndErrorSize(0);
  setFitBinPF(fitBin);   // PF fit binning (nominal 0.5 GeV; 0.1 = the scan binning)
  TFile *fT = TFile::Open(trkFile), *fL = TFile::Open(phLightFile); PHFiles ph;
  if(!fT || !fL || !openPH(ph)){ printf("ERROR: inputs\n"); return; }
  gSystem->mkdir(outDir, kTRUE);
  TH3 *mL = nullptr;   // the study's default target: P+H light muons, 0-80%
  for(const char *fl : {"u", "d", "s", "g"}){ TH3 *h = sumSlices(fL, Form("h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn_%sJets", fl), 1, 16); if(!h){ printf("ERROR: light-muon 3D missing\n"); return; } if(!mL) mL = h; else { mL->Add(h); delete h; } }
  TH3 *tAll[NCls], *mCls[NCls];
  for(int c = 0; c < nCls; c++){ tAll[c] = sumSlices(fT, "h_jetTrkPtRel_trkPt_recoJetPt", clsSlice[c][0], clsSlice[c][1]); if(!tAll[c]){ printf("ERROR: %s all-track 3D missing\n", clsName[c]); return; }
    mCls[c] = nullptr;   // P+H light-jet muons of the class, for the comparison
    for(const char *fl : {"u", "d", "s", "g"}){ TH3 *h = sumSlices(fL, Form("h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn_%sJets", fl), clsSlice[c][0], clsSlice[c][1]); if(!mCls[c]) mCls[c] = h; else { mCls[c]->Add(h); delete h; } } }
  const int order[NCls] = {3, 2, 1, 0};   // peripheral to central: 50-80, 30-50, 10-30, 0-10%
  const double fitEdge = lightTailEdge(Tpl());
  const TString pdf = Form("%s/lightTemplates_dataDrivenVsNominal_PbPb%s.pdf", outDir, fitBinTag().Data());
  const double x0 = 0.06, split = 0.34, yTop = 0.90, wP = (1. - x0 - 0.01)/nCls;
  TCanvas *cv = new TCanvas("cvLT", "", 1600, 640);
  printf("window  class   tracks   <ptRel>_0-3: data-driven  nominal light  P+H light mu (Neff)  nominal b\n");
  for(int k = 0; k < nWin; k++){
    const double lo = win[k][0], hi = win[k][1];
    cv->Clear();
    TH1D *keepD = nullptr, *keepN = nullptr, *keepB = nullptr, *keepM = nullptr;
    for(int col = 0; col < nCls; col++){
      const int c = order[col];
      TH2D *T = proj2(tAll[c], lo, hi), *M = proj2(mL, lo, hi);
      TH1D *tg = M->ProjectionY(Form("tg%d", uid++)), *R = reweighted(T, tg);
      Tpl t = buildTemplatesPbPb(ph, c, lo, hi);
      TH1D *hD = range05(R, Form("hD%d", uid++)), *hN = (TH1D*) t.l->Clone(Form("hN%d", uid++)), *hB = bWithGS(t, TMath::Min(1., t.fGSnat + bGSShiftNominal()));
      hN->SetDirectory(nullptr); hB->SetDirectory(nullptr);
      TH2D *Mc = proj2(mCls[c], lo, hi); TH1D *mx = Mc->ProjectionX(Form("mx%d", uid++)); TH1D *hM = range05(mx, Form("hM%d", uid++)); const double neM = neff(mx); delete mx; delete Mc;
      const double nTrk = T->Integral(1, T->GetNbinsX(), 1, T->GetNbinsY());
      printf("%3.0f-%-3.0f %-7s %6.0f   %.3f                     %.3f          %.3f (%5.0f)       %.3f\n", lo, hi, clsName[c], nTrk, mean3(hD), mean3(hN), mean3(hM), neM, mean3(hB));
      for(TH1D *h : {hD, hN, hB, hM}){ h->Scale(1./h->Integral()); h->Scale(1., "width"); }
      styleH(hD, hexCorrected, markFilledCircle, 1.3); hD->SetLineWidth(3);
      styleLine(hN, hexMC, 4); styleLine(hB, hexBkg2, 3); hB->SetLineStyle(2);
      styleH(hM, okabeHex[0], markOpenSquare, 1.3); hM->SetLineWidth(2);
      const double xl = x0 + col*wP - (col == 0 ? x0 : 0.), xh = x0 + (col+1)*wP;
      for(int pane = 0; pane < 2; pane++){
        cv->cd(); TPad *p = new TPad(Form("lt%d%d_%d", col, pane, uid++), "", xl, pane == 0 ? split : 0., xh, pane == 0 ? yTop : split);
        p->SetLeftMargin(col == 0 ? x0/(xh - xl) + 0.13 : 0.02); p->SetRightMargin(0.02);
        if(pane == 0){ p->SetTopMargin(0.03); p->SetBottomMargin(0.015); } else { p->SetTopMargin(0.02); p->SetBottomMargin(0.32); }
        p->Draw(); p->cd();
        if(pane == 0){
          TH1D *fr = (TH1D*) hN->Clone(Form("frLT%d", uid++)); fr->Reset(); fr->SetDirectory(nullptr);
          fr->SetMinimum(0.); fr->SetMaximum(1.25*TMath::Max(TMath::Max(hN->GetMaximum(), hM->GetMaximum()), TMath::Max(hD->GetMaximum(), hB->GetMaximum())));
          fr->GetYaxis()->SetTitle(col == 0 ? "(1/N) dN/dp_{T}^{rel} [GeV^{-1}]" : ""); fr->GetYaxis()->SetTitleSize(0.075); fr->GetYaxis()->SetTitleOffset(1.15);
          fr->GetYaxis()->SetLabelSize(col == 0 ? 0.065 : 0.); fr->GetXaxis()->SetLabelSize(0.); fr->Draw("axis");
          TLine *e = new TLine(fitEdge, 0., fitEdge, fr->GetMaximum()); e->SetLineStyle(3); e->SetLineColor(kGray+2); e->SetLineWidth(2); e->Draw();
          hB->Draw("same hist"); hN->Draw("same hist"); hM->Draw("same e1"); hD->Draw("same e1");
          TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.072); tx.SetTextAlign(33);
          tx.DrawLatex(0.95, 0.94, clsName[c]); tx.SetTextSize(0.058); tx.DrawLatex(0.95, 0.85, Form("%.0f tracks", nTrk)); tx.DrawLatex(0.95, 0.77, Form("P+H #mu N_{eff} %.0f", neM));
          if(col == 0){ keepD = hD; keepN = hN; keepB = hB; keepM = hM; }
        } else {
          TH1D *r = makeRatio(hD, hM, Form("rLT%d", uid++), RatioErr::kBoth), *rn = makeRatio(hN, hM, Form("rLN%d", uid++), RatioErr::kBoth);
          styleH(r, hexCorrected, markFilledCircle, 1.3); r->SetLineWidth(3); styleLine(rn, hexMC, 4);
          r->SetMinimum(0.); r->SetMaximum(3.); styleRatioAxes(r, "p_{T}^{rel} [GeV]", col == 0 ? "/ P+H light #mu" : "");
          r->GetYaxis()->SetTitleSize(0.075); r->GetYaxis()->SetTitleOffset(1.0); r->GetYaxis()->SetLabelSize(col == 0 ? 0.085 : 0.);
          r->Draw("e1"); unityLine(0, fitHi)->Draw(); rn->Draw("same hist"); r->Draw("same e1");
          TLine *e = new TLine(fitEdge, 0., fitEdge, 3.); e->SetLineStyle(3); e->SetLineColor(kGray+2); e->SetLineWidth(2); e->Draw();
        }
      }
      delete T; delete M; delete tg; delete R;
    }
    cv->cd();
    TLatex hd; hd.SetNDC(); hd.SetTextFont(42); hd.SetTextSize(0.034); hd.SetTextAlign(13);
    hd.DrawLatex(0.01, 0.99, Form("PbPb 5.02 TeV, PF jets, %.0f < p_{T}^{jet} < %.0f GeV", lo, hi));
    TLegend *lg = makeLegend(0.33, 0.905, 0.995, 0.995, 0.032); lg->SetNColumns(4);
    lg->AddEntry(keepD, "light, data-driven", "pe"); lg->AddEntry(keepN, "light, nominal", "l"); lg->AddEntry(keepM, "P+H light-jet #mu", "pe"); lg->AddEntry(keepB, "b, nominal", "l"); lg->Draw();
    cv->Print(pdf + (k == 0 ? "(" : (k == nWin - 1 ? ")" : "")), Form("Title:%.0f-%.0f GeV", lo, hi));
  }
  const TString tmp = pdf + ".crop.pdf";
  if(gSystem->Exec(Form("pdfcrop --margins 8 %s %s > /dev/null 2>&1", pdf.Data(), tmp.Data())) == 0) gSystem->Rename(tmp, pdf);
}
