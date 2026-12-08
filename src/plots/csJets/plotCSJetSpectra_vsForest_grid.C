// Emulated akCs4PF jets vs the forest's own akCs4PF jets on the SAME minimum-bias
// events, the four PbPb classes in one 1 x 4 row peripheral to central, spectra
// (log y) over the emulated / forest ratio (linear), panels sharing their
// borders, CMS style (AN figure for the combinatorial-jet section, 2026-11-05:
// shows that the emulation used on the mixed events reproduces the forest jets).
//
// Same inputs, histograms, binning and normalization as plotCSJetSpectra_vsForest.C
// (included): h_csJetPt_JEC vs h_inclRecoJetPt of the full same-event
// doForestCSJets scan of the fresh MinBias list, per event and per GeV. The ratio
// is drawn without error bars: same events and mostly the same jets, so either
// spectrum's statistical error would overstate it (see that macro's header).
//
// Usage, from src/plots/csJets/:
//   root -l -b -q plotCSJetSpectra_vsForest_grid.C
// Writes figures/csJets/csJetSpectra_vsForest_grid.pdf

#include "plotCSJetSpectra_vsForest.C"
#include "TLegend.h"

const char *gridIn  = "../../../rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_sameEventPFClustering_pseudoJetCandPtMin-0.0_caloConstituents_bkgMapOverride_2026-10-29_forestCS_ultraFineCentBins.root";
const char *gridPdf = "../../../figures/csJets/csJetSpectra_vsForest_grid.pdf";

void plotCSJetSpectra_vsForest_grid(const char *path = gridIn, const char *pdf = gridPdf)
{
  initPlotStyle();
  gSystem->mkdir("../../../figures/csJets/", kTRUE);
  TFile *f = TFile::Open(path);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", path); return; }

  const int nP = NCoarse, order[NCoarse] = {3, 2, 1, 0};   // 50-80, 30-50, 10-30, 0-10%
  const char *lab[NCoarse] = {"PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  const double xLo = 20., xHi = 150., yMin = 2e-7, yMax = 3., rLo = 0.96, rHi = 1.06;
  const double lm = 0.075, rm = 0.012, bm = 0.15, tm = 0.075, yBreak = 0.40;
  const double padW = (1. - lm - rm)/nP;
  const int lbl = 30, txt = 34;   // pixel sizes (font 43)

  TCanvas *c = new TCanvas("cCSgrid", "", 2000, 900);
  TH1D *legF = nullptr, *legE = nullptr;
  for(int ip = 0; ip < nP; ip++){
    const int ci = order[ip];
    const double nEvt = coarseEvents(f, ci);
    TH1D *e0 = coarseSum1(f, "h_csJetPt_JEC", ci, "emu");
    TH1D *f0 = coarseSum1(f, "h_inclRecoJetPt", ci, "for");
    if(nEvt <= 0 || !e0 || !f0){ printf("ERROR: class %s incomplete in %s\n", coarseLabel[ci], path); return; }
    TH1D *e  = rebinTo(e0, nEdges, edges, Form("gemu_%d", ci));
    TH1D *fo = rebinTo(f0, nEdges, edges, Form("gfor_%d", ci));
    e->Scale(1./nEvt, "width"); fo->Scale(1./nEvt, "width");
    TH1D *r = makeRatio(e, fo, Form("gratio_%d", ci));
    for(int b = 1; b <= r->GetNbinsX(); b++) r->SetBinError(b, 0.);
    printf("  %-7s N_evt %9.0f   emulated/forest:", coarseLabel[ci], nEvt);
    for(int b = 1; b <= r->GetNbinsX(); b++) printf(" %.3f", r->GetBinContent(b));
    printf("\n");

    for(int row = 0; row < 2; row++){
      c->cd();
      const double y1 = row == 0 ? yBreak : 0., y2 = row == 0 ? 1. : yBreak;
      const double x1 = ip == 0 ? 0. : lm + ip*padW, x2 = ip == nP-1 ? 1. : lm + (ip+1)*padW;
      TPad *p = new TPad(Form("gpad_%d_%d", ip, row), "", x1, y1, x2, y2); p->Draw(); p->cd();
      p->SetLeftMargin(ip == 0 ? lm/(x2 - x1) : 0.); p->SetRightMargin(ip == nP-1 ? rm/(x2 - x1) : 0.);
      p->SetTopMargin(row == 0 ? tm/(y2 - y1) : 0.); p->SetBottomMargin(row == 1 ? bm/(y2 - y1) : 0.);
      p->SetTicks(1, 1); p->SetLogy(row == 0);
      TH1F *fr = row == 0 ? p->DrawFrame(xLo, yMin, xHi, yMax) : p->DrawFrame(xLo, rLo, xHi, rHi);
      for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(lbl); ax->SetTitle(""); ax->SetTickLength(0.03); }
      fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetLabelOffset(0.03);
      if(row == 0) fr->GetXaxis()->SetLabelSize(0);
      if(ip > 0){ fr->GetYaxis()->SetLabelSize(0); fr->GetXaxis()->ChangeLabel(1, -1, 0.); }
      if(row == 1 && ip < nP-1) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);
      if(row == 1){ fr->GetYaxis()->SetNdivisions(505); if(ip == 0) fr->GetYaxis()->ChangeLabel(-1, -1, 0.); }

      if(row == 0){
        TH1D *hf = (TH1D*) fo->Clone(Form("gdf_%d", ip)), *he = (TH1D*) e->Clone(Form("gde_%d", ip));
        styleH(hf, hexData, markFilledCircle, 2.0); hf->SetLineWidth(3);
        styleH(he, okabeHex[5], markOpenSquare, 2.4); he->SetLineWidth(3);
        hf->Draw("E1 X0 same"); he->Draw("E1 X0 same");
        if(ip == 0){ legF = hf; legE = he; }
        TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(txt); t.SetTextAlign(33);
        t.DrawLatex(ip == nP-1 ? 0.95*(1. - p->GetRightMargin()) : 0.95, 1. - p->GetTopMargin() - 0.04, lab[ci]);
        if(ip == 0){
          const double fL = p->GetLeftMargin(), fW = 1. - fL - p->GetRightMargin(), fT = 1. - p->GetTopMargin();
          TLegend *lg = new TLegend(fL + 0.18*fW, fT - 0.40, fL + 0.99*fW, fT - 0.14);
          lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(lbl);
          lg->AddEntry(hf, "Forest akCs4PF", "pe"); lg->AddEntry(he, "Emulated akCs4PF", "pe"); lg->Draw();
        }
        if(ip == 1){
          TLatex n; n.SetNDC(); n.SetTextFont(43); n.SetTextSize(lbl); n.SetTextAlign(33);
          n.DrawLatex(0.95, 1. - p->GetTopMargin() - 0.16, "Minimum bias,");
          n.DrawLatex(0.95, 1. - p->GetTopMargin() - 0.24, "same events");
        }
      } else {
        TLine *one = new TLine(xLo, 1., xHi, 1.); one->SetLineStyle(2); one->SetLineWidth(2); one->SetLineColor(kGray+2); one->Draw();
        TH1D *hr = (TH1D*) r->Clone(Form("gdr_%d", ip));
        styleH(hr, okabeHex[5], markOpenSquare, 2.4); hr->SetLineWidth(3);
        hr->Draw("P X0 same");
      }
      p->RedrawAxis();
    }
  }
  (void) legF; (void) legE;
  c->cd();
  TLatex tl; tl.SetNDC(); tl.SetTextFont(43); tl.SetTextSize(txt+2);
  tl.SetTextAlign(21); tl.DrawLatex(lm + (1. - lm - rm)/2., 0.025, "#it{p}_{T}^{jet} (GeV)");
  tl.SetTextAngle(90);
  tl.DrawLatex(0.022, yBreak + (1. - tm - yBreak)/2., "(1/#it{N}_{evt}) d#it{N}_{jet}/d#it{p}_{T}^{jet} (GeV^{-1})");
  tl.DrawLatex(0.022, bm + (yBreak - bm)/2., "Emulated / forest");
  tl.SetTextAngle(0); tl.SetTextAlign(11); tl.SetTextFont(63); tl.DrawLatex(lm, 1. - tm + 0.018, "CMS");
  tl.SetTextFont(53); tl.DrawLatex(lm + 0.045, 1. - tm + 0.018, "Internal");
  tl.SetTextFont(43); tl.SetTextSize(lbl); tl.SetTextAlign(31);
  tl.DrawLatex(1. - rm, 1. - tm + 0.018, "PbPb #sqrt{#it{s}_{NN}} = 5.02 TeV   anti-#it{k}_{T} #it{R} = 0.4 CS PF jets, |#it{#eta}^{jet}| < 1.6");
  savePdfTight(c, pdf);
}
