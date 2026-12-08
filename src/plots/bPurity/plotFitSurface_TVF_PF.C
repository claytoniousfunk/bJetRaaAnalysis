// The NOMINAL b-purity fit drawn (2026-11-30, user: the TVirtualFitter chi2 surface fit is nominal, update the AN):
// for one system and jet-pT window the fitted 25 x 25 surface of all muon-tagged jets (CSVv2 in 0.04 bins x muon ptRel
// in 0.2 GeV bins, 0-5 GeV) shown as its two PROJECTIONS, muon ptRel summed over CSVv2 (left) and CSVv2 summed over
// ptRel (right), data against the fitted b, c and light components (stacked), data / fit below.
// Copy of plotFit2D_HF_PF.C (4-category HistFactory drawing) for the surface fit: windows built by csys2d::build as
// in systematics_simpleSurface_PF.C, data in cells without simulated jets dropped as psimple does, fit = tvf::fit
// (tvfChi2Fit.h, sigma^2 = data + MC variance, N and f_b free), the call psimple makes with BJET_SS_ENGINE=tvf, so the
// purity printed is the chain's nominal. Drawn model: N_fit x [f_b B_kj / B + (1 - f_b) (C_kj + L_kj) / (C + L)].
// PbPb data are the fake-subtracted data the fit sees. The label gives the purity (b / all muon-tagged jets) and the
// fit's chi2 / ndf.
// Outputs: figures/bPurity/PFJets_PbPb/csvV2/fitSurfaceTVF<_7bins>/fitSurface_<sys>_<lo>to<hi>.pdf, every system and window
// Usage, from src/plots/bPurity/:  root -l -b -q -e '#define BJET_PT_7BINS 1' plotFitSurface_TVF_PF.C
#include "../../systematics/systematics_simpleSurface_PF.C"
#include "THStack.h"

void plotFitSurface_TVF_PF(){
  using namespace ssurf;
  setvbuf(stdout, nullptr, _IOLBF, 0);
  setUniform(); nFit = nPR; gsMult = 1.175;
  setJetCollection("PFJets"); initPlotStyle();
  fDpp = TFile::Open(Form("%s/%s", repo, dataName)); fMpp = TFile::Open(Form("%s/%s", repo, mcName)); fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDpp || !fMpp || !fDAA || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/fitSurfaceTVF%s/", repo, ptBinTag()); gSystem->mkdir(outDir, true);
  const char *longName[NSY] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  const int colF[NF] = {kRed - 4, kGreen + 2, kBlue - 4};   // b, c, light, as the other fit figures
  for(int ix = 0; ix < NSY; ix++){
    const int sy = order[ix];
    printf("\n==== %s\n  window    f_b(fit)        purity    chi2 / ndf\n", syName[sy]);
    for(int w = 0; w < NW; w++){
      static Win X; if(!build(sy, w, X)) return;
      static Win Y; Y = X; double sd = 0.;
      for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ sd += Y.d[k][j]; if(Y.t[0].n[k][j] + Y.t[1].n[k][j] + Y.t[2].n[k][j] <= 0.) Y.d[k][j] = 0.; }
      const double kAll = X.nData > 0. ? sd/X.nData : 1.;
      const tvf::R r = tvf::fit(Y, true);
      const double N = TVirtualFitter::GetFitter()->GetParameter(0), fb = r.pur;
      printf("  %3.0f-%3.0f   %.3f +- %.3f   %.3f    %6.1f / %d\n", wLo[w], wHi[w], fb, r.epur, fb*kAll, r.chi2, r.ndf);
      const double tB = Y.t[0].tot, tN = Y.t[1].tot + Y.t[2].tot;
      // the two projections: a = 0 ptRel (nPR bins), a = 1 CSVv2 (K bins)
      TCanvas *cv = new TCanvas(Form("cv%d_%d", sy, w), "", 1500, 900);
      GridPads g = makeGridPads(cv, 2, 2, 0.08, 0.02, 0.12, 0.09);
      const double ratioH = 0.30, inner = 1. - 0.12 - 0.09, yS = 0.12 + ratioH*inner;
      for(int a = 0; a < 2; a++){
        TPad *pt = g.at(a, 0), *pb = g.at(a, 1);
        const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
        pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(0.09/(1. - yS)); pt->SetBottomMargin(0.);
        pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(0.12/yS); pb->SetTopMargin(0.);
        if(a == 1){ pt->SetLeftMargin(0.13); pb->SetLeftMargin(0.13); }   // own y axis: the two projections have different scales
        const int nb = a == 0 ? nPR : K; const double xHi = a == 0 ? nPR*ptRelBW : 1.;
        TH1D *hd = new TH1D(Form("d%d_%d_%d", sy, w, a), "", nb, 0., xHi), *ht = (TH1D*) hd->Clone(Form("t%d_%d_%d", sy, w, a)), *hc[NF];
        hd->SetDirectory(nullptr); ht->SetDirectory(nullptr);
        for(int F = 0; F < NF; F++){ hc[F] = (TH1D*) hd->Clone(Form("c%d_%d_%d_%d", sy, w, a, F)); hc[F]->SetDirectory(nullptr); }
        for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){
          const int b = (a == 0 ? j : k) + 1;
          hd->AddBinContent(b, Y.d[k][j]);
          hc[0]->AddBinContent(b, N*fb*Y.t[0].n[k][j]/tB);
          for(int F = 1; F < NF; F++) hc[F]->AddBinContent(b, N*(1. - fb)*Y.t[F].n[k][j]/tN);
        }
        double ymax = 0.;
        for(int b = 1; b <= nb; b++){
          hd->SetBinError(b, sqrt(TMath::Max(hd->GetBinContent(b), 0.)));
          double mu = 0.; for(int F = 0; F < NF; F++) mu += hc[F]->GetBinContent(b);
          ht->SetBinContent(b, mu); ymax = TMath::Max(ymax, TMath::Max(hd->GetBinContent(b) + hd->GetBinError(b), mu));
        }
        pt->cd();
        TH1F *fr = gPad->DrawFrame(0., 0., xHi, 1.45*ymax); g.styleFrame(fr, a, 0, 0.05); fr->GetXaxis()->SetLabelSize(0.);
        fr->GetYaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetMaxDigits(3);
        THStack *st = new THStack(Form("st%d_%d_%d", sy, w, a), "");
        for(int F = NF - 1; F >= 0; F--){ hc[F]->SetFillColor(colF[F]); hc[F]->SetLineColor(colF[F]); st->Add(hc[F]); }
        st->Draw("HIST SAME");
        styleH(hd, hexData, markFilledCircle, 1.4); hd->SetLineWidth(3); hd->Draw("E1 X0 SAME");
        gPad->RedrawAxis();
        { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.05); t.SetTextAlign(13);
          t.DrawLatex(gPad->GetLeftMargin() + 0.03, 1. - gPad->GetTopMargin() - 0.04, a == 0 ? "summed over CSVv2" : "summed over #it{p}_{T}^{rel} (0-5 GeV)"); }
        if(a == 0){
          TLegend *lg = makeLegend(0.62, 0.40, 0.97, 0.74, 0.052);
          lg->AddEntry(hd, "data", "pe"); for(int F = 0; F < NF; F++) lg->AddEntry(hc[F], Form("%s jets", flLabel[F]), "f"); lg->Draw();
        } else {
          TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.056); t.SetTextAlign(13);
          t.DrawLatex(0.36, 0.66, Form("b purity %.3f #pm %.3f", fb*kAll, r.epur*kAll));
          t.DrawLatex(0.36, 0.58, Form("#chi^{2} / ndf = %.0f / %d", r.chi2, r.ndf));
        }
        pb->cd();
        TH1F *fr2 = gPad->DrawFrame(0., 0., xHi, 2.); g.styleFrame(fr2, a, 1, 0.11); fr2->GetYaxis()->SetNdivisions(504);
        fr2->GetXaxis()->SetLabelSize(0.11); fr2->GetYaxis()->SetLabelSize(0.11); fr->GetYaxis()->SetLabelSize(0.05); fr2->GetXaxis()->SetTickLength(0.07);
        TLine *u = new TLine(0., 1., xHi, 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
        TH1D *rr = (TH1D*) hd->Clone(Form("r%d_%d_%d", sy, w, a)); rr->Divide(ht);
        for(int b = 1; b <= nb; b++) rr->SetBinError(b, ht->GetBinContent(b) > 0. ? hd->GetBinError(b)/ht->GetBinContent(b) : 0.);
        rr->Draw("E1 X0 SAME");
        cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.045); t.SetTextAlign(31);
        t.DrawLatex(a == 0 ? 0.52 : 0.98, 0.01, a == 0 ? "muon #it{p}_{T}^{rel} (GeV)" : "CSVv2 discriminant");
      }
      cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.045); t.SetTextAlign(31); t.SetTextAngle(90);
      t.DrawLatex(0.022, 0.98, "muon-tagged jets per bin"); t.DrawLatex(0.022, yS - 0.01, "data / fit");
      g.cmsLabel(cv, "Internal", Form("%s,  %.0f < #it{p}_{T}^{jet} < %.0f GeV", longName[sy], wLo[w], wHi[w]));
      savePdfTight(cv, outDir + Form("fitSurface_%s_%.0fto%.0f.pdf", syTag[sy], wLo[w], wHi[w]));
      delete cv;
    }
  }
}
