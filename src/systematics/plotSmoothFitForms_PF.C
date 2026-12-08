// plotSmoothFitForms_PF.C  (2026-12-07)
//
// The two pT-smoothing forms of the systematic sources, side by side: the measured (unsmoothed) source,
// the nominal smoothing a + b ln(pT/100 GeV) (_smoothSys) and the variant a + b (100 GeV / pT)
// (_smoothSysInv), both made by tools/smoothSysSources.C. User: "Yes, try it", after the ln line was
// found to cross zero in the last bin of the 0-10% inclusive JER.
//
// One page per source (the total first), rows inclusive R_Z (80-500 GeV), b-jet R_Z and the double
// ratio (80-300 GeV), columns the four PbPb classes peripheral to central. The b-purity sources are
// smoothed where they are measured and are not redone here (they are the same in both).
// Prints, per source and quantity, the mean |smoothed - measured| of each form and the last-bin values.
//
// Output: figures/systematics/smoothForms/smoothFitForms_PF.pdf
// Run from src/systematics/:  root -l -b -q plotSmoothFitForms_PF.C
#include "TBox.h"
#include "TLine.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotSmoothFitForms_PF()
{
  initPlotStyle();
  const TString D = "../../rootFiles/systematics/", S = "_noRecoFloor_normSep_noStitch";
  const TString fIncl = D + "inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly" + S;
  const TString fB    = D + "bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt" + S;
  const char *sfx[3] = {"", "_smoothSys", "_smoothSysInv"};
  TFile *fi[3], *fb[3];
  for(int k = 0; k < 3; k++){
    fi[k] = TFile::Open(fIncl + sfx[k] + ".root"); fb[k] = TFile::Open(fB + sfx[k] + ".root");
    if(!fi[k] || fi[k]->IsZombie() || !fb[k] || fb[k]->IsZombie()){ printf("ERROR: input missing (%s)\n", sfx[k]); return; }
  }
  const int nS = 8;
  const char *key[nS] = {"total", "JEU", "JER", "iterations", "unfoldingBias", "responseStat", "muonTagFreq", "fakeJets"};
  const char *title[nS] = {"total", "jet energy scale", "jet energy resolution", "iterations", "unfolding non-closure", "response statistics", "muon-tag frequency", "combinatorial jets"};
  const char *cls[4] = {"C4", "C3", "C2", "C1"}, *lab[4] = {"50-80%", "30-50%", "10-30%", "0-10%"};
  const char *row[3] = {"inclusive #it{R}_{Z}", "#it{b}-jet #it{R}_{Z}", "double ratio"};
  const double xHi[3] = {500., 300., 300.};
  const int cLn = TColor::GetColor(okabeHex[5]), cInv = TColor::GetColor(okabeHex[6]);

  auto name = [&](const char *src, int r, const char *c){
    TString s = src;
    if(s == "fakeJets" && r > 0) s = "incl_fakeJets";
    if(r == 0) return TString(Form("h_sysRel_%s_PbPbOverPP_%s_incl", s.Data(), c));
    return TString(Form("h_sysRel_%s_%s_PbPbOverPP_%s", s.Data(), r == 1 ? "b" : "bOverIncl", c));
  };

  const TString oDir = "../../figures/systematics/smoothForms/"; gSystem->mkdir(oDir, true);
  const TString pdf = oDir + "smoothFitForms_PF.pdf";
  TCanvas *cv = new TCanvas("cvSF", "", 1800, 1300);
  TString pages;   // one tight pdf per source, joined at the end
  for(int s = 0; s < nS; s++){
    cv->Clear();
    // separate pads: the inclusive row runs to 500 GeV, the other two to 300, so each needs its own x axis
    cv->cd(); TPad *body = new TPad(Form("body%d", s), "", 0., 0., 1., 0.95); body->Draw(); body->Divide(4, 3, 0.001, 0.001);
    for(int r = 0; r < 3; r++){
      // one y range per row
      double yMax = 0.; double dLn = 0., dInv = 0.; int n = 0; TString last;
      TH1 *h[3][4] = {{nullptr}};
      for(int c = 0; c < 4; c++){
        for(int k = 0; k < 3; k++){
          h[k][c] = (TH1*) (r == 0 ? fi[k] : fb[k])->Get(name(key[s], r, cls[c]));
          if(!h[k][c]) continue;
          for(int b = 1; b <= h[k][c]->GetNbinsX(); b++){
            const double lo = h[k][c]->GetXaxis()->GetBinLowEdge(b);
            if(lo < 80. - 1e-6 || lo >= xHi[r] - 1e-6) continue;
            yMax = TMath::Max(yMax, 100.*h[k][c]->GetBinContent(b));
          }
        }
        if(!h[0][c] || !h[1][c] || !h[2][c]) continue;
        int bl = 0;
        for(int b = 1; b <= h[0][c]->GetNbinsX(); b++){
          const double lo = h[0][c]->GetXaxis()->GetBinLowEdge(b);
          if(lo < 80. - 1e-6 || lo >= xHi[r] - 1e-6) continue;
          dLn += 100.*fabs(h[1][c]->GetBinContent(b) - h[0][c]->GetBinContent(b));
          dInv += 100.*fabs(h[2][c]->GetBinContent(b) - h[0][c]->GetBinContent(b)); n++; bl = b;
        }
        last += Form("  %s %.1f/%.1f/%.1f", lab[c], 100.*h[0][c]->GetBinContent(bl), 100.*h[1][c]->GetBinContent(bl), 100.*h[2][c]->GetBinContent(bl));
      }
      if(n > 0) printf("%-14s %-8s mean|smooth-meas| ln %.2f inv %.2f   last bin meas/ln/inv:%s\n", key[s], r == 0 ? "RZincl" : r == 1 ? "RZb" : "double", dLn/n, dInv/n, last.Data());
      if(yMax <= 0.) yMax = 1.;
      for(int c = 0; c < 4; c++){
        body->cd(4*r + c + 1); gPad->SetMargin(0.14, 0.04, 0.15, 0.04); gPad->SetTicks(1, 1);
        TH1F *fr = gPad->DrawFrame(80., 0., xHi[r], (r == 0 ? 1.9 : 1.35)*yMax);
        for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelSize(0.062); ax->SetTitleSize(0.065); ax->SetNdivisions(505); }
        fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)"); fr->GetXaxis()->SetTitleOffset(1.05);
        if(c == 0){ fr->GetYaxis()->SetTitle("Uncertainty (%)"); fr->GetYaxis()->SetTitleOffset(1.0); }
        for(int k = 0; k < 3; k++){
          if(!h[k][c]) continue;
          TH1 *d = (TH1*) h[k][c]->Clone(Form("d%d_%d_%d_%d", s, r, c, k)); d->SetDirectory(nullptr); d->Scale(100.);
          d->GetXaxis()->SetRangeUser(80. + 1e-3, xHi[r] - 1e-3);
          d->SetStats(0); d->SetMarkerSize(0); d->SetLineWidth(k == 0 ? 5 : 4);
          d->SetLineColor(k == 0 ? kBlack : k == 1 ? cLn : cInv); d->SetLineStyle(k == 1 ? 7 : 1);
          d->Draw("HIST SAME");
        }
        { TLatex tl; tl.SetNDC(); tl.SetTextFont(43); tl.SetTextSize(28); tl.DrawLatex(0.19, 0.86, Form("%s, %s", row[r], lab[c])); }
        gPad->RedrawAxis();
      }
    }
    body->cd(1);
    TLegend *lg = makeLegend(0.19, 0.56, 0.90, 0.83, 0.062);
    const char *ll[3] = {"measured", "a + b ln #it{p}_{T}", "a + b / #it{p}_{T}"};
    for(int k = 0; k < 3; k++){
      TH1D *p = new TH1D(Form("lg%d_%d", s, k), "", 1, 0, 1); p->SetDirectory(nullptr);
      p->SetLineWidth(4); p->SetLineColor(k == 0 ? kBlack : k == 1 ? cLn : cInv); p->SetLineStyle(k == 1 ? 7 : 1);
      lg->AddEntry(p, ll[k], "l");
    }
    lg->Draw();
    cv->cd();
    TLatex t; t.SetNDC(); t.SetTextFont(61); t.SetTextSize(0.032); t.DrawLatex(0.035, 0.962, "CMS");
    t.SetTextFont(52); t.SetTextSize(0.025); t.DrawLatex(0.085, 0.962, "Internal");
    t.SetTextFont(42); t.SetTextAlign(31); t.DrawLatex(0.99, 0.962, Form("%s,  #sqrt{#it{s}_{NN}} = 5.02 TeV", title[s]));
    const TString one = oDir + Form("page_%d.pdf", s);
    savePdfTight(cv, one); pages += one + " ";
  }
  gSystem->Exec(Form("pdfunite %s %s && rm %s", pages.Data(), pdf.Data(), pages.Data()));
}
