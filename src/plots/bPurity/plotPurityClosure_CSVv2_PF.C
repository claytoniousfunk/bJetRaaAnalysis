// Closure of the CSVv2-cut b-purity fit (the nominal purity, P = P_tag f_pass / eps_b(MC)), drawn as
// fitted minus true ALL-JET purity vs jet pT, pp and the four PbPb classes in a 1x5 shared-border row,
// peripheral to central (AN figure, Section "Closure" of the b-jet identification, 2026-11-06, user).
// The two closures the fit macros print, no new method:
//   pp    (fitPtRelCSVv2Cut_pp_PF.C)  ASIMOV: pseudo-data = the PYTHIA templates mixed at their true
//         fractions, at the data's size, no fluctuations; must return the truth. Error bars: the fit's
//         statistical uncertainty at the data's size (the expected precision, not a scatter).
//         The macro's second Asimov case (tagged counts x 0.85 / 1.2 / 1.5) is not drawn: it scales the
//         tagged jets away instead of moving them to the untagged side, so the truth moves with it and
//         it does not test a wrong eps_b(MC) (fitted - true -0.008 to -0.011).
//   PbPb  (fitPtRelCSVv2Cut_PF_PbPb.C) the PYTHIA+HYDJET DiJet all-flavor map as pseudo-data, with its
//         own fluctuations (DiJet is also in the templates), against DiJet's true all-jet b fraction.
//         Error bars: the fit error rescaled to DiJet's effective statistics (as the printed pulls).
// Templates at the NATURAL g->bb share (gsShift = 0): DiJet has the natural share, so the nominal
// +0.175 would make the PbPb pseudo-data disagree with the b template by construction (the AN quotes
// that separately). The pp Asimov test closes exactly at any share.
//
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPurityClosure_CSVv2_PF.C(0.54, 5.0)'
// Output: figures/bPurity/PFJets_PbPb/csvV2/purityClosure_wp<cut>_fit<max>.pdf
#include "fitPtRelCSVv2Cut_PF_PbPb.C"
#include "../../../headers/plotting/gridPads.h"

void plotPurityClosure_CSVv2_PF(double wp = 0.54, double fitMax = 5.0){
  using namespace pbc; using namespace pcut;
  nFit = (int)(fitMax/ptRelBW + 0.5);
  gsShift = 0.; gsMult = 0.;   // natural g->bb share, see the header
  setJetCollection("PFJets"); initPlotStyle();
  setCats(Form("cut%.2f", wp));
  const Model &M1 = models[0];
  auto mk = [&](const char *n){ TH1D *h = new TH1D(n, "", NW, ptEdges + 3); h->SetDirectory(nullptr); return h; };

  // ---- pp: Asimov, as is and with the tagger mis-modelled
  TH1D *hPP[1] = {mk("h_ppAsimov")};
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
    if(!fD || !fM){ printf("ERROR: pp inputs\n"); return; }
    if(!buildWindows(fD, fM)) return;
    for(int s = 0; s < 1; s++){
      double mult[NF][KMAX];
      for(int F = 0; F < NF; F++){ mult[F][0] = 1.; mult[F][1] = s == 0 ? 1. : (F == 0 ? 0.85 : F == 1 ? 1.2 : 1.5); }
      printf("pp Asimov, %s: fitted - true all-jet purity\n", s == 0 ? "PYTHIA as is" : "tagger mis-modelled");
      for(int w = 0; w < NW; w++){
        Win X = W[w]; double pd[KMAX][NPR];
        const double trAll = asimov(X, mult, pd);
        for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) X.d[k][j] = pd[k][j];
        X.nData = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) X.nData += X.d[k][j];
        Win P = passWin(X);
        Result rT = fitWin(M1, P, P.d);
        const double f = (P.nData/X.nData)/X.t[0].eps[1], corr = rT.pur*f;
        hPP[s]->SetBinContent(w + 1, corr - trAll); hPP[s]->SetBinError(w + 1, rT.epur*f);
        printf("  %3.0f-%3.0f  %+.4f +- %.4f  (truth %.3f)\n", wLo[w], wHi[w], corr - trAll, rT.epur*f, trAll);
      }
    }
  }

  // ---- PbPb: DiJet as pseudo-data
  TH1D *hPb[NC];
  {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
    for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
    if(!fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: PbPb inputs\n"); return; }
    for(int c = 0; c < NC; c++){
      hPb[c] = mk(Form("h_PbPbDiJet_%s", cTag[c]));
      printf("PbPb %s, DiJet as pseudo-data: fitted - true all-jet purity (pull of P_tag)\n", cName[c]);
      for(int w = 0; w < NW; w++){
        Win X; double nEffB = 0.; if(!buildCls(fD, c, w, X, nEffB)) return;
        double ps[KMAX][NPR] = {}, pe[KMAX][NPR] = {};
        fillCounts(fS[0], names(h3, {"allJets"}, c), wLo[w], wHi[w], ps, pe);
        double nAll = 0., nPass = 0., vPass = 0.; for(int j = 0; j < nPR; j++){ nAll += ps[0][j] + ps[1][j]; nPass += ps[1][j]; vPass += pe[1][j]; }
        for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) X.d[k][j] = ps[k][j]*X.nData/nAll;
        Win P = passWin(X);
        const double trTag = X.t[0].eps[1]*X.t[0].tot/(X.t[0].eps[1]*X.t[0].tot + X.t[1].eps[1]*X.t[1].tot + X.t[2].eps[1]*X.t[2].tot);
        Result rT = fitWin(M1, P, P.d);
        const double f = (nPass/nAll)/X.t[0].eps[1], corr = rT.pur*f;
        const double nEffPass = vPass > 0. ? nPass*nPass/vPass : 0., eDJ = nEffPass > 0. ? rT.epur*sqrt(P.nData/nEffPass) : 0.;
        hPb[c]->SetBinContent(w + 1, corr - X.truthB); hPb[c]->SetBinError(w + 1, eDJ*f);
        printf("  %3.0f-%3.0f  %+.3f +- %.3f  (truth %.3f, pull %+.1f)\n", wLo[w], wHi[w], corr - X.truthB, eDJ*f, X.truthB, eDJ > 0. ? (rT.pur - trTag)/eDJ : 0.);
      }
    }
  }

  // ---- figure: pp, then 50-80% ... 0-10%
  const double yLo = -0.4, yHi = 0.4;
  TCanvas *cv = new TCanvas("cvClos", "", 2000, 650);
  GridPads g = makeGridPads(cv, 5, 1, 0.075, 0.012, 0.20, 0.10);
  const char *lab[5] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  for(int p = 0; p < 5; p++){
    g.at(p, 0)->cd();
    TH1F *fr = gPad->DrawFrame(80., yLo, 300., yHi); g.styleFrame(fr, p, 0, 0.075);
    fr->GetXaxis()->SetLabelSize(0.075*g.padW(0)/g.padW(p)); fr->GetXaxis()->SetNdivisions(505); fr->GetYaxis()->SetNdivisions(507);
    TLine *z = new TLine(80., 0., 300., 0.); z->SetLineStyle(2); z->SetLineWidth(2); z->SetLineColor(kGray + 2); z->Draw();
    if(p == 0){
      styleH(hPP[0], hexData, markFilledCircle, 2.0); hPP[0]->SetLineWidth(3); hPP[0]->Draw("E1 X0 same");
    } else {
      TH1D *h = hPb[NC - p];   // p = 1 -> 50-80% (C4)
      styleH(h, hexData, markFilledCircle, 2.0); h->SetLineWidth(3); h->Draw("E1 X0 same");
    }
    g.text(p, 0, 0.10, lab[p], 0.075);
    g.text(p, 0, 0.18, p == 0 ? "PYTHIA, Asimov" : "PYTHIA+HYDJET dijet", 0.050);
    gPad->RedrawAxis();
  }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "#it{P}_{fit} #minus #it{P}_{true}", 0.060, 0.012, 0.030);
  g.cmsLabel(cv, "Simulation Internal", Form("#it{b} purity of muon-tagged jets, CSVv2 > %.2f,  #sqrt{#it{s}_{NN}} = 5.02 TeV", wp), 1.4);
  const TString out = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/purityClosure_wp%s_fit%g.pdf", repo, TString::Format("%.2f", wp).ReplaceAll(".", "p").Data(), fitMax);
  savePdfTight(cv, out);
}
