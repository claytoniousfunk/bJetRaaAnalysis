// Gen-level effect of the JEU on the PYTHIA+HYDJET calo-jet spectrum, per
// centrality class: unfold the nominal and JEU-shifted reco spectra with ONE
// response (the nominal one, same class) and take shifted / nominal at gen level.
// The PbPb counterpart of unfoldPYTHIAJetPt_JEUShift.C; read that header for what
// the ratio measures.
//
// INPUTS are three sets of PYTHIAHYDJET_scan_response scans (even + odd halves
// each): nominal, apply_JEU_shift_up and apply_JEU_shift_down (config_PYTHIAHYDJET.h;
// the output name gains _applyJEUShiftUp / _applyJEUShiftDown). The scan shifts
// the matched reco jet pT before filling h_matchedRecoJetPt_genJetPt_allJets_C<i>,
// so
//   response  = nominal  h_matchedRecoJetPt_genJetPt_allJets_C<i>, with misses
//               from h_unmatchedGenJetPt_C<i> in the truth
//   reco spec = x-projection of each of the three (nominal / up / down)
// Everything is the same sample and selection (the pThat-correlation filter keys
// on the nominal leading jet pT, so it does not move with the shift). i = 1..4
// -> 0-10, 10-30, 30-50, 50-80%. PYTHIAHYDJET_scan.C is NOT used: it has no calo
// support. Uncertainty file: Autumn18_HI_V8_MC_Uncertainty_AK4Calo.
//
// Reco floor 50 GeV, Bayes, 2 iterations nominal; N = 1..4 printed.
//
// Caveats. The response holds no fakes, so the shifted "measured" spectra are
// matched jets only and fakes are not part of this test; the real data carry
// them, and in 0-10% they are largest at low pT. The shift is applied to matched
// reco jets only. Ratio errors are the shifted-spectrum statistics only (same
// jets as nominal; covariance not propagated).
//
// ALTERNATIVE INPUT (third argument): the reco spectra are taken instead from a
// PYTHIAHYDJET_scan (ultraFine) output carrying h_inclRecoJetPt_flavor_{nominal,
// JEUShiftUp,JEUShiftDown}_C<slice>, flavors summed and slices merged into the 4
// coarse classes (headers/plotting/coarseCent.h). Only the NOMINAL response is
// then needed (shiftTag is ignored). This is the full reco spectrum, fakes
// included, unfolded with a response that has none, and from a different run
// than the response -- so the unfolded spectra are not a physics result, only
// the shifted/nominal ratio is, and the first bins of the central classes carry
// the fake contribution.
//
// Arguments are substrings that select the files in the PYTHIAHYDJET scan
// directory, e.g. the date of each generation ("2026-9-25", "2026-10-3"); the
// newest match by modification time wins. nominalTag must match a file WITHOUT
// _applyJ..., and shiftTag one WITH each of _applyJEUShiftUp / Down.
//
// Output  figures/unfoldTest/unfold_PYTHIAHYDJET_caloJets_JEUShiftRatio.pdf
//         (one file per class, _0to10pct ... _50to80pct: unfolded spectra on top, gen ratio below)
//         rootFiles/JEU/unfold_PYTHIAHYDJET_caloJets_JEUShift.root -- the spectra
//         behind the ratios, on the 5 GeV scan axis, so a consumer can form
//         shifted/nominal on its own binning (plotJetsPerZ_CP.C does):
//           reco_{nominal,up,down}_C<i>        reco, floor applied
//           gen_{nominal,up,down}_N<n>_C<i>    unfolded, n = 1..4 iterations
//
// Usage: root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");
//                          gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");'
//                     'unfoldPYTHIAHYDJETJetPt_JEUShift.C+("2026-9-25","<date of shifted scans>")'
// Run from: src/unfoldTest/
#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/ratioPanel.h"
#include "../../headers/functions/divideByBinwidth.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TNamed.h"
#include "../../headers/plotting/coarseCent.h"
#include "TSystemDirectory.h"
#include "TList.h"
#include "TSystemFile.h"
#include <cstdio>
#include <string>

namespace {

const char *repo   = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *mcDir  = "rootFiles/scanningOuput/PYTHIAHYDJET/";
const char *outPdf = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/unfoldTest/unfold_PYTHIAHYDJET_caloJets_JEUShiftRatio.pdf";
const char *outRoot = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/JEU/unfold_PYTHIAHYDJET_caloJets_JEUShift.root";

const double recoFloor = 50.;
// gen_*_N<n> stored up to nIterMax for consumers that read them at their own N
const int    nIterNominal = 2, nIterMax = 15;   // 15 since 2026-12-07 (0-10% inclusive N_opt 11, MSE minimum)
const double xLo = 50., xHi = 400.;

// wide bins for the ratios; every edge on the 5 GeV grid
const double wideEdges[] = {50, 60, 70, 80, 100, 120, 150, 200, 250, 300, 400};
const int    nWide = sizeof(wideEdges)/sizeof(double) - 1;

TH1* getH(TFile *f, const char *name)
{
  TH1 *h = nullptr; f->GetObject(name, h);
  if(!h) printf("ERROR: %s missing in %s\n", name, f->GetName());
  return h;
}

TH1D* wide(TH1D *h, const char *name)
{
  TH1D *r = (TH1D*) h->Rebin(nWide, name, wideEdges);   // new histogram
  r->SetDirectory(nullptr);
  return r;
}

// shifted / nominal in wide bins; error = shifted-spectrum relative error of the
// numerator only (see header)
TH1D* wideRatio(TH1D *num, TH1D *den, const char *name)
{
  TH1D *n = wide(num, Form("%s_n", name)), *d = wide(den, Form("%s_d", name));
  TH1D *r = makeRatio(n, d, name);
  delete n; delete d;
  return r;
}


// newest file in the scan directory whose name contains every substring of `must`
// (comma-free list) and none of `mustNot`
std::string findScan(const std::vector<std::string> &must, const std::vector<std::string> &mustNot)
{
  std::string dir = Form("%s/%s", repo, mcDir), best; Long64_t bestT = -1;
  TSystemDirectory d("d", dir.c_str());
  TList *l = d.GetListOfFiles();
  if(!l) return best;
  for(TObject *o : *l){
    std::string n = o->GetName();
    if(n.size() < 5 || n.substr(n.size() - 5) != ".root") continue;
    bool ok = true;
    for(auto &m : must)    if(n.find(m) == std::string::npos) ok = false;
    for(auto &m : mustNot) if(n.find(m) != std::string::npos) ok = false;
    if(!ok) continue;
    FileStat_t st;
    if(gSystem->GetPathInfo((dir + n).c_str(), st)) continue;
    if(st.fMtime > bestT){ bestT = st.fMtime; best = dir + n; }
  }
  return best;
}

// summed even + odd response for one variation; shift = "", "_applyJEUShiftUp", "_applyJEUShiftDown"
bool openHalves(const char *genTag, const char *shift, TFile *&fe, TFile *&fo)
{
  fe = fo = nullptr;
  const char *half[2] = {"evenEvents", "oddEvents"};
  TFile **out[2] = {&fe, &fo};
  for(int h = 0; h < 2; h++){
    std::vector<std::string> must = {"PYTHIAHYDJET_response_DiJet_caloJets", "manualJEC", half[h],
                                     "doPThatCorrelationFilterTight", genTag}, mustNot = {"muTaggedJets"};
    if(shift[0]) must.push_back(shift); else mustNot.push_back("_applyJ");
    std::string f = findScan(must, mustNot);
    if(f.empty()){ printf("ERROR: no %s scan matching tag '%s', shift '%s'\n", half[h], genTag, shift); return false; }
    printf("  %s\n", f.c_str());
    *out[h] = TFile::Open(f.c_str());
    if(!*out[h] || (*out[h])->IsZombie()) return false;
  }
  return true;
}

// fo == nullptr: a single full-sample response file (respFile argument)
TH2D* sumHalves(TFile *fe, TFile *fo, const char *name, const char *tag)
{
  TH2D *a = (TH2D*) getH(fe, name), *b = fo ? (TH2D*) getH(fo, name) : nullptr;
  if(!a || (fo && !b)) return nullptr;
  TH2D *r = (TH2D*) a->Clone(tag); r->SetDirectory(nullptr); if(b) r->Add(b);
  return r;
}

TH1D* recoOf(TH2D *resp, const char *tag)
{
  TH1D *h = resp->ProjectionX(tag, 1, resp->GetNbinsY());
  h->SetDirectory(nullptr);
  for(int b = 0; b <= h->GetNbinsX() + 1; b++)
    if(h->GetXaxis()->GetBinCenter(b) < recoFloor){ h->SetBinContent(b, 0.); h->SetBinError(b, 0.); }
  return h;
}

const char *centLabel[5] = {"", "0-10%", "10-30%", "30-50%", "50-80%"};

} // namespace

// respFile (optional, scan mode only): one full-sample nominal response file with
// coarse C1..C4 (e.g. an ultraFine response merged by
// tools/mergeUltraFineToNominalCent_response.C) in place of the calo even + odd
// halves; nominalTag is then ignored. coll names the outputs (caloJets ->
// unfold_PYTHIAHYDJET_caloJets_JEUShift.root, caloMatchedPF -> ..._caloMatchedPF_...).
// caloMatchedPF, 2026-10-07: scanFile = the 2026-10-06 calo-matched DiJet
// pThat-15 template scan, respFile = the merged 2026-10-06 calo-matched anaMuTag
// response; JEU from Autumn18_HI_V8_MC_Uncertainty_AK4PF.
void unfoldPYTHIAHYDJETJetPt_JEUShift(const char *nominalTag, const char *shiftTag, const char *scanFile = "",
                                      const char *respFile = "", TString coll = "caloJets")
{
  initPlotStyle();
  TString outPdfS = outPdf, outRootS = outRoot;
  outPdfS.ReplaceAll("caloJets", coll); outRootS.ReplaceAll("caloJets", coll);
  outPdf = outPdfS.Data(); outRoot = outRootS.Data();
  TFile *fe[3], *fo[3];
  const char *shiftName[3] = {"", "_applyJEUShiftUp", "_applyJEUShiftDown"};
  printf("input scans:\n");
  const bool fromScan = scanFile && scanFile[0];
  TFile *fscan = nullptr;
  if(fromScan){
    fscan = TFile::Open(scanFile);
    if(!fscan || fscan->IsZombie()){ printf("ERROR: cannot open %s\n", scanFile); return; }
    printf("  reco spectra from %s\n", scanFile);
  }
  const bool oneResp = respFile && respFile[0];
  if(oneResp && !fromScan){ printf("ERROR: respFile needs scanFile (the shifted spectra come from the scan)\n"); return; }
  if(oneResp){
    fe[0] = TFile::Open(respFile); fo[0] = nullptr;
    if(!fe[0] || fe[0]->IsZombie()){ printf("ERROR: cannot open %s\n", respFile); return; }
    printf("  response %s\n", respFile);
  }
  else for(int v = 0; v < (fromScan ? 1 : 3); v++)
    if(!openHalves(v == 0 ? nominalTag : shiftTag, shiftName[v], fe[v], fo[v])) return;

  gSystem->mkdir(gSystem->DirName(outPdf), kTRUE);
  gSystem->mkdir(gSystem->DirName(outRoot), kTRUE);
  TFile *fout = TFile::Open(outRoot, "recreate");
  TNamed("inputs", Form("nominal response %s; %s", oneResp ? respFile : nominalTag,
                        fromScan ? Form("reco spectra from %s", scanFile) : Form("shifted responses tag %s", shiftTag))).Write();
  const char *varName[3] = {"nominal", "up", "down"};

  for(int ci = 1; ci <= 4; ci++){
    TH2D *resp2D = sumHalves(fe[0], fo[0], Form("h_matchedRecoJetPt_genJetPt_allJets_C%d", ci), Form("resp2D_%d", ci));
    TH1D *miss   = nullptr;
    { TH1D *a = (TH1D*) getH(fe[0], Form("h_unmatchedGenJetPt_C%d", ci)), *b = fo[0] ? (TH1D*) getH(fo[0], Form("h_unmatchedGenJetPt_C%d", ci)) : nullptr;
      if(!a || (fo[0] && !b) || !resp2D) return;
      miss = (TH1D*) a->Clone(Form("miss_%d", ci)); miss->SetDirectory(nullptr); if(b) miss->Add(b); }

    TH1D *reco[3];
    for(int v = 0; v < 3; v++){
      if(fromScan){
        const char *vn[3] = {"nominal", "JEUShiftUp", "JEUShiftDown"};
        TH2D *R = coarseSum2(fscan, Form("h_inclRecoJetPt_flavor_%s", vn[v]), ci - 1, Form("scan%d", v));
        if(!R){ printf("ERROR: scan lacks h_inclRecoJetPt_flavor_%s_C<slice> for class %d\n", vn[v], ci); return; }
        reco[v] = recoOf(R, Form("reco_%d_C%d", v, ci));
        delete R;
        continue;
      }
      TH2D *R = (v == 0) ? resp2D : sumHalves(fe[v], fo[v], Form("h_matchedRecoJetPt_genJetPt_allJets_C%d", ci), Form("respShift%d_%d", v, ci));
      if(!R) return;
      reco[v] = recoOf(R, Form("reco_%d_C%d", v, ci));
    }

    TH1D *truth = resp2D->ProjectionY(Form("truth_%d", ci), 1, resp2D->GetNbinsX());
    truth->SetDirectory(nullptr); truth->Add(miss);
    for(int ix = 0; ix <= resp2D->GetNbinsX(); ix++)
      if(resp2D->GetXaxis()->GetBinCenter(ix) < recoFloor)
        for(int iy = 0; iy <= resp2D->GetNbinsY() + 1; iy++){ resp2D->SetBinContent(ix, iy, 0.); resp2D->SetBinError(ix, iy, 0.); }
    TH1D *measMC = resp2D->ProjectionX(Form("measMC_%d", ci), 1, resp2D->GetNbinsY());
    measMC->SetDirectory(nullptr);
    RooUnfoldResponse resp(measMC, truth, resp2D, Form("resp_C%d", ci), "PYTHIAHYDJET calo response");

    TH1D *gen[3][nIterMax + 1];
    for(int v = 0; v < 3; v++){
      RooUnfoldBayes unfold(&resp, reco[v], 1);
      unfold.SetVerbose(0);
      for(int n = 1; n <= nIterMax; n++){
        unfold.SetIterations(n);
        gen[v][n] = (TH1D*) unfold.Hunfold();
        gen[v][n]->SetName(Form("gen_%d_C%d_N%d", v, ci, n)); gen[v][n]->SetDirectory(nullptr);
      }
    }

    fout->cd();
    for(int v = 0; v < 3; v++){
      reco[v]->Write(Form("reco_%s_C%d", varName[v], ci));
      for(int n = 1; n <= nIterMax; n++) gen[v][n]->Write(Form("gen_%s_N%d_C%d", varName[v], n, ci));
    }

    printf("\n%s: shifted/nominal in wide bins (reco | gen N=1..4)\n pT-bin    up: reco   N1     N2     N3     N4    | down: reco   N1     N2     N3     N4\n", centLabel[ci]);
    TH1D *rReco[2], *rGen[2][nIterMax + 1];
    for(int s = 0; s < 2; s++){
      rReco[s] = wideRatio(reco[s+1], reco[0], Form("rReco_%d_C%d", s, ci));
      for(int n = 1; n <= nIterMax; n++) rGen[s][n] = wideRatio(gen[s+1][n], gen[0][n], Form("rGen_%d_%d_C%d", s, n, ci));
    }
    for(int b = 1; b <= nWide; b++){
      printf("%4.0f-%-4.0f", wideEdges[b-1], wideEdges[b]);
      for(int s = 0; s < 2; s++){
        printf("   %.3f", rReco[s]->GetBinContent(b));
        for(int n = 1; n <= 4; n++) printf(" %.3f", rGen[s][n]->GetBinContent(b));
        printf("  |");
      }
      printf("\n");
    }

    // same layout as unfoldPYTHIAJetPt_JEUShift.C: unfolded spectra on top, gen ratio below
    TH1D *gN = (TH1D*) gen[0][nIterNominal]->Clone(Form("gN_C%d", ci)), *gU = (TH1D*) gen[1][nIterNominal]->Clone(Form("gU_C%d", ci)),
         *gD = (TH1D*) gen[2][nIterNominal]->Clone(Form("gD_C%d", ci));
    divideByBinwidth(gN); divideByBinwidth(gU); divideByBinwidth(gD);
    styleH(gN, okabeHex[0], markFilledCircle, 0.8);
    styleH(gU, okabeHex[6], markFilledSquare, 0.8);
    styleH(gD, okabeHex[5], markFilledDiamond, 1.0);

    TCanvas *c = new TCanvas(Form("c_C%d", ci), "", 700, 800);
    TPad *top, *bot; splitPads(top, bot);
    top->cd(); top->SetLogy();
    gN->SetTitle("");
    gN->GetXaxis()->SetRangeUser(xLo, xHi);
    gN->GetYaxis()->SetTitle("dN/dp_{T}^{gen} (arb.)");
    gN->GetYaxis()->SetTitleSize(0.055); gN->GetYaxis()->SetLabelSize(0.050);
    gN->GetXaxis()->SetLabelSize(0);
    gN->Draw("E1"); gU->Draw("E1 SAME"); gD->Draw("E1 SAME");
    TLegend *leg = makeLegend(0.55, 0.66, 0.90, 0.88, 0.048);
    leg->AddEntry(gN, "Unfolded nominal", "lp");
    leg->AddEntry(gU, "Unfolded JEU up", "lp");
    leg->AddEntry(gD, "Unfolded JEU down", "lp");
    leg->Draw();
    TLatex t; t.SetNDC(); t.SetTextSize(0.05);
    t.SetTextSize(0.045);
    t.DrawLatex(0.20, 0.17, Form("PYTHIA+HYDJET %s", centLabel[ci]));
    t.SetTextSize(0.038);
    t.DrawLatex(0.20, 0.11, Form("%s, Bayes %d iterations", coll == "caloMatchedPF" ? "calo-matched PF jets" : "calo jets", nIterNominal));

    bot->cd();
    TH1D *fr = rGen[0][nIterNominal];
    styleRatioAxes(fr, "Jet p_{T} (GeV)", "Shifted / nominal");
    fr->GetXaxis()->SetRangeUser(xLo, xHi);
    fr->GetYaxis()->SetRangeUser(0.6, 1.5);
    styleH(fr, okabeHex[6], markFilledSquare, 1.0);
    styleH(rGen[1][nIterNominal], okabeHex[5], markFilledDiamond, 1.2);
    fr->Draw("E1"); rGen[1][nIterNominal]->Draw("E1 SAME");
    unityLine(xLo, xHi)->Draw();

    TString outC = outPdf;
    outC.ReplaceAll(".pdf", Form("_%s.pdf", coarseTag[ci - 1]));
    savePdfTight(c, outC);
    delete c;
  }

  fout->Close();
  printf("\nwrote %s\n", outRoot);

}
