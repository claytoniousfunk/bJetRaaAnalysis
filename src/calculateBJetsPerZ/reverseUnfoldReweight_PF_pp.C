// pp counterpart of reverseUnfoldReweight_PF_PbPb.C (2026-10-08): the reco-side
// "reverse unfolding" weight for the PYTHIA muon-tagged b response, PF jets.
//
//   rho(r) = meas(r) / MC reco(r), meas = the pp b spectrum (muon-tagged x purity,
//            constructBJetSpectrum_caloJets_pp.C("PFJets"): h_bJetPt x bin width),
//            MC = the PFJets response of unfoldBJetSpectrum_caloJets_pp.C
//            (jetCollectionInputs.h, weight outliers clipped as there)
//   w(r)   = power-law fit of rho on reco [70, 300] GeV
// Printed: rho, the fit, and the offline reverse truth (reco columns x w, gen
// projection) over the pp Bayes result (h_bJetPt_unfolded of
// unfoldBJetSpectrum_caloJets_pp.C, N = 3) -- the same offline check as the PbPb macro.
//
// writeWeightHeader: write headers/fitParameters/leadMuTagEventWeight_PYTHIA_PF.h,
// w normalized to 1 at 100 GeV, which PYTHIA_scan_response.C applies as an EVENT
// weight at the leading muon-tagged reco jet (config_PYTHIA.h: doLeadMuTagEventReweight).
// scanFile: that rescan (_leadMuTagEventReweight); its muon-tagged b matrix is
// scaled by one number so its reco matches meas on [70, 300], truth = its gen
// projection. Printed: the reco residual (should be ~1; if not, refit and rescan),
// and truth / pp Bayes.
//
// Outputs: rootFiles/CorrectedBJetSpectra/Data/reverseUnfold_PFJets_pp.root,
//          figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/recoWeight_pp.pdf
//
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");
//                     gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' 'reverseUnfoldReweight_PF_pp.C(true)'
#include "../../headers/functions/jetCollectionInputs.h"
#include "../../headers/plotting/plotStyle.h"
#include "TBox.h"
#include "TLine.h"
#include "TLatex.h"
#include "TDatime.h"
#include "../../headers/functions/clipResponseOutliers.h"
#include "../../headers/functions/reverseUnfoldReweightCore.h"   // namespace rvu

void reverseUnfoldReweight_PF_pp(bool writeWeightHeader = false, const char *scanFile = "",
                                 const char *scanMatName = "h_matchedRecoJetPt_genJetPt_bJets_muTagged"){
  setJetCollection("PFJets");
  const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString specPath = Form("%s/rootFiles/MuTagMuTrigBJetSpectra/Data/bJetSpectrum_PFJets_pp.root", base);
  const TString unfPath  = Form("%s/rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp.root", base);
  const TString outPath  = Form("%s/rootFiles/CorrectedBJetSpectra/Data/reverseUnfold_PFJets_pp.root", base);
  const TString figDir   = Form("%s/figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/", base);
  initPlotStyle(); gSystem->mkdir(figDir, true);

  TFile *fS = TFile::Open(specPath), *fU = TFile::Open(unfPath);
  if(!fS || fS->IsZombie()){ printf("ERROR: %s did not open -- run constructBJetSpectrum_caloJets_pp.C(\"PFJets\")\n", specPath.Data()); return; }
  if(!fU || fU->IsZombie()){ printf("ERROR: %s did not open -- run unfoldBJetSpectrum_caloJets_pp.C(\"PFJets\")\n", unfPath.Data()); return; }
  TH1D *hD = nullptr, *hUd = nullptr; fS->GetObject("h_bJetPt", hD); fU->GetObject("h_bJetPt_unfolded", hUd);
  if(!hD || !hUd || hD->GetNbinsX() != NEdge-1 || hUd->GetNbinsX() != NEdge-1){ printf("ERROR: h_bJetPt / h_bJetPt_unfolded missing or on another axis\n"); return; }
  // dN/dpT -> counts per bin, as unfoldBJetSpectrum_caloJets_pp.C
  TH1D *meas = (TH1D*) hD->Clone("meas_pp"), *Unom = (TH1D*) hUd->Clone("bayes_pp");
  for(TH1D *h : {meas, Unom}){ h->SetDirectory(nullptr); for(int b = 1; b < NEdge; b++){ double wd = h->GetBinWidth(b); h->SetBinContent(b, h->GetBinContent(b)*wd); h->SetBinError(b, h->GetBinError(b)*wd); } }

  TH2D *R0 = nullptr;
  for(const std::string &fn : ppRespFiles){
    TFile *f = TFile::Open(Form("%s%s", ppRespDir, fn.c_str())); TH2D *r = nullptr;
    if(f && !f->IsZombie()) f->GetObject(ppRespName, r);
    if(!r){ printf("ERROR: %s missing in %s\n", ppRespName, fn.c_str()); return; }
    if(!R0){ R0 = (TH2D*) r->Clone("R0_pp"); R0->SetDirectory(nullptr); } else R0->Add(r);
  }
  clipResponseOutliers(R0, 100., false, "pp");
  printf("measured %s\nBayes    %s\nresponse %s\n", gSystem->BaseName(specPath), gSystem->BaseName(unfPath), ppRespFiles[0].c_str());

  RU nom = reverseUnfold(R0, meas, "pow", "extrap", "pp");
  RU frz = reverseUnfold(R0, meas, "pow", "freeze", "pp_freeze");
  printf("  rho = meas / MC reco:"); for(int b = 1; b < NEdge; b++) if(nom.rho->GetBinContent(b) > 0.) printf("  %3.0f-%3.0f %.3g", edges[b-1], edges[b], nom.rho->GetBinContent(b)); printf("\n");
  printf("  fit: A = %.3g, s = %+.3f, chi2/ndf = %.1f/%d\n", nom.fn->GetParameter(0), nom.fn->GetParameter(1), nom.fn->GetChisquare(), nom.fn->GetNDF());
  printf("  offline reverse truth / pp Bayes (N = 3):");
  for(int b = 1; b < NEdge; b++) if(edges[b-1] >= ptReportMin - 1e-6 && Unom->GetBinContent(b) > 0.) printf("  %3.0f-%3.0f %.3f", edges[b-1], edges[b], nom.T->GetBinContent(b)/Unom->GetBinContent(b));
  printf("\n");

  TFile *out = TFile::Open(outPath, "RECREATE");
  nom.rho->Write("rho_pp"); nom.fn->Write("wFit_pp"); nom.T->Write("bJetPt_reverse_pp"); frz.T->Write("bJetPt_reverseFreeze_pp"); Unom->Write("bJetPt_bayes_pp");

  if(writeWeightHeader){
    const TString hp = Form("%s/headers/fitParameters/leadMuTagEventWeight_PYTHIA_PF.h", base);
    FILE *fh = fopen(hp.Data(), "w"); TDatime now;
    fprintf(fh, "#pragma once\n");
    fprintf(fh, "// Event weight for the PYTHIA response scan's \"reverse unfolding\"\n");
    fprintf(fh, "// (PYTHIA_scan_response.C, config_PYTHIA.h: doLeadMuTagEventReweight).\n");
    fprintf(fh, "// GENERATED by src/calculateBJetsPerZ/reverseUnfoldReweight_PF_pp.C(true)\n");
    fprintf(fh, "// on %d-%d-%d -- do not edit by hand, rerun the macro.\n//\n", now.GetYear(), now.GetMonth(), now.GetDay());
    fprintf(fh, "// w(pT) = (pT/100)^s: the per-jet pp b data / PYTHIA reco ratio (meas = muon-tagged\n");
    fprintf(fh, "// x purity, PF chain) fitted on reco %.0f-%.0f GeV, normalized to 1 at 100 GeV (the\n", recoFloor, fitHi);
    fprintf(fh, "// consumer rescales the reweighted response so its reco matches the data).\n");
    fprintf(fh, "// pT is clamped to [%.0f, %.0f]: below %.0f GeV the weight is the fit EXTRAPOLATED.\n", leadEWPtLo, fitHi, recoFloor);
    fprintf(fh, "// Fitted against the response %s;\n", ppRespFiles[0].c_str());
    fprintf(fh, "// check the rescan's reweighted reco against the data and iterate if it does not match.\n");
    fprintf(fh, "#include <cmath>\n#include <algorithm>\n");
    fprintf(fh, "const double leadMuTagEWpp_s = %.6f;\n", nom.fn->GetParameter(1));
    fprintf(fh, "const double leadMuTagEWpp_ptLo = %.1f, leadMuTagEWpp_ptHi = %.1f;\n", leadEWPtLo, fitHi);
    fprintf(fh, "inline double leadMuTagEventWeightPP(double pt){\n");
    fprintf(fh, "  if(pt <= 0.) return 1.;\n");
    fprintf(fh, "  return std::pow(std::min(leadMuTagEWpp_ptHi, std::max(leadMuTagEWpp_ptLo, pt))/100., leadMuTagEWpp_s);\n}\n");
    fclose(fh);
    printf("wrote %s\n", hp.Data());
  }

  if(TString(scanFile) != ""){
    TFile *fR = TFile::Open(scanFile);
    if(!fR || fR->IsZombie()){ printf("ERROR: %s did not open\n", scanFile); return; }
    if(!TString(scanFile).Contains("leadMuTagEventReweight")) printf("WARNING: %s does not carry _leadMuTagEventReweight in its name\n", scanFile);
    TH2D *S = nullptr; fR->GetObject(scanMatName, S);
    if(!S){ printf("ERROR: %s missing in %s\n", scanMatName, scanFile); return; }
    S = (TH2D*) S->Clone("scanResp_pp"); S->SetDirectory(nullptr);
    clipResponseOutliers(S, 100., false, "pp");
    TH1D *sr = recoOnEdges(S, "scanReco_pp");
    double num = 0., den = 0.;
    for(int b = 1; b < NEdge; b++) if(edges[b-1] >= recoFloor - 1e-6 && edges[b] <= fitHi + 1e-6){ num += meas->GetBinContent(b); den += sr->GetBinContent(b); }
    const double sc = den > 0. ? num/den : 0.;
    S->Scale(sc); sr->Scale(sc);
    printf("event-weighted rescan %s\n  residual meas / reweighted reco:", gSystem->BaseName(scanFile));
    for(int b = 1; b < NEdge; b++) if(sr->GetBinContent(b) > 0.) printf("  %3.0f-%3.0f %.3f", edges[b-1], edges[b], meas->GetBinContent(b)/sr->GetBinContent(b));
    printf("\n");
    TH1D *TS = genOnEdges(S, "bJetPt_scanWeighted_pp");
    TH1D *Ms = recoOnEdges(S, "MsTmp"); setTruthErrors(TS, S, Ms, meas); delete Ms;
    printf("  truth / pp Bayes:");
    for(int b = 1; b < NEdge; b++) if(edges[b-1] >= ptReportMin - 1e-6 && Unom->GetBinContent(b) > 0.)
      printf("  %3.0f-%3.0f %.3f +- %.3f", edges[b-1], edges[b], TS->GetBinContent(b)/Unom->GetBinContent(b), TS->GetBinError(b)/Unom->GetBinContent(b));
    printf("\n");
    out->cd(); TS->Write(); TH1D *resid = (TH1D*) meas->Clone("scanRecoResidual_pp"); resid->Divide(sr); resid->Write();
  }
  { TNamed m("method", "reco columns x fitted pp data/MC (pow, reco 70-300), below-floor extrapolated; truth = gen projection"); out->cd(); m.Write(); }
  out->Close();

  // reco weight figure, as the PbPb macro's recoWeight panels
  { TCanvas *cv = new TCanvas("cwpp", "", 700, 620);
    gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
    const double n100 = nom.fn->Eval(100.);
    TH1D *h = (TH1D*) nom.rho->Clone("rhoDraw_pp"); h->SetDirectory(nullptr); h->Scale(1./n100);
    double ymax = 0.; for(int b = 1; b < NEdge; b++) ymax = std::max(ymax, h->GetBinContent(b) + h->GetBinError(b));
    ymax = std::min(3., std::max(ymax, nom.fn->Eval(20.)/n100));
    TH1F *fr = gPad->DrawFrame(20., 0., 300., 1.2*ymax); fr->GetXaxis()->SetTitle("reco #it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("data / MC reco (fit at 100 GeV = 1)");
    fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleOffset(1.35);
    TBox *bx = new TBox(20., 0., recoFloor, 1.2*ymax); bx->SetFillColorAlpha(kGray, 0.35); bx->Draw();
    for(int b = 1; b < NEdge; b++) if(h->GetBinContent(b) <= 0.){ h->SetBinContent(b, -999.); h->SetBinError(b, 0.); }
    styleH(h, hexData, markFilledCircle, 1.1); h->Draw("E1 X0 same");
    TF1 *fs = (TF1*) nom.fn->Clone(); fs->SetParameter(0, fs->GetParameter(0)/n100);
    TF1 *in = (TF1*) fs->Clone(); in->SetRange(recoFloor, fitHi); in->SetLineColor(TColor::GetColor(hexCorrected)); in->SetLineWidth(3); in->Draw("same");
    TF1 *ex = (TF1*) fs->Clone(); ex->SetRange(20., recoFloor); ex->SetLineColor(TColor::GetColor(hexCorrected)); ex->SetLineWidth(3); ex->SetLineStyle(2); ex->Draw("same");
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.05); la.DrawLatex(0.18, 0.935, "pp, PF jets");
    TLegend *lg = makeLegend(0.42, 0.70, 0.95, 0.88, 0.040); lg->AddEntry(h, "#rho = meas. / MC reco", "pe"); lg->AddEntry(in, Form("fit (pow), reco #geq %.0f GeV", recoFloor), "l"); lg->AddEntry(ex, "extrapolation below floor", "l"); lg->Draw();
    savePdfTight(cv, figDir + "recoWeight_pp.pdf"); delete cv; }
  printf("wrote %s and %srecoWeight_pp.pdf\n", outPath.Data(), figDir.Data());
}
