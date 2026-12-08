// A b-jet results file (bJetsPerZSys_PF_..._JEUppCorr<tag>.root) for a b-purity VARIANT by exact
// rescaling of the nominal one, so every results / ATLAS-comparison macro that takes a fileTag can
// draw the variant. Created 2026-10-29 (user: "remake [the ATLAS comparisons] but using the tag
// efficiencies from data", i.e. the tagged + untagged CSVv2-loose fit purity, eps_b from data).
//
// The purity multiplies the b spectrum and nothing else (checked 2026-10-29 for _csvV2looseTagUntag[PtRel]
// against _csvV2loose: tagged spectra, tag frequency, response and inclusive spectra identical, and the
// chain's bJetsPerZ_C1 / bJetsPerZ_pp reproduces h_nom_b_PbPbOverPP_C1 of the nominal file exactly). With
// f_X = bJetsPerZ_X(variant) / bJetsPerZ_X(nominal) from the two bJetChain_PFJets_PbPb_dedicatedPurity files:
//   h_nom_b_C<n>, h_nom_bOverIncl_C<n>                 x f_C<n>
//   h_nom_b_pp, h_nom_bOverIncl_pp                     x f_pp
//   h_nom_b_PbPbOverPP_C<n>, h_nom_bOverIncl_PbPbOverPP_C<n>   x f_C<n> / f_pp
//   h_nom_b_RCP_C<n>, h_nom_bOverIncl_RCP_C<n>         x f_C<n> / f_C4
// Bin errors scale with the content (relative stat. kept, h_statRel_* copied). EVERY systematic and
// normalization histogram is copied from the nominal unchanged: BORROWED, including bTagWP; the variant's
// own purity uncertainty is not evaluated. A TNamed "purityVariantRescale" records this.
//
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q 'makePurityVariantSysFile_PF.C("_csvV2looseTagUntagPtRel")'
//   root -l -b -q 'makePurityVariantSysFile_PF.C("_csvV2looseTagUntag")'
// Output: rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly<variant>_noRecoFloor_normSep_noStitch.root
// (the inclusive file under the same tag is symlinked to the nominal inclusive by hand, as for _csvV2loose).
// 3rd / 4th arguments (2026-11-10): output tag (default = variant) and the nominal CHAIN file for the ratio's
// denominator, when the nominal results file and the chain pair come from different code states, e.g. the
// restored 11-02 results x (today's c/b-fixed chain / today's nominal chain, backup_2026-11-10_preRestore1102):
//   makePurityVariantSysFile_PF.C("_csvV2looseCbFix", "_csvV2loose", "_csvV2looseCbFix1102",
//     ".../rootFiles/systematics/backup_2026-11-10_preRestore1102/bJetChain_PFJets_PbPb_dedicatedPurity_csvV2loose.root")
// -- an APPROXIMATION then: the purity factor is today's, the baseline 11-02's.

#include "TFile.h"
#include "TKey.h"
#include "TH1D.h"
#include "TNamed.h"
#include "TString.h"

void makePurityVariantSysFile_PF(TString variant = "_csvV2looseTagUntagPtRel", TString nominal = "_csvV2loose", TString outTag = "", TString nomChainPath = ""){
  if(outTag == "") outTag = variant;
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString sysIn  = repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly" + nominal + "_noRecoFloor_normSep_noStitch.root";
  const TString sysOut = repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly" + outTag + "_noRecoFloor_normSep_noStitch.root";
  const TString chain = repo + "/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity";
  TFile *fS = TFile::Open(sysIn), *fN = TFile::Open(nomChainPath != "" ? nomChainPath : chain + nominal + ".root"), *fV = TFile::Open(chain + variant + ".root");
  if(!fS || !fN || !fV){ printf("ERROR: an input did not open\n"); return; }

  // f_X(pT) = variant / nominal b jets per Z
  auto factor = [&](const char *sys){
    TH1 *n = (TH1*) fN->Get(Form("bJetsPerZ_%s", sys)), *v = (TH1*) fV->Get(Form("bJetsPerZ_%s", sys));
    if(!n || !v){ printf("ERROR: bJetsPerZ_%s missing\n", sys); return (TH1D*) nullptr; }
    TH1D *f = (TH1D*) v->Clone(Form("f_%s", sys)); f->SetDirectory(nullptr);
    for(int i = 1; i <= f->GetNbinsX(); i++){ const double d = n->GetBinContent(i); f->SetBinContent(i, d > 0. ? v->GetBinContent(i)/d : 1.); f->SetBinError(i, 0.); }
    return f;
  };
  TH1D *fpp = factor("pp"), *fC[5] = {nullptr};
  for(int c = 1; c <= 4; c++) fC[c] = factor(Form("C%d", c));
  if(!fpp || !fC[1] || !fC[2] || !fC[3] || !fC[4]) return;

  // which factor a histogram takes: num / den (den may be null)
  auto pick = [&](const TString &n, TH1D *&num, TH1D *&den){
    num = den = nullptr;
    if(!n.BeginsWith("h_nom_b")) return;
    const int c = n.EndsWith("_C1") ? 1 : n.EndsWith("_C2") ? 2 : n.EndsWith("_C3") ? 3 : n.EndsWith("_C4") ? 4 : 0;
    const bool rz = n.Contains("_PbPbOverPP_"), rcp = n.Contains("_RCP_");
    if(n == "h_nom_b_pp" || n == "h_nom_bOverIncl_pp"){ num = fpp; return; }
    if(c == 0) return;
    num = fC[c];
    if(rz) den = fpp; else if(rcp) den = fC[4];
  };

  TFile *fo = TFile::Open(sysOut, "RECREATE");
  int nScaled = 0, nCopied = 0;
  for(auto o : *fS->GetListOfKeys()){
    TKey *k = (TKey*) o; TObject *obj = k->ReadObj(); const TString n = k->GetName();
    TH1D *num, *den; pick(n, num, den);
    if(num && obj->InheritsFrom(TH1::Class())){
      TH1 *h = (TH1*) obj;
      for(int i = 1; i <= h->GetNbinsX(); i++){
        const double x = h->GetBinCenter(i);
        const int j = num->FindBin(x);
        if(fabs(num->GetBinLowEdge(j) - h->GetBinLowEdge(i)) > 1e-6 || fabs(num->GetXaxis()->GetBinUpEdge(j) - h->GetXaxis()->GetBinUpEdge(i)) > 1e-6){
          printf("ERROR: %s bin %d (%g-%g) not on the chain binning\n", n.Data(), i, h->GetBinLowEdge(i), h->GetXaxis()->GetBinUpEdge(i)); fo->Close(); return; }
        const double s = num->GetBinContent(j)/(den ? den->GetBinContent(j) : 1.);
        h->SetBinContent(i, h->GetBinContent(i)*s); h->SetBinError(i, h->GetBinError(i)*s);
      }
      nScaled++;
    } else nCopied++;
    fo->cd(); obj->Write(n);
  }
  TNamed pv("purityVariantRescale", Form("h_nom_b* of %s rescaled by bJetChain%s / %s (exact when the two chains differ only in purity); all systematic and normalization histograms borrowed from the nominal",
                                         gSystem->BaseName(sysIn), variant.Data(), nomChainPath != "" ? nomChainPath.Data() : (TString("bJetChain") + nominal).Data()));
  pv.Write();
  fo->Close();
  printf("%s: %d histograms rescaled, %d objects copied\n", sysOut.Data(), nScaled, nCopied);
  printf("f(variant / nominal) at 80-100 100-120 120-150 150-200 GeV\n");
  const char *nm[5] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};
  for(int c = 0; c <= 4; c++){ TH1D *f = c == 0 ? fpp : fC[c]; printf("  %-7s", nm[c]); for(double x : {90., 110., 135., 175.}) printf(" %.3f", f->GetBinContent(f->FindBin(x))); printf("\n"); }
}
