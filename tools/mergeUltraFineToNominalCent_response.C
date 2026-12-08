// Rebuild a nominal-centrality (4CentBins) scan file from an ultraFine one.
//
//   root -l -b -q 'tools/mergeUltraFineToNominalCent.C("in_ultraFineCentBins.root")'
//
// Output goes next to the input with "_ultraFineCentBins" dropped, i.e. the
// name a CENT_NOMINAL scan would have written. A TNamed "centMerge" records
// the origin, so the file can be told apart from a direct scan.
//
// Mapping (centrality_4CentBins.h, hiBin edges 0/20/60/100/160):
//   nominal C0 = slices 1-16   (0-80%)
//   nominal C1 = slices 1-2    (0-10%)
//   nominal C2 = slices 3-6    (10-30%)
//   nominal C3 = slices 7-10   (30-50%)
//   nominal C4 = slices 11-16  (50-80%)
//
// C0 is rebuilt as a sum, NOT copied. The scans `continue` on any event with
// getCentBin(hiBin) < 0, so a nominal scan's C0 only sees hiBin < 160 while an
// ultraFine scan's C0 sees hiBin < 180. In PbPb_scan.C, C0 equals the sum of
// all ultraFine slices for every _C family except h_muPtOverJetPt_C0J0 and
// h_mupt_muptrel_C0J0, whose C0J0 is also filled for jets outside every jet pT
// window; for those the sum is the consistent definition, but it will not
// match a direct nominal scan.
//
// Histograms with a hiBin axis (h_hiBin*, h_muptrel_hiBin_J*) have their
// hiBin >= 160 bins zeroed. Other un-indexed histograms that are filled after
// the centrality cut (h_inclMuPt, h_nMu_triggerOn, h_nEventsNoJetTrigSel)
// cannot be split and still include 80-90%; they are copied unchanged.

#include "TFile.h"
#include "TKey.h"
#include "TH1.h"
#include "TH2.h"
#include "TNamed.h"
#include "TString.h"
#include "TSystem.h"
#include <map>
#include <regex>
#include <string>
#include <vector>

namespace {

const int NNom = 5;
int nomSliceLo[NNom] = { 1,  1,  3,  7, 11};
int nomSliceHi[NNom] = {16,  2,  6, 10, 16};
int nomHiBinLo[NNom] = { 0,  0, 20, 60, 100};
int nomHiBinHi[NNom] = {160, 20, 60, 100, 160};
const int nUltraFineSlices = 18;

TString fixTitle(TString t, int lo, int hi)
{
  std::string s = t.Data();
  s = std::regex_replace(s, std::regex("hiBin\\s*\\d+\\s*-\\s*\\d+"),
                         Form("hiBin %d - %d", lo, hi));
  s = std::regex_replace(s, std::regex("\\d+\\s*<\\s*hiBin\\s*<\\s*\\d+"),
                         Form("%d < hiBin < %d", lo, hi));
  return TString(s.c_str());
}

void zeroHiBinAbove(TH1 *h, double hiBinMax, bool hiBinOnY)
{
  TAxis *ax = hiBinOnY ? h->GetYaxis() : h->GetXaxis();
  for(int ib = ax->FindBin(hiBinMax); ib <= ax->GetNbins() + 1; ib++){
    if(hiBinOnY){
      for(int ix = 0; ix <= h->GetNbinsX() + 1; ix++){ h->SetBinContent(ix, ib, 0.); h->SetBinError(ix, ib, 0.); }
    } else {
      h->SetBinContent(ib, 0.); h->SetBinError(ib, 0.);
    }
  }
  h->ResetStats();
}

} // namespace

// classMap (2026-10-09): "" = the nominal classes above. "ATLAS" (C1..C3 = 0-20 /
// 20-50 / 50-80%, C4 = 0-80%), "10pctA" (C1..C4 = 0-10 .. 30-40%) and "10pctB"
// (40-50 .. 70-80%) -- the classes of inclusiveJetsPerZSys_PF.C's slice modes,
// for unfoldClosureTest.C there. Output then ends _cent<classMap>.root.
void mergeUltraFineToNominalCent_response(const char *inName, TString classMap = "")
{
  TString outName = inName;
  if(!outName.Contains("_ultraFineCentBins")){
    printf("ERROR: %s is not an _ultraFineCentBins file\n", inName);
    return;
  }
  outName.ReplaceAll("_ultraFineCentBins", classMap == "" ? "" : "_cent" + classMap);
  if(classMap != ""){
    int lo[4], hi[4];
    if(classMap == "ATLAS")      { int a[4] = {1, 5, 11, 1}, b[4] = {4, 10, 16, 16};  for(int c = 0; c < 4; c++){ lo[c] = a[c]; hi[c] = b[c]; } }
    else if(classMap == "10pctA"){ for(int c = 0; c < 4; c++){ lo[c] = 2*c + 1; hi[c] = 2*c + 2; } }
    else if(classMap == "10pctB"){ for(int c = 0; c < 4; c++){ lo[c] = 2*c + 9; hi[c] = 2*c + 10; } }
    else { printf("ERROR: classMap is \"\", ATLAS, 10pctA or 10pctB\n"); return; }
    for(int c = 0; c < 4; c++){ nomSliceLo[c+1] = lo[c]; nomSliceHi[c+1] = hi[c]; nomHiBinLo[c+1] = 10*(lo[c] - 1); nomHiBinHi[c+1] = 10*hi[c]; }
  }

  TFile *fin = TFile::Open(inName);
  if(!fin || fin->IsZombie()){ printf("ERROR: cannot open %s\n", inName); return; }

  // Guard against a different ultraFine layout (the 16-slice / 0-80% one).
  if(!fin->Get(Form("h_inclGenJetPt_flavor_C%d", nUltraFineSlices)) || fin->Get(Form("h_inclGenJetPt_flavor_C%d", nUltraFineSlices + 1))){
    printf("ERROR: expected exactly %d ultraFine slices (h_inclGenJetPt_flavor_C1..C%d)\n", nUltraFineSlices, nUltraFineSlices);
    return;
  }

  TFile *fout = TFile::Open(outName, "CREATE");
  if(!fout || fout->IsZombie()){ printf("ERROR: cannot create %s (exists?)\n", outName.Data()); return; }

  // A family is anchored on its slice-1 member, and the index may carry a
  // suffix: J<n> / T<n> directly, then "_<word>" (e.g. _C1_distTilt0.3,
  // _C1_muTagged). Before 2026-10-07 only bare _C<n>(J<n>) names were merged
  // and the suffixed ones were copied through unchanged, so e.g. _C2_distTilt0.3
  // in the output was the 5-10% SLICE sitting beside the merged 10-30% _C2.
  const std::regex centRe("^(.*_C)1((?:[JT][0-9]+)?(?:_[A-Za-z].*)?)$");
  const std::regex anyCentRe("^.*_C[0-9]+(?:[JT][0-9]+)?(?:_[A-Za-z].*)?$");
  int nFamilies = 0, nCopied = 0, nZeroed = 0;

  for(auto *obj : *fin->GetListOfKeys()){
    TKey *key = (TKey*)obj;
    std::string name = key->GetName();
    std::smatch m;

    if(std::regex_match(name, m, centRe)){
      // one centrality family: build nominal C0..C4 from slices
      for(int c = 0; c < NNom; c++){
        TH1 *sum = nullptr;
        for(int si = nomSliceLo[c]; si <= nomSliceHi[c]; si++){
          std::string sliceName = m[1].str() + std::to_string(si) + m[2].str();
          TH1 *h = nullptr;
          fin->GetObject(sliceName.c_str(), h);
          if(!h){ printf("ERROR: missing %s -- output is incomplete\n", sliceName.c_str()); fout->Close(); return; }
          if(!sum){
            std::string outHist = m[1].str() + std::to_string(c) + m[2].str();
            sum = (TH1*)h->Clone(outHist.c_str());
            sum->SetDirectory(nullptr);
            sum->SetTitle(fixTitle(h->GetTitle(), nomHiBinLo[c], nomHiBinHi[c]));
          } else {
            sum->Add(h);
          }
        }
        fout->cd();
        sum->Write();
        delete sum;
      }
      nFamilies++;
      continue;
    }
    if(std::regex_match(name, anyCentRe)) continue;   // slices, consumed above

    // un-indexed object: copy, trimming hiBin axes to the nominal range
    TObject *o = key->ReadObj();
    TString n = name.c_str();
    if(o->InheritsFrom("TH1") && n.BeginsWith("h_hiBin")){
      zeroHiBinAbove((TH1*)o, nomHiBinHi[0], false); nZeroed++;
    } else if(o->InheritsFrom("TH2") && n.BeginsWith("h_muptrel_hiBin")){
      zeroHiBinAbove((TH1*)o, nomHiBinHi[0], true); nZeroed++;
    } else {
      nCopied++;
    }
    fout->cd();
    o->Write(key->GetName());
    delete o;
  }

  TNamed note("centMerge",
              Form("%s rebuilt from %s by tools/mergeUltraFineToNominalCent_response.C; "
                   "C0=slices1-16 C1=%d-%d C2=%d-%d C3=%d-%d C4=%d-%d; hiBin axes zeroed >=160; "
                   "h_inclMuPt,h_nMu_triggerOn,h_nEventsNoJetTrigSel still include hiBin 160-180",
                   classMap == "" ? "nominal 4CentBins" : ("classes " + classMap).Data(), gSystem->BaseName(inName),
                   nomSliceLo[1], nomSliceHi[1], nomSliceLo[2], nomSliceHi[2], nomSliceLo[3], nomSliceHi[3], nomSliceLo[4], nomSliceHi[4]));
  fout->cd();
  note.Write();
  fout->Close();
  fin->Close();

  printf("wrote %s\n  %d centrality families, %d hiBin-axis histograms trimmed, %d copied unchanged\n",
         outName.Data(), nFamilies, nZeroed, nCopied);
}
