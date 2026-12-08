// Copy a results file and replace only its CENTRAL VALUES (2026-11-10, user: "keep the same new systematic values and
// just change the central points to the 11-02 ones").
//
// Every object of <uncFile> is copied unchanged (h_sysRel_*, h_statRel_*, h_normRel_*, variations, TNameds), except the
// histograms whose name starts with <prefix> (default "h_nom_"): their bin contents are taken from the same-named
// histogram of <centralFile>, and their bin errors are set to new content x (old error / old content), i.e. the
// RELATIVE statistical error of <uncFile> is kept. A TNamed "centralValuesReplaced" records both sources.
//
// Usage, from tools/:
//   root -l -b -q 'replaceCentralValues.C("<uncFile>", "<centralFile>", "<outFile>")'
#include "TFile.h"
#include "TKey.h"
#include "TH1.h"
#include "TNamed.h"
#include "TString.h"
#include "TSystem.h"

void replaceCentralValues(TString uncFile, TString centralFile, TString outFile, TString prefix = "h_nom_"){
  TFile *fU = TFile::Open(uncFile), *fC = TFile::Open(centralFile);
  if(!fU || fU->IsZombie() || !fC || fC->IsZombie()){ printf("ERROR: an input did not open\n"); return; }
  if(outFile == uncFile || outFile == centralFile){ printf("ERROR: the output must be a new file\n"); return; }
  TFile *fo = TFile::Open(outFile, "RECREATE");
  int nRep = 0, nCopy = 0;
  for(auto o : *fU->GetListOfKeys()){
    TKey *k = (TKey*) o; TObject *obj = k->ReadObj(); const TString n = k->GetName();
    if(n.BeginsWith(prefix) && obj->InheritsFrom(TH1::Class())){
      TH1 *h = (TH1*) obj, *c = (TH1*) fC->Get(n);
      if(!c || c->GetNbinsX() != h->GetNbinsX()){ printf("ERROR: %s missing or on another axis in %s\n", n.Data(), centralFile.Data()); fo->Close(); return; }
      for(int i = 0; i <= h->GetNbinsX() + 1; i++){
        if(fabs(h->GetXaxis()->GetBinLowEdge(i) - c->GetXaxis()->GetBinLowEdge(i)) > 1e-6 && i >= 1){ printf("ERROR: %s bin %d edges differ\n", n.Data(), i); fo->Close(); return; }
        const double v = h->GetBinContent(i), e = h->GetBinError(i), nv = c->GetBinContent(i);
        h->SetBinContent(i, nv); h->SetBinError(i, v != 0. ? fabs(nv*e/v) : c->GetBinError(i));
      }
      nRep++;
    } else nCopy++;
    fo->cd(); obj->Write(n);
  }
  TNamed info("centralValuesReplaced", Form("%s* central values from %s; every uncertainty (relative stat. included) and other object from %s",
                                            prefix.Data(), gSystem->BaseName(centralFile), gSystem->BaseName(uncFile)));
  info.Write(); fo->Close();
  printf("%s: %d histograms with replaced central values, %d objects copied\n", outFile.Data(), nRep, nCopy);
}
