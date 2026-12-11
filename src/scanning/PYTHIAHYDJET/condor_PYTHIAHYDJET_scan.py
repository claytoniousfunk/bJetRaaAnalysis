import os
import sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../..')))
from myProcesses.condor.scan_condor import submitScan

# input list is whatever the macro's sample flags select (set them in its config
# header); the submit script asks the macro, so there is nothing to match here
exe = 'PYTHIAHYDJET_scan.C'
jobname = None   # default: <macro>_<list name>; set a string to override
# pThat cut passed to each job (PYTHIAHYDJET_scan argument 3); None = pthatcut from
# common.h (15). 30 matches the template scans (2026-10-24, CSVv2 DiJet scan). The
# output name carries _pThat-<cut>, so it does not overwrite the other scans.
# 2026-12-11: 15 = the sample's own generation threshold, for a pThat > 15 PbPb pseudo-data
# set of the b-jet chain MC closure (the pThat > 30 pseudo-data have a harder pThat
# threshold than the pThat > 15 responses). Plain PF DiJet (config_PYTHIAHYDJET.h:
# doDiJetSample, requireCaloJetMatch false) with the CSVv2 maps. Set back to 30 for the
# nominal template scan.
pThatMin = 15.

submitScan(exe, jobname,
	time_flavour = 'workday',  # 8h
	nsplit = 5,                # input files per condor job
	njobs_max = None,          # e.g. 1 for a trial run
	auto_submit = True,
	macro_args = '' if pThatMin is None else f', 0, {pThatMin}'   # sample 0 = config flags
)
