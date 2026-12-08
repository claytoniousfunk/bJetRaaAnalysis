import os
import sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../..')))
from myProcesses.condor.scan_condor import submitScan

# The three pp inclusive-jet legs of the trigger stitch (MinBias, HighEGJet Jet80, HighEGJet Jet100) in one go
# (2026-12-08, user: pp cross section at |eta| < 2.0 against CMS HIN-18-014).
#
# Each leg is pp_scan.C's 2nd argument (sample 1 / 2 / 3), which overrides the dataset and jet-trigger flags of
# config_pp.h; every other flag, including jetEtaMaxOverride, is the config's. Each leg gets its own job directory
# and its own output directory (the scan names them from the flags, so the Jet80 and Jet100 outputs differ).
#
# Run from src/scanning/pp/:
#     python3 condor_pp_jetScans.py                     all three
#     python3 condor_pp_jetScans.py MinBias Jet100      a subset
#     python3 condor_pp_jetScans.py --trial             one job per leg (njobs_max = 1)
#     python3 condor_pp_jetScans.py --dry               write the job files, do not submit
#
# config_pp.h is read when EACH JOB STARTS, so leave it alone until every job has finished.
exe = 'pp_scan.C'

legs = {'MinBias': 1, 'Jet80': 2, 'Jet100': 3}

args = sys.argv[1:]
trial = '--trial' in args
dry = '--dry' in args
chosen = [a for a in args if not a.startswith('--')]
for a in chosen:
    if a not in legs:
        raise SystemExit('usage: condor_pp_jetScans.py [MinBias] [Jet80] [Jet100] [--trial] [--dry]')
if not chosen:
    chosen = list(legs)

# one date for every leg, even if the submission runs past midnight
if not os.environ.get('SCAN_DATE'):
    import time
    os.environ['SCAN_DATE'] = '{0.tm_year}-{0.tm_mon}-{0.tm_mday}'.format(time.localtime())

for leg in chosen:
    print(f'\n===== {leg} (pp_scan sample {legs[leg]}) =====')
    submitScan(exe,
        f'pp_scan_{leg}',          # job directory; Jet80 and Jet100 share an input list, so name them here
        time_flavour = 'workday',  # 8h
        nsplit = 5,                # input files per condor job
        njobs_max = 1 if trial else None,
        auto_submit = not dry,
        macro_args = f', {legs[leg]}'
    )
