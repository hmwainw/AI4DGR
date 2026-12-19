"""Make one folder per PWR sample: OpenMC input deck + decay heat / I-129 CSV.

Usage: python build_case_folders.py MATRIX_DIR DB_DIR
  MATRIX_DIR  matrix_engaging (depletion/<Ref_PWR_IE..>/, matrix_summary.csv)
  DB_DIR      PWR_SNF_database (data/samples.csv, data/pwr_decay_heat_I129_long.csv)
"""
import json
import shutil
import sys
from pathlib import Path

import pandas as pd

src, db = Path(sys.argv[1]), Path(sys.argv[2])
samples = pd.read_csv(db / 'data' / 'samples.csv')
long = pd.read_csv(db / 'data' / 'pwr_decay_heat_I129_long.csv')
deps = {round(json.load(open(d / 'schedule.json'))['ie'], 6): d
        for d in (src / 'depletion').iterdir() if (d / 'schedule.json').exists()}

cases = db / 'cases'
cases.mkdir(exist_ok=False)
index = []
for s in samples.itertuples(index=False):
    ie, bu = s.IE_wt_pct_U235, s.BU_MWd_per_kgHM
    d = deps[round(ie, 6)]
    sch = json.load(open(d / 'schedule.json'))
    assert sch['reactor'] == 'Ref_PWR'
    assert abs(sch['step_bu'][-1] - bu) < 1e-6, (d, sch['step_bu'][-1], bu)
    name = f'IE{ie:.2f}_BU{bu:.2f}'
    c = cases / name
    c.mkdir()
    for f in ('geometry.xml', 'materials.xml', 'settings.xml', 'keff.csv'):
        shutil.copyfile(d / f, c / f)
    json.dump({
        'description': 'OpenMC depletion schedule: openmc.deplete.CoupledOperator '
                       '+ CECMIntegrator(operator, timesteps, power=power)',
        'timesteps': sch['timesteps'],
        'timestep_units': 'MWd/kg (burnup increment of each step)',
        'power': sch['power'],
        'power_units': 'W for the 1 cm tall pin cell (39.25 W/gHM)',
        'burnup_after_step_MWd_per_kgHM': sch['step_bu'],
        'integrator': 'CECM',
        'reaction_rate_mode': 'hybrid: flux (CCFE-709 groups) + direct tallies '
                              'of fission and (n,gamma) for 39 nuclides',
        'fission_yields': 'thermal (0.0253 eV)',
        'chain': Path(sch['chain']).name,
        'cross_sections': 'ENDF/B-VIII.0, OpenMC lib80x HDF5 library',
        'particles': sch['particles'], 'batches': sch['batches'],
        'inactive': sch['inactive'],
    }, open(c / 'depletion_schedule.json', 'w'), indent=1)
    json.dump({'sample': s.sample, 'reactor': 'Ref_PWR (AP1000-type pin cell)',
               'IE_wt_pct_U235': ie, 'BU_MWd_per_kgHM': bu,
               'keff_discharge': s.keff_discharge,
               'specific_power_W_per_gHM': s.specific_power_W_per_gHM,
               'tHM_per_assembly': s.tHM_per_assembly},
              open(c / 'case.json', 'w'), indent=1)
    t = long[long['sample'] == s.sample].sort_values('cooling_time_y')
    assert len(t) == 41
    t[['cooling_time_y', 'decay_heat_W_per_tHM', 'decay_heat_W_per_assembly',
       'I129_g_per_tHM', 'I129_g_per_assembly']].to_csv(
        c / 'decay_heat_I129.csv', index=False, float_format='%.6g')
    index.append({'case_folder': f'cases/{name}', 'sample': s.sample,
                  'IE_wt_pct_U235': ie, 'BU_MWd_per_kgHM': bu,
                  'depletion_dir': str(d)})
pd.DataFrame(index).to_csv(db.parent / 'case_folder_map.csv', index=False)
print(len(index), 'case folders in', cases)
