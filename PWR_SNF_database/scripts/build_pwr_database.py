"""Build the Genesis PWR SNF database (100 OpenMC samples) as CSV files.

Source: matrix_engaging/matrix_summary.csv (run_case_matrix.py), cross-checked
against the per-case R2R4SNF-style tables
cases/<case>/r2r_postprocessing/reactor_simulation/summary/decay_heat_I129_<case>.csv

Usage: python build_pwr_database.py MATRIX_DIR OUT_DIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

src = Path(sys.argv[1])
out = Path(sys.argv[2])
(out / 'data').mkdir(parents=True, exist_ok=False)

ms = pd.read_csv(src / 'matrix_summary.csv')
ms['cooling_y'] = ms['cooling_y'].round(6)
assert ms['sample'].nunique() == 100, ms['sample'].nunique()
assert len(ms) == 100 * ms['cooling_y'].nunique()

# ---- cross-check against the per-case r2r tables -------------------------
worst = {'dh': 0.0, 'i129': 0.0}
for case, g in ms.groupby('case'):
    f = (src / 'cases' / case / 'r2r_postprocessing' / 'reactor_simulation' /
         'summary' / f'decay_heat_I129_{case}.csv')
    r = pd.read_csv(f)
    r['t'] = r['Cooling time (y)'].round(6)
    m = g.set_index('cooling_y').join(r.set_index('t'), how='inner')
    assert len(m) == len(g), (case, len(m), len(g))
    worst['dh'] = max(worst['dh'], float(np.max(np.abs(
        m['Decay heat (W/tHM)'] / m['decay_heat_W_per_tHM'] - 1))))
    worst['i129'] = max(worst['i129'], float(np.max(np.abs(
        m['I129 (g/tHM)'] / m['I129_g_per_tHM'] - 1))))
print('max rel. diff matrix_summary vs r2r tables:', worst)

# ---- tables ----------------------------------------------------------------
tHM = ms['tHM_per_assembly'].iloc[0]
assert (ms['tHM_per_assembly'] == tHM).all()
ms['I129_g_per_assembly'] = ms['I129_g_per_tHM'] * tHM

samples = (ms.groupby('sample', as_index=False)
             .first()[['sample', 'IE', 'BU', 'keff_discharge',
                       'specific_power_W_per_gHM', 'tHM_per_assembly']]
             .rename(columns={'IE': 'IE_wt_pct_U235',
                              'BU': 'BU_MWd_per_kgHM'})
             .sort_values(['IE_wt_pct_U235', 'BU_MWd_per_kgHM'])
             .reset_index(drop=True))
order = samples['sample'].tolist()
samples.to_csv(out / 'data' / 'samples.csv', index=False, float_format='%.6g')

key = ['IE_wt_pct_U235', 'BU_MWd_per_kgHM', 'sample']
long = ms.rename(columns={'IE': key[0], 'BU': key[1],
                          'cooling_y': 'cooling_time_y'})
long['sample'] = pd.Categorical(long['sample'], order, ordered=True)
long = long.sort_values(['sample', 'cooling_time_y'])
cols = key + ['cooling_time_y', 'decay_heat_W_per_tHM',
              'decay_heat_W_per_assembly', 'I129_g_per_tHM',
              'I129_g_per_assembly']
long[cols].to_csv(out / 'data' / 'pwr_decay_heat_I129_long.csv', index=False,
                  float_format='%.6g')

for q in ['decay_heat_W_per_tHM', 'decay_heat_W_per_assembly',
          'I129_g_per_tHM', 'I129_g_per_assembly']:
    w = long.pivot_table(index=key, columns='cooling_time_y', values=q,
                         observed=True)
    w = w.reindex(pd.MultiIndex.from_frame(samples[key[:2] + ['sample']]
                                           [key]))
    w.columns = [f'{c:g}' for c in w.columns]
    assert not w.isna().any().any()
    w.to_csv(out / 'data' / f'pwr_{q}.csv', float_format='%.6g')

print('samples', len(samples), 'cooling times', ms['cooling_y'].nunique())
print('IE', samples.iloc[:, 1].min(), samples.iloc[:, 1].max(),
      'BU', samples.iloc[:, 2].min(), samples.iloc[:, 2].max())
print('keff', samples['keff_discharge'].min(), samples['keff_discharge'].max(),
      'sp', samples['specific_power_W_per_gHM'].unique()[:5])
print(sorted(ms['cooling_y'].unique()))
for t in [0, 1, 10, 100, 1000, 100000]:
    s = long[long.cooling_time_y == t]
    print(t, s.decay_heat_W_per_assembly.min(), s.decay_heat_W_per_assembly.max(),
          s.I129_g_per_tHM.min(), s.I129_g_per_tHM.max())
