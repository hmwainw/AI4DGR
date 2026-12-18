"""Examples for the Genesis PWR SNF database.

Run from the PWR_SNF_database folder:  python scripts/example_usage.py
Needs numpy and pandas.
"""
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent.parent / 'data'

# 1) Wide table: one row per sample, one column per cooling time (years)
dh = pd.read_csv(DATA / 'pwr_decay_heat_W_per_assembly.csv',
                 index_col=['IE_wt_pct_U235', 'BU_MWd_per_kgHM', 'sample'])
times = dh.columns.astype(float).to_numpy()
print(f'{len(dh)} samples x {len(times)} cooling times '
      f'({times.min():g}-{times.max():g} y)')

# 2) One sample, looked up by its initial enrichment and burnup
ie, bu = dh.index[0][:2]
print(f'\nIE = {ie} wt%, BU = {bu} MWd/kgHM, decay heat (W/assembly):')
print(dh.xs((ie, bu), level=(0, 1)).iloc[0][['1', '10', '100', '1000']])

# 3) Long table: filter with ordinary pandas queries
lt = pd.read_csv(DATA / 'pwr_decay_heat_I129_long.csv')
s = lt[lt.cooling_time_y == 10.0]
print('\n10 y cooling, all samples:')
print(s[['decay_heat_W_per_assembly', 'I129_g_per_tHM']].describe()
      .loc[['mean', 'std', 'min', 'max']])


# 4) Estimate a quantity at an (IE, BU) that was not sampled: least-squares
#    fit of ln(value) with a full quadratic in (BU, IE), one fit per cooling
#    time. Stay inside the sampled ranges (IE 3-7 wt%, BU 30-60 MWd/kgHM).
def quadratic_fit(table):
    x = table.index.to_frame(index=False)
    a = np.column_stack(_terms(x.BU_MWd_per_kgHM.to_numpy(),
                               x.IE_wt_pct_U235.to_numpy()))
    coef, *_ = np.linalg.lstsq(a, np.log(table.to_numpy()), rcond=None)
    return coef                                   # shape (6, n_times)


def _terms(bu, ie):
    return [np.ones_like(bu), bu, ie, bu * bu, bu * ie, ie * ie]


def predict(coef, bu, ie, t):
    row = np.array(_terms(np.float64(bu), np.float64(ie)))
    ln_y = row @ coef                             # value at every table time
    return np.exp(np.interp(np.log10(t), np.log10(times[1:]), ln_y[1:]))


coef_dh = quadratic_fit(dh)
coef_i = quadratic_fit(pd.read_csv(DATA / 'pwr_I129_g_per_tHM.csv',
                                   index_col=[0, 1, 2]))
print('\nfit, IE = 4.5 wt%, BU = 50 MWd/kgHM:')
for t in [5, 10, 40, 100, 1000]:
    print(f'  t = {t:6g} y  decay heat = {predict(coef_dh, 50, 4.5, t):8.1f} '
          f'W/assembly   I-129 = {predict(coef_i, 50, 4.5, t):6.1f} g/tHM')
