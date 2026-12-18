# Genesis PWR spent-fuel database: decay heat and I-129

This database gives the decay heat and the I-129 inventory of PWR spent fuel
as a function of cooling time. It covers 100 OpenMC depletion calculations,
each identified by its initial enrichment (IE) and discharge burnup (BU). It
was produced for the Genesis spent-fuel (SNF) project at MIT.

| | |
|---|---|
| Samples | 100, Latin hypercube in (IE, BU), random seed 2026 |
| Initial enrichment | 3.01–6.98 wt% U-235 in U (sampled range 3–7) |
| Discharge burnup | 30.29–59.97 MWd/kgHM (sampled range 30–60) |
| Cooling times | 41 points: 0 (discharge), then 0.1 y to 100,000 y |
| Outputs | decay heat (W/tHM, W/assembly), I-129 (g/tHM, g/assembly) |

Every sample has a different enrichment (100 distinct IE values), so each
sample is a separate depletion calculation.

## Files

```
data/
  samples.csv                          one row per sample: IE, BU, k-eff at discharge, ...
  pwr_decay_heat_I129_long.csv         all outputs, one row per (sample, cooling time)
  pwr_decay_heat_W_per_tHM.csv         wide table: one row per sample, one column per cooling time
  pwr_decay_heat_W_per_assembly.csv    wide table
  pwr_I129_g_per_tHM.csv               wide table
  pwr_I129_g_per_assembly.csv          wide table
scripts/
  example_usage.py                     reading, look-up and a fitted interpolation in (IE, BU)
  build_pwr_database.py                how the CSV files were made from the OpenMC outputs
```

In every table the rows are sorted by initial enrichment, then by burnup.

### Column definitions

| Column | Unit | Meaning |
|---|---|---|
| `IE_wt_pct_U235` | wt% | initial enrichment, U-235 mass fraction in uranium |
| `BU_MWd_per_kgHM` | MWd/kgHM | discharge burnup |
| `sample` | – | sample ID (S0001–S0100, in the order of the Latin hypercube) |
| `cooling_time_y` | year | time after discharge (0 = at discharge) |
| `decay_heat_W_per_tHM` | W/tHM | decay heat per metric tonne of initial heavy metal |
| `decay_heat_W_per_assembly` | W | decay heat of one assembly (0.46 tHM) |
| `I129_g_per_tHM` | g/tHM | I-129 mass per tonne of initial heavy metal |
| `I129_g_per_assembly` | g | I-129 mass in one assembly (0.46 tHM) |
| `keff_discharge` | – | k-infinity of the pin cell at discharge (`samples.csv`) |
| `specific_power_W_per_gHM` | W/gHM | power during irradiation (`samples.csv`) |
| `tHM_per_assembly` | tHM | heavy-metal mass assumed per assembly (`samples.csv`) |

In the wide tables, the columns after `IE_wt_pct_U235`, `BU_MWd_per_kgHM` and
`sample` are the cooling times in years: `0, 0.1, 0.25, ..., 100000`.

## Quick start

```python
import pandas as pd

dh = pd.read_csv("data/pwr_decay_heat_W_per_assembly.csv",
                 index_col=["IE_wt_pct_U235", "BU_MWd_per_kgHM", "sample"])
dh["10"]                        # decay heat at 10 y for all 100 samples
dh.loc[(3.01, 40.42)]           # all cooling times for IE 3.01 wt%, BU 40.42 MWd/kgHM
```

`python scripts/example_usage.py` shows more. It needs numpy and pandas, and
includes an estimate at an (IE, BU) pair that was not sampled. The estimate
uses a quadratic least-squares fit of ln(value) in (BU, IE) at each cooling
time. In leave-one-out tests of this fit on the 100 samples, the decay-heat
error was ≤ 0.54 % rms and the I-129 error was ≤ 0.30 % rms.

## Value ranges (100 samples)

| Cooling time | Decay heat (W/assembly) | I-129 (g/tHM) |
|---|---|---|
| 1 y | 4,400–8,323 | 125–299 |
| 10 y | 487–1,228 | 125–299 |
| 100 y | 111–265 | 125–299 |
| 1,000 y | 19.9–39.2 | 125–299 |
| 100,000 y | 0.54–0.88 | 124–298 |

Burnup explains at least 89 % of the decay-heat variance across the samples
at every cooling time from 0.1 y to 20,000 y. At a fixed burnup, a lower
enrichment gives a higher decay heat (about 3 % lower per +1 wt% IE at 10–100
y). The I-129 mass is almost constant after discharge (half-life 1.6×10⁷ y).
It grows by 0.6–1.1 % in the first year as the short-lived precursors decay.

## Model and method

- **Code:** OpenMC 0.16.0, coupled transport and depletion
  (`CoupledOperator`, CE/CM predictor-corrector integrator).
- **Nuclear data:** ENDF/B-VIII.0 (OpenMC `lib80x` HDF5 library), with the
  depletion chain `chain_endfb80_pwr.xml` and thermal (0.0253 eV) fission yields.
- **Model:** the AP1000-type PWR fuel pin cell (UO₂ fuel, Zircaloy cladding,
  borated water, reflective boundaries) from the R2R4SNF reference models.
  Only the fuel is depleted. The enrichment is applied with OpenMC's
  enriched-uranium vector (U-234, U-235, U-236, U-238).
- **Irradiation:** constant specific power of 39.25 W/gHM without shutdowns.
  The first 112 days use short steps (Xe/Sm build-up), followed by steps of
  2 MWd/kgHM, with the last step ending exactly at the discharge burnup.
- **Transport:** 5,000 particles × 110 batches (10 inactive) at every
  depletion step.
- **Cooling:** the discharged fuel is decayed with the chain decay data
  (CRAM). The decay heat is the total from all nuclides of the fuel in the
  depletion chain.
- **Assembly values:** per-tHM value × 0.46 tHM per assembly.

The values are point results from one Monte Carlo run per sample. No
statistical uncertainty is attached. The burnup–enrichment sampling, not the
Monte Carlo noise, dominates the spread across samples.

## Limits

- Valid for UO₂ PWR fuel with 3–7 wt% enrichment and 30–60 MWd/kgHM burnup.
  Extrapolating beyond these ranges is not supported by the data.
- The model is a single pin cell. Assembly-level effects (burnable absorbers,
  control rods, spectral history) are not included, nor is the activation of
  cladding, structures or coolant.
- Constant-power irradiation without reloads: the power history of a real
  assembly will change the short-cooled (< about 5 y) decay heat.

## Contact

Jiankai Yu (jiankai@mit.edu)
