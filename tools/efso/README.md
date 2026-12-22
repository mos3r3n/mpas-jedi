# EFSO with MPAS-JEDI

`mpasjedi_efso.x` runs `oops::EnsembleForecastSensitivity` (mos3r3n/oops,
`feature/efso-4.0.1`). It estimates the impact of every observation assimilated by the
LETKF or GETKF on the error of a short-range forecast (Kalnay et al. 2012). It uses the
solver and observation localization of the assimilation itself, so the impacts belong to
the update that was made.

## Steps

1. **Assimilation.** Run the LETKF/GETKF as usual with `obsdataout`. The obsout files
   then hold `hofx0_<i>` (plus `hofxm0_<k>_<i>` for the GETKF), `EffectiveError0` and
   `EffectiveQC0`. An observer-only run (`driver.run as observer only: true`) also works.
2. **Forecasts.**
   - Method `preemptive` (recommended): the background members run on to the
     verification time. For the 6-h error at 06 UTC, that means 12-h forecasts from the
     18 UTC members.
   - Method `ensemble` (LETKF only): forecasts from the analysis members, plus the
     forecast from the analysis mean (`efso.forecast.from analysis`). With RTPP/RTPS this
     method overestimates the impacts.
3. **Norm.** The total-energy norm (Ehrendorfer et al. 1999) is computed by EFSO itself
   from the geometry (cell areas) and the layer masses (pressure thickness):
   ```yaml
   norm:
     total energy:
       reference temperature: 280.0    # K
       reference pressure: 1.0e5       # Pa
       moist weight: 1.0               # 0: dry norm
       region: [-5, 10, 95, 110]       # optional [S, N, W, E] degrees
       top pressure: 10000.0           # optional, Pa: layers above get no weight
       # pressure variable: air_pressure, pressure state: {...} (default: the
       # verification file, read with air_pressure only)
   ```
   The terms are KE (winds), PE (temperature and surface pressure) and ME (moisture), in
   J/kg; `norm.terms` overrides them. Alternatively write the weights to a file with
   `make_mpas_energy_weights.py` and give `norm.weights` (the same formula):
   ```
   python tools/efso/make_mpas_energy_weights.py --template <an increment written by
       MPAS-JEDI> --grid <invariant> --state <background mean> \
       --map <u name>=u <v name>=v <T name>=T <q name>=q <ps name>=ps --out energy_weights.nc
   ```
4. **EFSO.** Run `mpasjedi_efso.x efso.yaml` (see `efso.yaml`). The `efso` section has
   the sub-sections `forecast`, `verification`, `norm`, `moving localization` and
   `output`; unknown keys are refused.
5. **Results.** The log gives a line per obs space (total impact per term, percentage
   beneficial), and per term `EFSO <term>: sum of impacts …, actual change …`.
   - With `preemptive` and no moving localization, the sum and the actual change of the
     preemptive forecast agree to rounding. If they don't, the forecast ensemble or the
     localization does not match the assimilation.
   - With `forecast.from analysis` (the real forecast from the analysis mean) the log adds
     its actual change and the ratio of the sum of the impacts to it: close to 1 when the
     preemptive (linear, localized) forecast stands for the real one at this lead time.
   - With `moving localization` the log gives the mean and largest displacement of the
     localization centres. The obs `halo size` must cover the localization radius plus the
     largest displacement, or observations upstream are missed.
   - The obsdataout files hold `EFSO_<term>` and `EFSO_total` for each observation:
     negative values mean the observation reduced the error. MPAS-STAT's
     `mpas-stat-efso-plot` can map and summarise them.

## Consistency with the DA

- EnKF bias correction (`obs bias.enkf bc`): the innovations and R* are those of the update,
  as in the DA, with the predictors the DA kept (`EnKFBCPredictorPrior<k>` of its obsout
  files). The DA's `obs bias.output file` is not rewritten.
- `driver.update obs config with geometry info` (default true) sets the Halo patch of each
  task as in the DA.
- The preemptive forecast itself, without the impacts, is `mpasjedi_preemptive.x`
  (`tools/preemptive`).

## Limits

- Any observation distribution works, the DA's `Halo` included: each task sums the
  contributions of its grid points, and the partial sums of an observation held by several
  tasks are added up on its owner (ioda's location ids and patch flags), so each impact is
  counted once.
- With `sparse localization` (and `local observation selection`) the impacts use exactly
  the local observations of the update.
- Not with `hybrid`, `scale dependent localization`, `lpf`, `cross validation` or
  `driver.use control member`.
- Moving localization (Ota et al. 2013): the forecast error at a grid point is
  attributed to the observations local to its upstream point (factor x wind x lead time,
  wind of the forecast from the background mean; for column solvers such as the GETKF the
  mean wind of the column, or `level`). It needs `sparse localization: true`. The impacts
  then no longer add up exactly to the change.
- For the GETKF, the forecast of a modulated perturbation is taken as the modulated
  forecast perturbation: the vertical modes are assumed not to change in time.
- Tested on the L95 toy model (oops tests `oops_l95_efso_*`), not yet on MPAS.
