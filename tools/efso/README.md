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
     forecast from the analysis mean (`efso.analysis forecast`). With RTPP/RTPS this
     method overestimates the impacts.
3. **Weights.** Write the total-energy weights as an increment file:
   ```
   python tools/efso/make_mpas_energy_weights.py --template <an increment written by
       MPAS-JEDI> --grid <invariant> --state <background mean> \
       --map <u name>=u <v name>=v <T name>=T <q name>=q <ps name>=ps --out energy_weights.nc
   ```
   Options: `--region S N W E` for a target area, `--top-hpa` to ignore the levels
   above a pressure, `--moist-weight 0` for a dry norm.
4. **EFSO.** Run `mpasjedi_efso.x efso.yaml` (see `efso.yaml`).
5. **Results.** The log gives a line per obs space (total impact per term, percentage
   beneficial), and per term `EFSO <term>: sum of impacts …, actual change …`.
   - With `preemptive` the sum and the actual change agree to rounding. If they don't,
     the forecast ensemble or the localization does not match the assimilation.
   - The obsdataout files hold `EFSO_<term>` and `EFSO_total` for each observation:
     negative values mean the observation reduced the error. MPAS-STAT's
     `mpas-stat-efso-plot` can map and summarise them.

## Limits

- Any observation distribution works, the DA's `Halo` included: each task sums the
  contributions of its grid points, and the partial sums of an observation held by several
  tasks are added up on its owner (ioda's location ids and patch flags), so each impact is
  counted once.
- With `sparse localization` (and `local observation selection`) the impacts use exactly
  the local observations of the update.
- Not with `hybrid`, `scale dependent localization`, `lpf`, `cross validation` or
  `driver.use control member`.
- For the GETKF, the forecast of a modulated perturbation is taken as the modulated
  forecast perturbation: the vertical modes are assumed not to change in time.
- Tested on the L95 toy model (oops tests `oops_l95_efso_*`), not yet on MPAS.
