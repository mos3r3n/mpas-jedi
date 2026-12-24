# Preemptive forecast with MPAS-JEDI

`mpasjedi_preemptive.x` runs `oops::PreemptiveForecast` (mos3r3n/oops,
`feature/efso-4.0.1`). It applies the LETKF/GETKF update of an analysis to forecasts that
started from the background members (Kalnay et al. 2007; Hotta et al. 2017):

    x_f^a(i) = mean(x_f^b) + X_f^b W(i)

where W(i) are the local weights the assimilation computed from the observations at the
analysis time. To first order this is the ensemble of forecasts from the analysis members,
obtained without running them.

## Uses

- **Forecast update.** The hourly cycle can have the forecast from the new analysis as soon
  as the analysis is done, from the forecasts it already has.
- **No-cost smoother.** Background members at a time before the analysis time give the
  smoothed analysis there.
- **Proactive QC** (Hotta et al. 2017). Together with EFSO (`mpasjedi_efso.x`): find the
  observations that made the forecast worse, reject them and assimilate again.
- **Checks.** Lead time 0 gives the analysis itself; with `from analysis` the log tells how
  far the preemptive forecast is from the real forecast from the analysis mean.

## Steps

1. **Assimilation.** Run the LETKF/GETKF as usual with `obsdataout`. The obsout files then
   hold `hofx0_<i>` (plus `hofxm0_<k>_<i>` for the GETKF), `EffectiveError0` and
   `EffectiveQC0`.
2. **Forecasts.** Run the background members on to the times wanted (they are often already
   there: the next cycle's background is such a forecast).
3. **Preemptive forecast.** Run `mpasjedi_preemptive.x preemptive.yaml` (see
   `preemptive.yaml`). Copy `geometry`, `time window`, `background`, `increment variables`,
   `observations`, `local ensemble DA` and `driver` from the DA YAML of the cycle. Change
   only `obsdatain` (the DA's obsout files) and `obsdataout` (new files). The `preemptive`
   section lists the forecasts; each one has:
   - `ensemble`: the forecasts from the background members (as many as the background; they
     may have several times);
   - `output.mean`, `output.members`: optional, written like the DA's analysis;
   - `verification`: optional state to verify against;
   - `from analysis`: optional real forecast from the analysis mean.

## What it does

- The weights are those of the DA: the same solver, localization (also `sparse
  localization` and `local observation selection`), multiplicative inflation, RTPP/RTPS and
  EnKF bias correction (innovations and R*).
- EnKF bias correction: the predictors are those the DA kept for its update
  (`EnKFBCPredictorPrior<k>` in its obsout files: background mean state, or control member),
  not `EnKFBCPredictor<k>`, which holds the last H(x) of the DA run (posterior observer or last
  member). The posterior coefficients are not written: the DA's `obs bias.output file` is not
  overwritten.
- H(x) is read from the obsout files, stored in single precision: at lead time 0 the result
  equals the DA analysis to about 1e-6 relative (bit for bit when H(x) is recomputed,
  `driver.read HX from disk: false`).
- The members of each forecast ensemble must be in the order of the background members
  (member i is the run of background member i); this cannot be checked.
- Each forecast in the list repeats the computation of the weights (cost of one DA update
  each).
- RTPP/RTPS act on the forecast perturbations as on the background perturbations in the DA:
  the posterior spread is relaxed towards the forecast spread.
- With `increment variables` that differ from the state variables, as in MPAS-JEDI (u on the
  edges, theta, rho), each member gets the change of its perturbation in the increment
  variables, the other variables keep their forecast values. This is what the DA does to
  the background.
- With `verification` and `from analysis`, the log gives per increment variable
  `1/2|error|^2` of the forecast from the background, of the preemptive forecast and of the
  real forecast, and `|preemptive - real| / |real - forecast from the background|`. The
  values are not weighted: compare one variable's values with each other, not across
  variables. For an energy norm and the contribution of each observation use EFSO.

## Flow-dependent localization (`localization: flow`)

After Brook, Bishop and Protat (2026, arXiv:2611.34977), a variant of SENCORP (Bishop and
Hodyss 2007, 2009); the same method as `localization: flow` in MPAS-STAT
(`mpas-stat-preempt`), which this implementation reproduces to single precision.

```yaml
preemptive:
  localization: flow
  flow:
    smoothing scale: 100.          # km, members and H(x); 0: none
    smoothing epsilon: 0.01        # fades the update where the smoothed spread is small
    observation vertical std: 0.   # H(x) smoothing in the vertical coordinate; 0: horizontal
    observation vertical log: false
    influence: 1.                  # observation errors / influence, (0, 1]
    rtbf: 0.                       # relaxation of the whole update to the forecast
    mean only: false
  forecasts: [...]
```

- The localized covariance between any two values, at the observation time or at the forecast
  time, is `sqrt(s s^T) o (W W^T)^3`: `s` the raw ensemble variance, `W` the members smoothed
  in space and normalized to unit variance. `W` comes from the H(x) at the observation time
  and from the forecast at each forecast time, so the localization moves and deforms with the
  flow: no cutoff, wind or advection factor.
- It is the covariance of a modulated ensemble, the products of three smoothed members:
  N(N+1)(N+2)/6 of them (30 members: 4,960; 40: 11,480). One gain-form ETKF (Bishop, Whitaker
  and Lei 2017) for all observations together gives coefficients that update the N members at
  every grid point. The eigenproblem has the size of the modulated ensemble or of the number
  of observations, whichever is smaller; in the modulated-ensemble space every task holds an
  M x M matrix (30 members: 200 MB per task).
- Smoothing: the mesh values (level by level, each increment variable) are averaged on
  quasi-uniform points `smoothing scale` apart and interpolated back; the H(x) are averaged
  over the observations of the same obs space and variable within 3 kernel standard deviations
  (0.72 `smoothing scale`). The paper smooths a gridded radar field with a discrete cosine
  transform, which does not apply to the MPAS mesh.
- With a Halo obs distribution, the H(x) smoothing uses the observations of the task and its
  halo: the halo should exceed the patch by 3 x 0.72 `smoothing scale` (warned otherwise).
  On several tasks, distributions other than `Halo` and `InefficientDistribution` (e.g. the
  default RoundRobin) are refused. At most 48 members (20,000 modulated members).
- Mesh cells all weigh the same in the smoothing (MPAS-STAT weighs them by `areaCell`): the
  same on a quasi-uniform mesh, not on a variable-resolution one.
- The vertical coordinate of the H(x) smoothing is the one of the obs space's UFO `Vertical
  localization` (add one to `obs localizations`; its factors are not used in this mode). Without
  it, the H(x) of one variable at all heights are averaged together: give one to conventional
  profiles (sondes, aircraft, GNSS-RO). Different channels or variables are never mixed.
- From the DA: the observations, H(x), QC, errors and EnKF bias correction, and the posterior
  inflation (RTPP/RTPS). Not applied: its localization, prior multiplicative inflation and
  adaptive inflation. Needs `iterator dimension: 2` (columns of the same layout).
- The log gives the fit to the observations before and after the update, normalized by the
  errors, and the spread: compare `after` with the O-A of the DA.

## Limits

- Not with `driver.use control member` (the dual-resolution control): the members are
  centred on their own mean.
- The update is linear; with `localization: distance` it uses the localization at the
  analysis time and the error grows with the lead time (L95 3-h forecast: 12 % of the
  change). Moving localization is used only by EFSO; `localization: flow` moves with the
  flow by construction.
- Only the deterministic LETKF and GETKF; not with `hybrid`, `scale dependent localization`,
  `lpf` or `cross validation` (refused at start).

## Tests (oops, Lorenz 95)

- `oops_assimilation_preemptive_flow(_1pe)`: the flow-dependent update against the explicit
  Kalman formulas (mean and square-root perturbation update) in both eigenproblems, the mesh
  and H(x) smoothers, and the same results on 1 and 4 tasks.
- `oops_l95_preemptive_flow`: 3-h preemptive forecast with `localization: flow`.
- mpas-jedi `preemptive_lgetkf_flow`: as `preemptive_lgetkf`, with `localization: flow`.

- `oops_l95_preemptive_letkf0_compare`, `oops_l95_preemptive_getkf0_compare`: at lead time
  0 the LETKF and GETKF members and mean are identical to the files of the DA.
- `oops_l95_preemptive_enkfbc0_compare`: lead time 0 with EnKF bias correction and H(x),
  QC, obs errors and predictors read from the DA's obs files: the DA's analysis to 1e-5.
- `oops_l95_preemptive_letkf`: 3-h preemptive forecast; its change of the error equals the
  "actual change" of EFSO (-19.7686); 12 % from the real forecast from the analysis mean;
  a second update with the same solver gives the same result as a run on its own.
