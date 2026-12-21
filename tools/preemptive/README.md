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

## Limits

- Not with `driver.use control member` (the dual-resolution control): the members are
  centred on their own mean.
- The update is linear and uses the localization at the analysis time; the error grows with
  the lead time (L95 3-h forecast: 12 % of the change). Moving localization is used only by
  EFSO.
- Only the deterministic LETKF and GETKF; not with `hybrid`, `scale dependent localization`,
  `lpf` or `cross validation` (refused at start).

## Tests (oops, Lorenz 95)

- `oops_l95_preemptive_letkf0_compare`, `oops_l95_preemptive_getkf0_compare`: at lead time
  0 the LETKF and GETKF members and mean are identical to the files of the DA.
- `oops_l95_preemptive_enkfbc0_compare`: lead time 0 with EnKF bias correction and H(x),
  QC, obs errors and predictors read from the DA's obs files: the DA's analysis to 1e-5.
- `oops_l95_preemptive_letkf`: 3-h preemptive forecast; its change of the error equals the
  "actual change" of EFSO (-19.7686); 12 % from the real forecast from the analysis mean;
  a second update with the same solver gives the same result as a run on its own.
