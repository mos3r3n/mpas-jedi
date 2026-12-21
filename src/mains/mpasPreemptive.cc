/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "oops/runs/PreemptiveForecast.h"
#include "oops/runs/Run.h"

#include "ufo/instantiateObsFilterFactory.h"
#include "ufo/instantiateObsLocFactory.h"
#include "ufo/ObsTraits.h"

#include "mpasjedi/GeometryIterator/GeometryIterator.h"
#include "mpasjedi/Traits.h"

// Preemptive forecast: the LETKF/GETKF update applied to forecasts from the background
// members (see tools/preemptive/README.md)
int main(int argc,  char ** argv) {
  oops::Run run(argc, argv);
  ufo::instantiateObsLocFactory<mpas::GeometryIterator>();
  ufo::instantiateObsFilterFactory();
  oops::PreemptiveForecast<mpas::Traits, ufo::ObsTraits> preemptive;
  return run.execute(preemptive);
}
