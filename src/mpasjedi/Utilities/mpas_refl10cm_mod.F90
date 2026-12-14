! (C) Copyright 2026 UCAR
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

!> \brief Nonlinear diagnosis of the 10-cm radar reflectivity from hydrometeors
!> \details
!>  Recomputes the reflectivity (equivalent_reflectivity_factor, MPAS refl10cm, dBZ)
!>  from the analyzed hydrometeor mixing ratios with the same code the MPAS model uses
!>  for its refl10cm diagnostic (mpas_atmphys_driver_microphysics.F, subroutine
!>  compute_radar_reflectivity), with the full pressure and the temperature:
!>
!>    mp_wsm6:  refl10cm_wsm6(qv, qr, qs, qg, T, p, dBZ)   (MMM-physics mp_wsm6),
!>              initialized with mp_wsm6_init(den0=rho_a, denr=rho_r, dens=rho_s,
!>              cl=cliq, cpv=cpv, hail_opt=0) as in the MPAS driver;
!>              dBZ is bounded below by -35 dBZ as in the model.
!>    mp_thompson: calc_refl10cm(qv, qc, qr, nr, qs, qg, T, p, dBZ)  (module_mp_thompson),
!>              initialized with thompson_init(l_mp_tables=.true.) as in MPAS, which reads
!>              the MP_THOMPSON_*.DBL tables from the run directory; needs the rain number
!>              concentration; bounded below by -35 dBZ.
!>
!>  Selected with the Geometry key "update reflectivity from hydrometeors"
!>  ("none" by default, "mp_wsm6" or "mp_thompson").
module mpas_refl10cm_mod

use mpas_kind_types, only: RKIND
use mpas_atmphys_constants, only: rho_a, rho_r, rho_s, cliq, cpv
use mp_wsm6, only: mp_wsm6_init, refl10cm_wsm6
use module_mp_thompson, only: thompson_init, calc_refl10cm

implicit none

private
public :: refl10cm_from_hydrometeors

logical, save :: wsm6_initialized = .false.
logical, save :: thompson_initialized = .false.

contains

! ------------------------------------------------------------------------------

!> Reflectivity [dBZ] from temperature [K], pressure [Pa], water vapor mixing ratio,
!> cloud water, rain, snow and graupel mixing ratios [kg/kg] and rain number
!> concentration [1/kg] (Thompson only); arrays (nlev, ngrid), level 1 at the bottom as
!> in MPAS.
subroutine refl10cm_from_hydrometeors(scheme, nlev, ngrid, t, p, qv, qc, qr, nr, qs, qg, refl)
   character(len=*),  intent(in)  :: scheme
   integer,           intent(in)  :: nlev, ngrid
   real(kind=RKIND),  intent(in)  :: t(nlev,ngrid), p(nlev,ngrid), qv(nlev,ngrid)
   real(kind=RKIND),  intent(in)  :: qc(nlev,ngrid), qr(nlev,ngrid), nr(nlev,ngrid)
   real(kind=RKIND),  intent(in)  :: qs(nlev,ngrid), qg(nlev,ngrid)
   real(kind=RKIND),  intent(inout) :: refl(nlev,ngrid)

   real(kind=RKIND), dimension(nlev) :: qv1d, qr1d, qs1d, qg1d, t1d, p1d, dbz1d
   ! calc_refl10cm takes default reals; the MPAS physics are compiled with default reals of
   ! RKIND (-fdefault-real-8 / -real-size 64 with MPAS_DOUBLE_PRECISION)
   real(kind=RKIND), dimension(nlev) :: qc1d, nr1d
   character(len=256) :: errmsg
   integer :: errflg, i, k

   select case (trim(scheme))
   case ('mp_wsm6')
      if (.not. wsm6_initialized) then
         ! as in mpas_atmphys_driver_microphysics.F (init_microphysics), hail_opt = 0
         call mp_wsm6_init(den0=rho_a, denr=rho_r, dens=rho_s, cl=cliq, cpv=cpv, &
                           hail_opt=0, errmsg=errmsg, errflg=errflg)
         if (errflg /= 0) call abor1_ftn('refl10cm_from_hydrometeors: mp_wsm6_init: '//trim(errmsg))
         wsm6_initialized = .true.
      endif
      do i = 1, ngrid
         do k = 1, nlev
            p1d(k)  = p(k,i)
            t1d(k)  = t(k,i)
            qv1d(k) = max(0.0_RKIND, qv(k,i))
            qr1d(k) = max(0.0_RKIND, qr(k,i))
            qs1d(k) = max(0.0_RKIND, qs(k,i))
            qg1d(k) = max(0.0_RKIND, qg(k,i))
            dbz1d(k) = -35.0_RKIND
         enddo
         call refl10cm_wsm6(qv1d, qr1d, qs1d, qg1d, t1d, p1d, dbz1d, 1, nlev)
         do k = 1, nlev
            refl(k,i) = max(-35.0_RKIND, dbz1d(k))
         enddo
      enddo
   case ('mp_thompson')
      if (.not. thompson_initialized) then
         ! as in mpas_atmphys_driver_microphysics.F (init_microphysics), l_mp_tables = .true.
         call thompson_init(.true.)
         thompson_initialized = .true.
      endif
      do i = 1, ngrid
         do k = 1, nlev
            p1d(k)  = p(k,i)
            t1d(k)  = t(k,i)
            qv1d(k) = max(0.0_RKIND, qv(k,i))
            qc1d(k) = max(0.0_RKIND, qc(k,i))
            qr1d(k) = max(0.0_RKIND, qr(k,i))
            nr1d(k) = max(0.0_RKIND, nr(k,i))
            qs1d(k) = max(0.0_RKIND, qs(k,i))
            qg1d(k) = max(0.0_RKIND, qg(k,i))
            dbz1d(k) = -35.0_RKIND
         enddo
         call calc_refl10cm(qv1d, qc1d, qr1d, nr1d, qs1d, qg1d, t1d, p1d, dbz1d, 1, nlev, i, 1)
         do k = 1, nlev
            refl(k,i) = max(-35.0_RKIND, dbz1d(k))
         enddo
      enddo
   case default
      call abor1_ftn('refl10cm_from_hydrometeors: "update reflectivity from hydrometeors" = '// &
                     trim(scheme)//' is not supported (use none, mp_wsm6 or mp_thompson)')
   end select

end subroutine refl10cm_from_hydrometeors

! ------------------------------------------------------------------------------

end module mpas_refl10cm_mod
