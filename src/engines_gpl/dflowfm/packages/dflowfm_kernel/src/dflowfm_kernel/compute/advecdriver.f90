!----- AGPL --------------------------------------------------------------------
!
!  Copyright (C)  Stichting Deltares, 2017-2026.
!
!  This file is part of Delft3D (D-Flow Flexible Mesh component).
!
!  Delft3D is free software: you can redistribute it and/or modify
!  it under the terms of the GNU Affero General Public License as
!  published by the Free Software Foundation version 3.
!
!  Delft3D  is distributed in the hope that it will be useful,
!  but WITHOUT ANY WARRANTY; without even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!  GNU Affero General Public License for more details.
!
!  You should have received a copy of the GNU Affero General Public License
!  along with Delft3D.  If not, see <http://www.gnu.org/licenses/>.
!
!  contact: delft3d.support@deltares.nl
!  Stichting Deltares
!  P.O. Box 177
!  2600 MH Delft, The Netherlands
!
!  All indications and logos of, and references to, "Delft3D",
!  "D-Flow Flexible Mesh" and "Deltares" are registered trademarks of Stichting
!  Deltares, and remain the property of Stichting Deltares. All rights reserved.
!
!-------------------------------------------------------------------------------

!
!

module m_advecdriver
   use m_setextforcechkadvec, only: setextforcechkadvec
   use m_setucxucyucxuucyunew, only: setucxucyucxuucyunew

   implicit none

   private

   public :: advecdriver

contains

   subroutine advecdriver()
      use precision, only: dp
      use m_advec, only: advec
      use m_flowtimes
      use m_flow
      use m_flowgeom
      use m_setucxcuy_leastsquare, only: reconst2nd
      implicit none

      real(kind=dp) :: dta, das, ds
      integer :: L, k1, k2, k

      if (itstep == 3) then

         if (.not. allocated(adve0)) then
            allocate (adve0(lnkx))
         end if

         dta = 0.7_dp * dts / cflmx
         das = dta / dts
         do k = 1, 2

            adve = 0.0_dp

            call advec()
            if (k == 1) then
               adve0 = adve
            end if
            do L = 1, lnx
               k1 = ln(1, L)
               k2 = ln(2, L)
               ds = ag * dxi(L) * (s0(k2) - s0(k1))
               u1(L) = (u1(L) * (1.0_dp - das) + u0(L) * das - dta * (adve(L) + ds)) / (1.0_dp + dta * advi(L))
            end do
            if (Perot_type == NOT_DEFINED) then
               call reconst2nd()
            end if
            call setucxucyucxuucyunew()

         end do
         ! adve = teta0*adve + (1d0-teta0)*adve0
         ! u1 = u0

      else

         call advec() ! advection term, must be called after set-umod and cell velocity updates

      end if

      call setextforcechkadvec() ! set external forcings and check explicit part adve

      call limit_froude_velocity() ! optional implicit damping above the maximum Froude number
   end subroutine advecdriver

   !> Froude velocity limiter (keyword FroudeMax in [numerics], default off).
   !! On every internal 2D flow link (and every layer of it in 3D) where the speed at the start of the
   !! timestep exceeds umax = FroudeMax*sqrt(g*h), an implicit damping term is added to advi:
   !!    advi = advi + (speed/umax - 1)/dt
   !! Without other forcing this brings the velocity back to umax in one step. Because advi enters fu/ru
   !! (furu for 2D, vertical_profile_u0 for 3D) before the water level solve, the limited velocities and
   !! the water levels remain consistent and mass is conserved, exactly as for bed friction.
   subroutine limit_froude_velocity()
      use precision, only: dp
      use m_flow, only: u0, v, hu, advi, kmx
      use m_flowparameters, only: epshu, itstep, jaimplicit
      use m_flowgeom, only: lnx1D, lnxi, ln, xu, yu
      use m_flowtimes, only: dti
      use m_physcoef, only: ag
      use m_get_Lbot_Ltop, only: getlbotltop
      use m_partitioninfo, only: jampi, idomain, my_rank
      use m_flow_limiters, only: froudemax, froudemaxhmin, register_froude_hit
      use MessageHandling, only: mess, LEVEL_ERROR

      integer :: LL, L, Lb, Lt
      real(kind=dp) :: umax, speed, ratio, worst
      logical, save :: checked = .false.

      if (froudemax <= 0.0_dp) then
         return
      end if

      if (.not. checked) then
         if (itstep == 3 .or. jaimplicit == 1) then
            call mess(LEVEL_ERROR, 'FroudeMax > 0 is not supported in combination with TimeStepType = 3 or implicit advection.')
         end if
         checked = .true.
      end if

      do LL = lnx1D + 1, lnxi
         if (hu(LL) <= epshu) then
            cycle
         end if
         umax = froudemax * sqrt(ag * max(hu(LL), froudemaxhmin))
         worst = 0.0_dp
         if (kmx == 0) then
            speed = hypot(u0(LL), v(LL))
            if (speed > umax) then
               worst = speed / umax
               advi(LL) = advi(LL) + (worst - 1.0_dp) * dti
            end if
         else
            call getLbotLtop(LL, Lb, Lt)
            do L = Lb, Lt
               speed = hypot(u0(L), v(L))
               if (speed > umax) then
                  ratio = speed / umax
                  advi(L) = advi(L) + (ratio - 1.0_dp) * dti
                  worst = max(worst, ratio)
               end if
            end do
         end if
         if (worst > 0.0_dp) then
            if (jampi == 1) then
               call register_froude_hit(ln(1, LL), ln(2, LL), idomain(ln(1, LL)) == my_rank, worst, xu(LL), yu(LL))
            else
               call register_froude_hit(ln(1, LL), ln(2, LL), .true., worst, xu(LL), yu(LL))
            end if
         end if
      end do
   end subroutine limit_froude_velocity

end module m_advecdriver
