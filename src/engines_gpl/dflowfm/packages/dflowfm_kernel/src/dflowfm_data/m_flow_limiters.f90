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

!> Optional safeguards against runaway flow/wave feedback.
!!  - Froude velocity limiter: implicit damping on flow links whose speed exceeds
!!    FroudeMax*sqrt(g*h) (see limit_froude_velocity in advecdriver.f90).
!!  - Wave force cap: extra controls on the gammax-based maximum in setwavfu.f90.
!! All keywords default to "off"/legacy, in which case results are identical to the
!! unmodified kernel. This module holds the settings and the bookkeeping only.
module m_flow_limiters
   use precision, only: dp

   implicit none(type, external)

   private

   public :: default_flow_limiters, alloc_flow_limiters, register_froude_hit, register_wavforce_hit, &
             report_flow_limiters, wavforce_cap_is_modified

   real(kind=dp), parameter, public :: WAVEFORCE_TMIN_LEGACY = 0.1_dp !< [s] period floor of the original wave force cap

   ! settings, [numerics] in the mdu-file
   real(kind=dp), public :: froudemax = 0.0_dp !< [-] maximum Froude number of the flow velocity (<= 0: no limiter)
   real(kind=dp), public :: froudemaxhmin = 0.0_dp !< [m] minimum depth used for the celerity in the Froude limiter

   ! settings, [waves] in the mdu-file
   real(kind=dp), public :: waveforcetmin = WAVEFORCE_TMIN_LEGACY !< [s] minimum wave period used in the wave force cap (legacy: 0.1)
   real(kind=dp), public :: waveforcemax = 0.0_dp !< [N/m2] absolute ceiling of the wave force cap (<= 0: none)

   ! cumulative per-cell counters, written to the map file
   integer, dimension(:), allocatable, public :: numlimfroude !< nr of (link, timestep) events on links of this cell with the Froude limiter active
   integer, dimension(:), allocatable, public :: numlimwavforce !< nr of (link, timestep) events on links of this cell with the wave force capped

   ! domain totals over the last history interval, written to the his file (valid on all ranks after report_flow_limiters)
   real(kind=dp), public :: froude_hits_his = 0.0_dp
   real(kind=dp), public :: wavforce_hits_his = 0.0_dp

   ! this rank, since the last report
   real(kind=dp) :: froude_hits = 0.0_dp, froude_worst = 0.0_dp, froude_worst_x = 0.0_dp, froude_worst_y = 0.0_dp
   real(kind=dp) :: wavforce_hits = 0.0_dp, wavforce_worst = 0.0_dp, wavforce_worst_x = 0.0_dp, wavforce_worst_y = 0.0_dp

contains

!> Sets all settings to their default (= switched off / legacy) values.
   subroutine default_flow_limiters()
      froudemax = 0.0_dp
      froudemaxhmin = 0.0_dp
      waveforcetmin = WAVEFORCE_TMIN_LEGACY
      waveforcemax = 0.0_dp
   end subroutine default_flow_limiters

!> True when any of the wave force cap keywords deviates from the legacy behaviour.
   pure function wavforce_cap_is_modified() result(modified)
      logical :: modified
      modified = waveforcemax > 0.0_dp .or. waveforcetmin > WAVEFORCE_TMIN_LEGACY
   end function wavforce_cap_is_modified

!> (Re)allocate the per-cell counters. They are only allocated when the corresponding safeguard is switched on.
   subroutine alloc_flow_limiters(ndx)
      integer, intent(in) :: ndx !< nr of flow nodes

      if (allocated(numlimfroude)) then
         deallocate (numlimfroude)
      end if
      if (allocated(numlimwavforce)) then
         deallocate (numlimwavforce)
      end if
      if (froudemax > 0.0_dp) then
         allocate (numlimfroude(ndx))
         numlimfroude = 0
      end if
      if (wavforce_cap_is_modified()) then
         allocate (numlimwavforce(ndx))
         numlimwavforce = 0
      end if
      froude_hits = 0.0_dp
      froude_worst = 0.0_dp
      wavforce_hits = 0.0_dp
      wavforce_worst = 0.0_dp
      froude_hits_his = 0.0_dp
      wavforce_hits_his = 0.0_dp
   end subroutine alloc_flow_limiters

!> Book one flow link on which the Froude limiter was active in this timestep.
   subroutine register_froude_hit(k1, k2, owned, ratio, x, y)
      integer, intent(in) :: k1 !< first flow node of the link
      integer, intent(in) :: k2 !< second flow node of the link
      logical, intent(in) :: owned !< link belongs to this partition (counts for the domain total)
      real(kind=dp), intent(in) :: ratio !< speed / maximum speed (> 1)
      real(kind=dp), intent(in) :: x !< x-coordinate of the link
      real(kind=dp), intent(in) :: y !< y-coordinate of the link

      numlimfroude(k1) = numlimfroude(k1) + 1
      numlimfroude(k2) = numlimfroude(k2) + 1
      if (owned) then
         froude_hits = froude_hits + 1.0_dp
      end if
      if (ratio > froude_worst) then
         froude_worst = ratio
         froude_worst_x = x
         froude_worst_y = y
      end if
   end subroutine register_froude_hit

!> Book one flow link on which the wave force was capped in this call of setwavfu.
   subroutine register_wavforce_hit(k1, k2, owned, ratio, x, y)
      integer, intent(in) :: k1 !< first flow node of the link
      integer, intent(in) :: k2 !< second flow node of the link
      logical, intent(in) :: owned !< link belongs to this partition (counts for the domain total)
      real(kind=dp), intent(in) :: ratio !< uncapped force / cap (> 1)
      real(kind=dp), intent(in) :: x !< x-coordinate of the link
      real(kind=dp), intent(in) :: y !< y-coordinate of the link

      if (.not. allocated(numlimwavforce)) then
         return
      end if
      numlimwavforce(k1) = numlimwavforce(k1) + 1
      numlimwavforce(k2) = numlimwavforce(k2) + 1
      if (owned) then
         wavforce_hits = wavforce_hits + 1.0_dp
      end if
      if (ratio > wavforce_worst) then
         wavforce_worst = ratio
         wavforce_worst_x = x
         wavforce_worst_y = y
      end if
   end subroutine register_wavforce_hit

!> Close a history interval: one summary line per partition in the diagnostics file (only when something
!! was limited), reduce the counts to domain totals for the his file, and reset the interval bookkeeping.
!! Must be called on ALL ranks, just before the his file is written.
   subroutine report_flow_limiters()
      use m_partitioninfo, only: jampi, reduce_double_sum
      use MessageHandling, only: msgbuf, warn_flush

      real(kind=dp), dimension(2) :: local
      real(kind=dp), dimension(2) :: global

      if (.not. allocated(numlimfroude) .and. .not. allocated(numlimwavforce)) then
         return
      end if

      if (froude_hits > 0.0_dp .or. froude_worst > 0.0_dp) then
         write (msgbuf, '(a,f12.0,a,f8.2,a,f12.1,a,f12.1)') 'Froude limiter active on ', froude_hits, &
            ' (link, timestep) events since previous his output; max speed/limit = ', froude_worst, &
            ' at x = ', froude_worst_x, ', y = ', froude_worst_y
         call warn_flush()
      end if
      if (wavforce_hits > 0.0_dp .or. wavforce_worst > 0.0_dp) then
         write (msgbuf, '(a,f12.0,a,es10.3,a,f12.1,a,f12.1)') 'Wave force capped on ', wavforce_hits, &
            ' (link, call) events since previous his output; max force/cap = ', wavforce_worst, &
            ' at x = ', wavforce_worst_x, ', y = ', wavforce_worst_y
         call warn_flush()
      end if

      local(1) = froude_hits
      local(2) = wavforce_hits
      global = local
      if (jampi == 1) then
         call reduce_double_sum(2, local, global)
      end if
      froude_hits_his = global(1)
      wavforce_hits_his = global(2)

      froude_hits = 0.0_dp
      froude_worst = 0.0_dp
      wavforce_hits = 0.0_dp
      wavforce_worst = 0.0_dp
   end subroutine report_flow_limiters

end module m_flow_limiters
