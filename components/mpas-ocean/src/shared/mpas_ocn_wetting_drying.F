! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.io/license.html
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_wetting_drying
!
!> \brief MPAS ocean wetting and drying
!> \author Phillip J. Wolfram
!> \date   03/09/2018
!> \details
!>  This module contains the wetting and drying algorithms
!>  to prevent cell thicknesses from becoming too small.
!>
!
!-----------------------------------------------------------------------

module ocn_wetting_drying

   use mpas_kind_types
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timer
   use mpas_io_units

   use ocn_constants
   use ocn_config
   use ocn_diagnostics_variables
   use ocn_gm
   use ocn_mesh
   use ocn_subgrid
   use ocn_vel_pressure_grad
   use ocn_surface_land_ice_fluxes

   implicit none
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public parameters
   !
   !--------------------------------------------------------------------

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: ocn_wetting_drying_verify, ocn_prevent_drying_rk4, &
             ocn_wetting_drying_outflux_barotropic_factor, &
             ocn_wetting_velocity_factor_on_cell_edges
   public :: ocn_wetting_drying_update_land_ice
   public :: ocn_compute_land_ice_ssh_adjustment
   public :: ocn_compute_land_ice_pressure_head
   public :: ocn_wetting_drying_wettingVelocity

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------
   real(kind=RKIND), parameter :: eps = 1.0e-12_RKIND
   ! the speed (m s^-1) below which the drying ramp closes an edge
   ! instead of damping its outflow, so the ramp can't leave a velocity
   ! that decays geometrically without reaching zero
   real(kind=RKIND), parameter :: rampMinVelocity = 1.0e-10_RKIND


!***********************************************************************

contains

   subroutine ocn_compute_land_ice_ssh_floatation(landIcePressure, ssh_floatation, &
                                                  err)
      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:), intent(in) :: landIcePressure

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:), intent(inout) :: ssh_floatation

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      integer :: iCell

      err = 0

      if ( .not. landIcePressureOn ) return

      !$omp parallel
      !$omp do schedule(runtime)
      do iCell = 1, nCellsAll

         ! the depth at which floatation occurs with full land ice pressure
         ! (may be below the bathymetry) (gravity is positive), with the same
         ! density as the land-ice draft
         ssh_floatation(iCell) = - landIcePressure(iCell) / (gravity * rho_sw_floatation)

      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_compute_land_ice_ssh_floatation

   subroutine ocn_compute_land_ice_ssh_adjustment(landIcePressure, landIceMask, &
                                                  ssh_land_ice_adjustment, err)
      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      integer, dimension(:), intent(in) :: landIceMask
      real (kind=RKIND), dimension(:), intent(in) :: landIcePressure

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:), intent(inout) :: ssh_land_ice_adjustment

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      integer :: iCell
      real (kind=RKIND), dimension(:), allocatable :: ssh_floatation
      real (kind=RKIND) :: ssh_crit, hCrit

      err = 0

      if ( .not. config_zero_drying_velocity ) return
      if ( .not. landIcePressureOn ) return

      allocate(ssh_floatation(nCellsAll))
      ssh_floatation(:) = 0.0_RKIND

      call ocn_compute_land_ice_ssh_floatation(landIcePressure, ssh_floatation, err)

      !$omp parallel
      !$omp do schedule(runtime) private(ssh_crit, hCrit)
      do iCell = 1, nCellsAll
         hCrit = config_drying_min_cell_height * (maxLevelCell(iCell) - minLevelCell(iCell) + 1)
         ssh_crit = hCrit - bottomDepth(iCell)

         ! the ssh equivalent by which we adjusted landIcePressure to ensure
         ! floatation at roughly the point at which the wetting-and-drying
         ! is active (ssh_crit)
         ! we need to multiply by landIceMask here for the cases where ssh_crit > 0
         ssh_land_ice_adjustment(iCell) = landIceMask(iCell) * &
                                          min(ssh_floatation(iCell) - ssh_crit, 0.0_RKIND)
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_compute_land_ice_ssh_adjustment

!***********************************************************************
!
!  routine ocn_compute_land_ice_pressure_head
!
!> \brief   Land-ice pressure applied to the ocean, in m of seawater
!> \details
!>  The land-ice pressure after the cap in
!>  ocn_diagnostic_solve_surface_pressure, divided by rho_sw * gravity.
!>  Added to the SSH, it gives the head that drives flow between cells
!>  under land ice.
!
!-----------------------------------------------------------------------
   subroutine ocn_compute_land_ice_pressure_head(landIcePressure, &
                                                 pressureHead)!{{{

      real (kind=RKIND), dimension(:), intent(in) :: &
         landIcePressure !< Input: land-ice pressure before the cap

      real (kind=RKIND), dimension(:), intent(inout) :: &
         pressureHead !< Output: capped land-ice pressure in m of seawater

      integer :: iCell
      real (kind=RKIND) :: hCrit

      pressureHead(:) = 0.0_RKIND

      if ( .not. landIcePressureOn ) return

      !$omp parallel
      !$omp do schedule(runtime) private(hCrit)
      do iCell = 1, nCellsAll
         hCrit = config_drying_min_cell_height * &
                 (maxLevelCell(iCell) - minLevelCell(iCell) + 1)
         pressureHead(iCell) = min(gravity * rho_sw_floatation * &
                                   (bottomDepth(iCell) - hCrit + &
                                    config_land_ice_overburden_height), &
                                   landIcePressure(iCell)) / (rho_sw * gravity)
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_compute_land_ice_pressure_head !}}}

!***********************************************************************
!
!  routine ocn_wetting_drying_verify
!
!> \brief   Verifies that cells are not too dry.
!> \author  Phillip J. Wolfram
!> \date    03/09/2018
!> \details
!>  This routine checks that the minimum thickness in a cell is not
!>  too small.
!
!-----------------------------------------------------------------------

   subroutine ocn_wetting_drying_verify( block , minHeight, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (block_type), intent(in) :: block !< block for computation
      real (kind=RKIND), intent(in) :: minHeight

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), pointer :: statePool, meshPool, tendPool
      real (kind=RKIND), dimension(:), pointer :: sshSubcycleNew
      integer, pointer :: nCellsSolve
      integer :: iCell, k
      integer :: debugUnit
      real (kind=RKIND), dimension(:,:), pointer :: layerThicknessCur
      real (kind=RKIND), dimension(:,:), pointer :: layerThicknessNew
      real (kind=RKIND), dimension(:,:), pointer :: layerThicknessTend
      real (kind=RKIND) :: minThickness, layerThick
      character (len=StrKIND) :: debugFilename

      !-----------------------------------------------------------------
      !
      ! call relevant routines for computing coefficients
      !
      !-----------------------------------------------------------------

      call mpas_pool_get_subpool(block % structs, 'state', statePool)
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'tend', tendPool)

      call mpas_pool_get_array(statePool, 'layerThickness', layerThicknessCur, timeLevel=1)
      call mpas_pool_get_array(statePool, 'layerThickness', layerThicknessNew, timeLevel=2)
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_array(tendPool, 'layerThickness', layerThicknessTend)
      call mpas_pool_get_array(statePool, 'sshSubcycle', sshSubcycleNew, 2)

      err = 0

      call mpas_log_write( 'Verifying that cells are not dry...')

      ! check to make sure that there is no layer that is too dry
      minThickness = +1.0E34
      do iCell = 1, nCellsSolve
        do k = minLevelCell(iCell), maxLevelCell(iCell)
          ! use ssh as a proxy too for baroclinic mode
          ! Note: wetting-drying currently not supported for either of these time integration methods
          if (trim(config_time_integrator) == 'split_explicit' .or. &
              trim(config_time_integrator) == 'split_implicit' .or. &
              trim(config_time_integrator) == 'split_explicit_ab2') then
            layerThick = min(layerThicknessNew(k, iCell), &
                             (sshSubcycleNew(iCell) + bottomDepth(iCell))/maxLevelCell(iCell))
          else
            layerThick = layerThicknessNew(k, iCell)
          end if
          minThickness = min(minThickness, layerThick)
          if ( layerThick <  minHeight ) then
            ! report error if layerThickness constraint is violated
            if (err == 0) then
              debugFilename = ocn_build_log_filename('mpas_ocean_layerThickness_block_stats_', block % blockID)
              call mpas_new_unit(debugUnit)
              open(unit=debugUnit, file=debugFilename, form='formatted', status='unknown')
            end if
            err = iCell
            write(debugUnit, '(A, I5, A, I5, A, ES14.7, A, ES14.7, A, ES14.7, A)') &
              'ERROR: layerThickness too small at iCell=', iCell, ' k = ', k, &
              ', lon= ', lonCell(iCell), ', lat= ', latCell(iCell), &
              ' with thickness of ', layerThick , '.'
          end if
        end do
      end do

      call mpas_log_write('Minimum thickness is $r.', realArgs=(/minThickness/))

      if ( err > 0) then
        ! end the simulation if layerThickness constraint is violated
        call mpas_log_write( 'Done, some cells have dried.')
        flush(debugUnit)
        close(debugUnit)
        call mpas_release_unit(debugUnit)
        call mpas_log_write( 'ERROR: Layer thickness smaller than $r, see ' // debugFilename , &
                             realArgs=(/ minHeight /), messageType=MPAS_LOG_CRIT)
      else
        call mpas_log_write( 'Done verifying that cells are wet.')
      end if

   end subroutine ocn_wetting_drying_verify !}}}


!***********************************************************************
!
!  routine ocn_prevent_drying_rk4
!
!> \brief   Prevents velocity tendency from causing cell drying
!> \author  Phillip J. Wolfram
!> \date    03/20/2018
!> \details
!>  This routine modifies velocity tendency to prevent cell drying.
!
!-----------------------------------------------------------------------

   subroutine ocn_prevent_drying_rk4(domain, block, dt, rkSubstepWeight, config_zero_drying_velocity, err) !{{{

     !-----------------------------------------------------------------
     !
     ! input variables
     !
     !-----------------------------------------------------------------

     type (domain_type), intent(inout) :: domain
     type (block_type), intent(in) :: block
     real (kind=RKIND), intent(in) :: dt
     real (kind=RKIND), intent(in) :: rkSubstepWeight
     logical, pointer :: config_zero_drying_velocity

     !-----------------------------------------------------------------
     !
     ! input/output variables
     !
     !-----------------------------------------------------------------

     !-----------------------------------------------------------------
     !
     ! output variables
     !
     !-----------------------------------------------------------------

     integer, intent(out) :: err !< Output: error flag

     !-----------------------------------------------------------------
     !
     ! local variables
     !
     !-----------------------------------------------------------------


     type (mpas_pool_type), pointer :: tendPool
     type (mpas_pool_type), pointer :: statePool
     type (mpas_pool_type), pointer :: provisStatePool
     type (mpas_pool_type), pointer :: forcingPool
     real (kind=RKIND), dimension(:), pointer :: landIcePressure, landIceDraft
     integer, dimension(:), pointer :: landIceMask
     real (kind=RKIND), dimension(:, :), pointer :: layerThicknessCur
     real (kind=RKIND), dimension(:, :), pointer :: layerThicknessProvis
     real (kind=RKIND), dimension(:, :), pointer :: normalVelocity

     integer :: iEdge, k

     err = 0

     call mpas_pool_get_subpool(block % structs, 'tend', tendPool)
     call mpas_pool_get_subpool(block % structs, 'state', statePool)
     call mpas_pool_get_subpool(block % structs, 'provis_state', provisStatePool)
     call mpas_pool_get_subpool(block % structs, 'forcing', forcingPool)

     call mpas_pool_get_array(statePool, 'normalVelocity', normalVelocity, 1)
     ! use thickness at n because constraint is h_n + dt*T_h > h_min
     call mpas_pool_get_array(statePool, 'layerThickness', layerThicknessCur, 1)
     call mpas_pool_get_array(provisStatePool, 'layerThickness', layerThicknessProvis, 1)
     call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMask)
     call mpas_pool_get_array(forcingPool, 'landIceDraft', landIceDraft)
     call mpas_pool_get_array(forcingPool, 'landIcePressure', landIcePressure)

     !$omp parallel
     !$omp do schedule(runtime)
     do iEdge = 1, nEdgesAll
       wettingVelocityFactor(:, iEdge) = 0.0_RKIND
     end do
     !$omp end do
     !$omp end parallel

     ! ensure cells stay wet by selectively damping cells with a damping tendency to make
     ! sure tendency doesn't dry cells

     call ocn_wetting_drying_wettingVelocity( &
             domain, layerThickEdgeFlux, layerThicknessCur, layerThicknessProvis, &
             normalTransportVelocity, rkSubstepWeight, &
             landIceMask, landIcePressure, landIceDraft, wettingVelocityFactor, err)

     ! prevent drying from happening with selective wettingVelocityFactor
     if (config_zero_drying_velocity) then
       !$omp parallel
       !$omp do schedule(runtime) private(k)
       do iEdge = 1, nEdgesAll
         do k = minLevelEdgeTop(iEdge), maxLevelEdgeBot(iEdge)

           if (abs(wettingVelocityFactor(k, iEdge)) > 0.0_RKIND) then
             normalTransportVelocity(k, iEdge) = (1.0_RKIND - &
               wettingVelocityFactor(k, iEdge)) * normalTransportVelocity(k, iEdge)
             normalVelocity(k, iEdge) = (1.0_RKIND - &
               wettingVelocityFactor(k, iEdge)) * normalVelocity(k, iEdge)
           end if

         end do
       end do
       !$omp end do
       !$omp end parallel
     end if

   end subroutine ocn_prevent_drying_rk4 !}}}

!***********************************************************************
!
!  routine ocn_wetting_drying_wettingVelocity
!
!> \brief   Computes velocity to prevent cell drying
!> \author  Phillip J. Wolfram
!> \date    03/19/2018
!> \details
!>  This routine adds wetting velocity opposed to drying motion
!>  to prevent cells from drying.
!
!-----------------------------------------------------------------------
   subroutine ocn_wetting_drying_outflux_barotropic_factor(sshCur, btrVelocity, wctEdge, &
                     sshLandIceAdjustment, landIcePressureHead, dt, &
                     wettingVelocityBarotropic, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:), intent(in) :: &
         sshCur, &      !< current SSH
         btrVelocity, & !< barotropic velocity on edges used to predict sshNew from only outflux
         wctEdge,     & !< column thickness on edges used to predict the outflux
         sshLandIceAdjustment, & !< SSH equivalent (<= 0) of the land-ice
                                 !< pressure removed by its cap in grounded cells
         landIcePressureHead !< land-ice pressure after its cap, in m of
                             !< seawater

      real (kind=RKIND), intent(in) :: dt !< time step in s

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:), intent(inout) :: &
         wettingVelocityBarotropic !< Input/Output: velocity wettingVelocityFactor

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: cell1, cell2, iEdge, iCell, i, cellNei

      real (kind=RKIND) :: divFlux, divOutFlux
      real (kind=RKIND) :: wct, wctNei, sshNei
      real (kind=RKIND) :: hCrit, hRampMin, hRampMax, hRampFactor
      real (kind=RKIND), dimension(:), allocatable :: sshNew, head

      character (len=100) :: log_string

      err = 0

      wettingVelocityBarotropic(:) = 1.0_RKIND

      if (.not. config_use_wetting_drying .or. &
          .not. config_zero_drying_velocity) then
         return
      endif

      ! need predicted transport velocity to limit drying flux
      allocate(sshNew(nCellsAll))
      do iCell = 1, nCellsAll
        divOutFlux = 0.0_RKIND
        do i = 1, nEdgesOnCell(iCell)
          iEdge = edgesOnCell(i, iCell)
          ! only consider divergence flux leaving the cell
          if ( btrVelocity(iEdge) * edgeSignOnCell(i, iCell) < 0.0_RKIND ) then
            divOutFlux = divOutFlux + &
                         btrVelocity(iEdge) * edgeSignOnCell(i, iCell) * &
                         wctEdge(iEdge) * dvEdge(iEdge) * invAreaCell(iCell)
          end if
        end do
        sshNew(iCell) = sshCur(iCell) + dt * divOutFlux
      enddo

      hRampFactor = config_zero_drying_velocity_ramp_factor
      !$omp parallel
      !$omp do schedule(runtime) private(i, iEdge, wct, hCrit, hRampMin, hRampMax, cellNei, sshNei, wctNei)
      do iCell = 1, nCellsAll

        if (maxLevelCell(iCell) == 0) cycle

        ! As in RK4, the water column is reduced by the SSH equivalent of
        ! the land-ice pressure that the cap removed, so a cell under ice
        ! heavier than flotation looks dry.  The SSH that is compared with
        ! neighbors is not adjusted, since RK4 adds the adjustment back.
        wct = sshNew(iCell) + bottomDepth(iCell) + sshLandIceAdjustment(iCell)
        hCrit = (config_drying_min_cell_height + config_drying_safety_height) * &
                (maxLevelCell(iCell) - minLevelCell(iCell) + 1)
                
        hRampMax = config_zero_drying_velocity_ramp_hmax * &
                   (maxLevelCell(iCell) - minLevelCell(iCell) + 1)

        ! if layer thickness is too small, limit divergence flux outwards with
        ! opposite velocity.  Edges without flow stay open, so that a dry
        ! cell can refill; the land-ice dam below keeps water out of cells
        ! under ice heavier than flotation.
        if (wct <= hCrit) then
          do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            if ( btrVelocity(iEdge) * edgeSignOnCell(i, iCell) < 0.0_RKIND ) then
              wettingVelocityBarotropic(iEdge) = 0.0_RKIND
            end if
          end do

          if (config_zero_drying_velocity_gradSSH) then
            do i = 1, nEdgesOnCell(iCell)
              iEdge = edgesOnCell(i, iCell)
              ! Allow flux across edges that are anticipated to be motionless but have an ssh gradient from a wet cell into a dry cell
              if ( btrVelocity(iEdge) * edgeSignOnCell(i, iCell) == 0.0_RKIND ) then
                cellNei = merge( cellsOnEdge(2, iEdge), cellsOnEdge(1, iEdge), iCell == cellsOnEdge(1, iEdge) )
                ! a neighbor beyond nCellsAll is land, where the edge carries no
                ! flow, or outside this block, where the barotropic solution is not
                ! valid
                if ( cellNei > nCellsAll ) cycle
                sshNei = sshNew(cellNei)
                wctNei = sshNew(cellNei) + bottomDepth(cellNei) + &
                         sshLandIceAdjustment(cellNei)
                if ( wctNei > hCrit .and. sshNew(iCell) < sshNei ) then
                  wettingVelocityBarotropic(iEdge) = 1.0_RKIND
                else
                  wettingVelocityBarotropic(iEdge) = 0.0_RKIND
                end if     
              end if
            end do
          end if     

        elseif (config_zero_drying_velocity_ramp .and. &
               (wct > hCrit) .and. &
               (wct <= hRampMax)) then

          hRampMin = config_zero_drying_velocity_ramp_hmin * (maxLevelCell(iCell) - minLevelCell(iCell) + 1)

          ! Following O'Dea et al. (2021), if total upwinded wct is less than
          ! 2*critical thickness, apply damping at each edge
          do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            if ( btrVelocity(iEdge) * edgeSignOnCell(i, iCell) <= 0.0_RKIND ) then
              wettingVelocityBarotropic(iEdge) = &
                tanh(hRampFactor * (wct - hRampMin)/(hRampMax - hRampMin))
              if ( btrVelocity(iEdge) * edgeSignOnCell(i, iCell) < 0.0_RKIND .and. &
                   abs(btrVelocity(iEdge)) * wettingVelocityBarotropic(iEdge) < &
                   rampMinVelocity ) then
                wettingVelocityBarotropic(iEdge) = 0.0_RKIND
              end if
            end if
          end do

          if (config_zero_drying_velocity_gradSSH) then
            do i = 1, nEdgesOnCell(iCell)
              iEdge = edgesOnCell(i, iCell)
              ! Then go back through all the edges with 0 flux and disallow flux across
              ! edges that do not have an ssh gradient from a wet cell into a dry cell
              if ( btrVelocity(iEdge) * edgeSignOnCell(i, iCell) == 0.0_RKIND ) then
                cellNei = merge( cellsOnEdge(2, iEdge), cellsOnEdge(1, iEdge), iCell == cellsOnEdge(1, iEdge) )
                ! a neighbor beyond nCellsAll is land, where the edge carries no
                ! flow, or outside this block, where the barotropic solution is not
                ! valid
                if ( cellNei > nCellsAll ) cycle
                sshNei = sshNew(cellNei)
                wctNei = sshNew(cellNei) + bottomDepth(cellNei) + &
                         sshLandIceAdjustment(cellNei)
                if ( wctNei <= hCrit .or. sshNew(iCell) >= sshNei ) then
                  wettingVelocityBarotropic(iEdge) = 0.0_RKIND
                end if     
              end if
            end do
          end if
        end if

      end do
      !$omp end do
      !$omp end parallel

      ! Water flows into a cell under ice heavier than flotation only where
      ! the neighbor's head exceeds the head that would lift the ice, the
      ! cell's head plus the excess.  Otherwise the cell, which looks dry and
      ! so cannot drain, would trap the water.
      if (landIcePressureOn) then
        allocate(head(nCellsAll))
        do iCell = 1, nCellsAll
          head(iCell) = sshCur(iCell) + landIcePressureHead(iCell)
        end do
        do iCell = 1, nCellsAll
          if (sshLandIceAdjustment(iCell) >= 0.0_RKIND) cycle
          do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            if (iEdge > nEdgesAll) cycle
            ! only flow into the cell
            if ( btrVelocity(iEdge) * edgeSignOnCell(i, iCell) <= 0.0_RKIND ) cycle
            cellNei = merge( cellsOnEdge(2, iEdge), cellsOnEdge(1, iEdge), &
                             iCell == cellsOnEdge(1, iEdge) )
            if ( cellNei < 1 .or. cellNei > nCellsAll ) cycle
            if ( head(cellNei) > head(iCell) - sshLandIceAdjustment(iCell) ) cycle
            wettingVelocityBarotropic(iEdge) = 0.0_RKIND
          end do
        end do
        deallocate(head)
      end if

   end subroutine ocn_wetting_drying_outflux_barotropic_factor !}}}


!***********************************************************************
!
!  routine ocn_wetting_drying_wettingVelocity
!
!> \brief   Computes velocity to prevent cell drying
!> \author  Phillip J. Wolfram
!> \date    03/19/2018
!> \details
!>  This routine adds wetting velocity opposed to drying motion
!>  to prevent cells from drying.
!
!-----------------------------------------------------------------------

   subroutine ocn_wetting_drying_wettingVelocity(domain, layerThickEdgeFlux, layerThicknessCur, layerThicknessProvis, &
                                                 normalVelocity, dt, landIceMask, landIcePressure, landIceDraft, &
                                                 wettingVelocityFactor, err, &
                                                 normalBarotropicVelocity)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:), intent(in), optional :: &
         normalBarotropicVelocity !< Input: barotropic velocity on edges.
                                  !< With it, a layer at rest stays open
                                  !< where the barotropic flow enters
                                  !< the cell (split-explicit only)

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThicknessCur    !< Input: layer thickness at old time

       real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThicknessProvis    !< Input: provisional layer thickness

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThickEdgeFlux  !< Input: flux-related layerThickness at an edge

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         normalVelocity     !< Input: transport

      real (kind=RKIND), intent(in) :: &
         dt     !< Input: time step

      integer, dimension(:), intent(in) :: landIceMask

      real (kind=RKIND), dimension(:), intent(in) :: &
         landIcePressure, landIceDraft 

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), optional, intent(inout) :: &
         domain !< Input/Output: domain information, needed for halo exchange


      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         wettingVelocityFactor          !< Input/Output: velocity wettingVelocityFactor

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: cell1, cell2, iEdge, iCell, k, i

      real (kind=RKIND) :: divOutFlux
      real (kind=RKIND) :: columnThickness
      real (kind=RKIND) :: hCrit, hRampMin, hRampMax, hEdgeTotal

      character (len=100) :: log_string

      integer:: cellDummy(2), cellCur, CellNei, nVertLevelsCell
      real (kind=RKIND) :: sshCur, sshNei
      real (kind=RKIND), dimension(:), pointer :: sshCell
      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessCell
      real (kind=RKIND), dimension(:), allocatable :: sshLandIceAdjustment
                              !< amount by which to adjust ssh related to
                              !< the initial adjustment of land ice pressure
                              !< effects on ssh
      real (kind=RKIND), dimension(:), allocatable :: head, landIcePressureHead


      err = 0

      if (.not. config_zero_drying_velocity) return

      if (config_use_ssh_gradient_wetting_drying .and. &
          pGradType /= pGradTypeSSHgrad) then

         call mpas_log_write("config_use_ssh_gradient_wetting_drying requires " // &
                             "config_pressure_gradient_type = 'ssh_gradient'", MPAS_LOG_CRIT)
      endif

      hRampMin = config_zero_drying_velocity_ramp_hmin
      hRampMax = config_zero_drying_velocity_ramp_hmax
      hCrit = config_drying_min_cell_height + config_drying_safety_height

      layerThicknessCell => layerThicknessCellWetDry
      ! need predicted transport velocity to limit drying flux
      !$omp parallel
      !$omp do schedule(runtime) private(i, iEdge, k, divOutFlux)
      do iCell = 1, nCellsAll
        do k = minLevelCell(iCell), maxLevelCell(iCell)
          divOutFlux = 0.0_RKIND
          do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            if (k <= maxLevelEdgeTop(iEdge) .and. k >= minLevelEdgeBot(iEdge)) then
              ! only consider divergence flux leaving the cell
              if ( normalVelocity(k, iEdge) * edgeSignOnCell(i, iCell) < 0.0_RKIND ) then
                divOutFlux = divOutFlux + &
                             normalVelocity(k, iEdge) * edgeSignOnCell(i, iCell) * &
                             layerThickEdgeFlux(k, iEdge) * dvEdge(iEdge) * &
                             invAreaCell(iCell)
              end if
            end if
          end do

          layerThicknessCell(k, iCell) = min(layerThicknessProvis(k, iCell), layerThicknessCur(k, iCell)) + dt * divOutFlux
        end do
      end do
      !$omp end do
      !$omp end parallel

      allocate(sshLandIceAdjustment(nCellsAll))
      sshLandIceAdjustment(:) = 0.0_RKIND
      call ocn_compute_land_ice_ssh_adjustment(landIcePressure, landIceMask, sshLandIceAdjustment, err)

      !$omp parallel
      !$omp do schedule(runtime) private(k, nVertLevelsCell)
      do iCell = 1, nCellsAll
        nVertLevelsCell = maxLevelCell(iCell) - minLevelCell(iCell) + 1
        do k = minLevelCell(iCell), maxLevelCell(iCell)
          layerThicknessCell(k, iCell) = layerThicknessCell(k, iCell) + &
                                         sshLandIceAdjustment(iCell) / nVertLevelsCell
          if ( .not. config_use_ssh_gradient_wetting_drying ) then
             call ocn_wetting_velocity_factor_on_cell_edges( &
                      wettingVelocityFactor, layerThicknessCell(k, iCell), normalVelocity, iCell, k, &
                      normalBarotropicVelocity, rampKeepsClosed=.true.)
          end if
        end do
      end do
      !$omp end do
      !$omp end parallel

      ! Water flows into a cell under ice heavier than flotation only where
      ! the neighbor's head exceeds the head that would lift the ice, the
      ! cell's head plus the excess.  Otherwise the cell, which looks dry and
      ! so cannot drain, would trap the water.
      if (landIcePressureOn .and. .not. config_use_ssh_gradient_wetting_drying) then
        allocate(head(nCellsAll), landIcePressureHead(nCellsAll))
        call ocn_compute_land_ice_pressure_head(landIcePressure, landIcePressureHead)
        do iCell = 1, nCellsAll
          columnThickness = 0.0_RKIND
          do k = minLevelCell(iCell), maxLevelCell(iCell)
            columnThickness = columnThickness + layerThicknessProvis(k, iCell)
          end do
          head(iCell) = columnThickness - bottomDepth(iCell) + landIcePressureHead(iCell)
        end do
        do iCell = 1, nCellsAll
          if (sshLandIceAdjustment(iCell) >= 0.0_RKIND) cycle
          do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            if (iEdge > nEdgesAll) cycle
            cellNei = merge( cellsOnEdge(2, iEdge), cellsOnEdge(1, iEdge), &
                             iCell == cellsOnEdge(1, iEdge) )
            if ( cellNei < 1 .or. cellNei > nCellsAll ) cycle
            if ( head(cellNei) > head(iCell) - sshLandIceAdjustment(iCell) ) cycle
            do k = minLevelCell(iCell), maxLevelCell(iCell)
              if (k > maxLevelEdgeTop(iEdge) .or. k < minLevelEdgeBot(iEdge)) cycle
              ! only flow into the cell, including a layer at rest where
              ! the barotropic flow enters it
              if ( .not. closesEdge(normalVelocity(k, iEdge), iEdge, &
                                    edgeSignOnCell(i, iCell), normalBarotropicVelocity) ) then
                wettingVelocityFactor(k, iEdge) = 1.0_RKIND
              end if
            end do
          end do
        end do
        deallocate(head, landIcePressureHead)
      end if

      call mpas_dmpar_field_halo_exch(domain, 'layerThicknessCellWetDry')


      ! This wetting and drying implementation is based on the one above.
      ! However, it has special considerations for edges with normal velocities
      ! that have been previously zeroed to limit drying (or are zero initially),
      ! but have ssh gradients that would cause flow into the current cell,
      ! i.e., the neighboring cell's ssh is higher.
      ! There are two cases that require special treatment:
      !  1) In the case that the neighbor cell is predicted to be wet, flow should
      !     be allowed into the current cell.
      !  2) In the case that the neighor cell is predicted to be dry, flow should
      !     be prevented completely (and not ramped).
      ! Currently, this only works for single layer configurations with the 'ssh_gradient'
      ! pressure gradient option
      if (config_use_ssh_gradient_wetting_drying ) then
        ! Compute predicted ssh
        sshCell => sshCellWetDry
        sshCell = 0.0_RKIND

        wettingVelocityFactor = 0.0_RKIND

        if ( config_use_subgrid_wetting_drying ) then
          do iCell = 1, nCellsAll
            k = 1
            call ocn_subgrid_ssh_lookup(layerThicknessCell(k, iCell), &
                                        subgridWetVolumeCellTable(:,iCell), &
                                        subgridSshCellTableRange(:,iCell), &
                                        bottomDepth(iCell), &
                                        subgridCellBathymetryMin(iCell), &
                                        sshCell(iCell))
          enddo
        else
          !$omp parallel
          !$omp do schedule(runtime) private(k, columnThickness)
          do iCell = 1, nCellsAll
            columnThickness = 0.0_RKIND
            do k = minLevelCell(iCell), maxLevelCell(iCell)
              columnThickness = columnThickness + layerThicknessCell(k, iCell)
            enddo
            sshCell(iCell) = columnThickness - bottomDepth(iCell) - sshLandIceAdjustment(iCell)
          enddo
          !$omp end do
          !$omp end parallel
        end if

        !$omp parallel
        !$omp do schedule(runtime) private(k, i, iEdge, cellDummy, cellNei, cellCur, sshCur, sshNei)
        do iCell = 1, nCellsAll
          do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            do k = minLevelCell(iCell), maxLevelCell(iCell)
              if (k <= maxLevelEdgeTop(iEdge) .and. k >= minLevelEdgeBot(iEdge) .and. &
                 layerThicknessCell(k, iCell) <= hCrit ) then
                ! If edge velocity has been zeroed, check neighbor and currnt cell ssh.
                ! Allow flow into current cell if neighbor cell is wet and the ssh gradient
                ! would cause flow from neighbor cell into current cell.
                if ( normalVelocity(k,iEdge)*edgeSignOnCell(i, iCell) < 0.0_RKIND ) then

                  wettingVelocityFactor(k,iEdge) = 1.0_RKIND

                elseif ( normalVelocity(k,iEdge)*edgeSignOnCell(i, iCell) == 0.0_RKIND ) then

                  cellDummy(1:2) = cellsOnEdge(1:2,iEdge)
                  cellNei = merge( cellDummy(2), cellDummy(1), iCell == cellDummy(1) )
                  cellCur = iCell
                  if ( cellNei > nCellsAll ) cellNei = cellCur
                  sshCur = sshCell(cellCur)
                  sshNei = sshCell(cellNei)

                  wettingVelocityFactor(k,iEdge) = 1.0_RKIND

                  ! if the neigbor cell is anticipated wet
                  if ( layerThicknessCell(k, cellNei) >  hCrit ) then
                    if ( sshCur < sshNei ) then
                       wettingVelocityFactor(k,iEdge) = 0.0_RKIND
                    end if
                  end if

                end if ! velocity check
              endif ! k check and thickness check
            enddo ! k
          enddo ! i
        end do ! iCell
        !$omp end do
        !$omp end parallel

        !$omp parallel
        !$omp do schedule(runtime) private(k, i, iEdge, cellDummy, cellNei, cellCur, sshCur, sshNei)
        do iCell = 1, nCellsAll
          do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            do k = minLevelCell(iCell), maxLevelCell(iCell)
              if (k <= maxLevelEdgeTop(iEdge) .and. k >= minLevelEdgeBot(iEdge) .and. &
                  config_zero_drying_velocity_ramp .and. &
                  (layerThicknessCell(k, iCell) > hCrit) .and. &
                  (layerThicknessCell(k, iCell) <= hRampMax) ) then

                if ( normalVelocity(k, iEdge) * edgeSignOnCell(i, iCell) <= 0.0_RKIND ) then
                  wettingVelocityFactor(k, iEdge) = 1.0_RKIND - &
                      tanh(50.0_RKIND * (layerThicknessCell(k, iCell) - hRampMin)/hRampMin)
                  if ( normalVelocity(k, iEdge) * edgeSignOnCell(i, iCell) < 0.0_RKIND .and. &
                       abs(normalVelocity(k, iEdge)) * &
                       (1.0_RKIND - wettingVelocityFactor(k, iEdge)) < rampMinVelocity ) then
                    wettingVelocityFactor(k, iEdge) = 1.0_RKIND
                  end if
                endif

                ! If edge velocity has been zeroed, check neighbor and current cell ssh.
                ! Prevent flow out of cell if neighbor cell is dry and the ssh gradient
                ! would cause flow from neighbor cell into current cell.
                if ( normalVelocity(k, iEdge) * edgeSignOnCell(i,iCell) == 0.0_RKIND ) then

                  cellDummy(1:2) = cellsOnEdge(1:2,iEdge)
                  cellNei = merge( cellDummy(2), cellDummy(1), iCell == cellDummy(1) )
                  cellCur = iCell
                  if ( cellNei > nCellsAll ) cellNei = cellCur
                  sshCur = sshCell(cellCur)
                  sshNei = sshCell(cellNei)

                  ! if the neigbor cell is anticipated dry
                  if ( layerThicknessCell(k, cellNei) <=  hCrit ) then
                     if ( sshCur < sshNei ) then
                         wettingVelocityFactor(k,iEdge) = 1.0_RKIND
                     end if
                  end if
                end if ! velocity check
              end if ! thickness check
            enddo ! k
          enddo ! iEdge
        end do ! iCell
        !$omp end do
        !$omp end parallel

      end if

   end subroutine ocn_wetting_drying_wettingVelocity !}}}

!***********************************************************************
!
!  routine ocn_wetting_velocity_factor_on_cell_edges
!
!> \brief   Computes wettingVelocityFactor at edges of iCell
!> \author  Giacomo Capodaglio
!> \date    09/06/2023
!> \details
!>  This routine computes wettingVelocityFactor at the edges of iCell
!
!-----------------------------------------------------------------------
   subroutine ocn_wetting_velocity_factor_on_cell_edges(wettingVelocityFactor, layerThicknessTmp, normalVelocity, iCell, k, &
                                                        normalBarotropicVelocity, rampKeepsClosed)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), intent(in) :: &
         layerThicknessTmp    !< Input: layer thickness to use for limiting

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         normalVelocity       !< Input: transport

      integer, intent(in) :: &
         iCell                !< Input: wettingVelocityFactor is computed at the edges of iCell

      integer, intent(in) :: &
         k                    !< Input: wettingVelocityFactor is computed at layer k

      real (kind=RKIND), dimension(:), intent(in), optional :: &
         normalBarotropicVelocity !< Input: barotropic velocity on edges

      logical, intent(in), optional :: &
         rampKeepsClosed      !< Input: whether the ramp can only close an
                              !< edge further, not open one that the other
                              !< cell closed.  Only for callers that reset
                              !< wettingVelocityFactor before each pass over
                              !< the cells (default is false)

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         wettingVelocityFactor          !< Input/Output: velocity wettingVelocityFactor

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: i, iEdge

      real (kind=RKIND) :: hCrit, hRampMin, uIn
      real (kind=RKIND) :: rampFactor
      logical :: leavesAtRest ! at rest, with the barotropic flow leaving
      logical :: keepClosed

      hCrit = config_drying_min_cell_height
      keepClosed = .false.
      if (present(rampKeepsClosed)) keepClosed = rampKeepsClosed

      ! if layer thickness is too small, limit divergence flux outwards with
      ! opposite velocity
      if (layerThicknessTmp <= &
         hCrit + config_drying_safety_height) then
         do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            if (k <= maxLevelEdgeBot(iEdge) .and. k >= minLevelEdgeTop(iEdge)) then
               ! In split-explicit, a layer at rest closes where the
               ! barotropic flow leaves the cell and stays open otherwise,
               ! so an edge closed in the step or iteration before can
               ! reopen to let water in.  RK4, which passes no barotropic
               ! velocity, closes all edges without flow.
               uIn = normalVelocity(k, iEdge) * edgeSignOnCell(i, iCell)
               leavesAtRest = .false.
               if (present(normalBarotropicVelocity)) leavesAtRest = uIn == 0.0_RKIND .and. &
                  normalBarotropicVelocity(iEdge)*edgeSignOnCell(i, iCell) < 0.0_RKIND
               if ( leavesAtRest ) then
                  wettingVelocityFactor(k, iEdge) = 1.0_RKIND
               else if ( uIn < 0.0_RKIND .or. &
                    (uIn == 0.0_RKIND .and. .not. present(normalBarotropicVelocity)) ) then
                  wettingVelocityFactor(k, iEdge) = 1.0_RKIND
               end if
            end if
         end do
      elseif (config_zero_drying_velocity_ramp .and. &
              (layerThicknessTmp > &
              hCrit + config_drying_safety_height) .and. &
              (layerThicknessTmp <= config_zero_drying_velocity_ramp_hmax)) then

         hRampMin = config_zero_drying_velocity_ramp_hmin
         ! Following O'Dea et al. (2021), if total upwinded wct is less than
         ! 2*critical thickness, apply damping at each edge
         do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            if (k <= maxLevelEdgeBot(iEdge) .and. k >= minLevelEdgeTop(iEdge)) then
               ! In split-explicit, a layer at rest closes where the
               ! barotropic flow leaves the cell and stays open otherwise,
               ! so an edge closed in the step or iteration before can
               ! reopen to let water in.  RK4, which passes no barotropic
               ! velocity, closes all edges without flow.
               uIn = normalVelocity(k, iEdge) * edgeSignOnCell(i, iCell)
               leavesAtRest = .false.
               if (present(normalBarotropicVelocity)) leavesAtRest = uIn == 0.0_RKIND .and. &
                  normalBarotropicVelocity(iEdge)*edgeSignOnCell(i, iCell) < 0.0_RKIND
               if ( leavesAtRest ) then
                  wettingVelocityFactor(k, iEdge) = 1.0_RKIND
               else if ( uIn < 0.0_RKIND .or. &
                    (uIn == 0.0_RKIND .and. .not. present(normalBarotropicVelocity)) ) then
                  rampFactor = 1.0_RKIND - &
                  tanh(50.0_RKIND * (layerThicknessTmp - hRampMin)/hRampMin)
                  if (keepClosed) rampFactor = max(rampFactor, wettingVelocityFactor(k, iEdge))
                  wettingVelocityFactor(k, iEdge) = rampFactor
                  if ( normalVelocity(k, iEdge) * edgeSignOnCell(i, iCell) < 0.0_RKIND .and. &
                       abs(normalVelocity(k, iEdge)) * &
                       (1.0_RKIND - wettingVelocityFactor(k, iEdge)) < rampMinVelocity ) then
                     wettingVelocityFactor(k, iEdge) = 1.0_RKIND
                  end if
               end if
            end if
         end do

      end if



   end subroutine ocn_wetting_velocity_factor_on_cell_edges!}}}

!***********************************************************************
!
!  function closesEdge
!
!> \brief   Whether a drying layer's edge is closed to its flow
!> \details
!>  An edge of a drying layer is closed where the layer's flow leaves the
!>  cell.  A layer at rest is closed too, unless the barotropic flow
!>  enters the cell: the layer's velocity is zero only because the edge
!>  was closed in the step before, so without this the edge could never
!>  reopen while the cell stays dry.
!
!-----------------------------------------------------------------------
   logical function closesEdge(u, iEdge, sgn, normalBarotropicVelocity)!{{{
      real (kind=RKIND), intent(in) :: u, sgn
      integer, intent(in) :: iEdge
      real (kind=RKIND), dimension(:), intent(in), optional :: &
         normalBarotropicVelocity
      closesEdge = (u * sgn <= 0.0_RKIND)
      if (u * sgn == 0.0_RKIND .and. present(normalBarotropicVelocity)) then
         closesEdge = (normalBarotropicVelocity(iEdge) * sgn <= 0.0_RKIND)
      end if
   end function closesEdge!}}}

   subroutine ocn_wetting_drying_update_land_ice(landIceMask, landIceFloatingMask, &
                                                 landIceFloatingFraction, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      integer, dimension(:), intent(in) :: &
         landIceMask             !< Input: mask indicating where land ice is present

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      ! landIceDraftForSsh is supplied by diagnostic_variables

      integer, dimension(:), intent(inout) :: &
         landIceFloatingMask     !< Input/Output: land ice floating mask

      real (kind=RKIND), dimension(:), intent(inout) :: &
         landIceFloatingFraction !< Input/Output: land ice floating fraction

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: iCell
      logical :: grounded

      err = 0

      !$omp parallel
      !$omp do schedule(runtime) private(grounded)
      do iCell = 1, nCellsAll
         ! ice can only float where there is land ice
         grounded = (landIceMask(iCell) == 0)
         if (.not. grounded .and. &
             (landIceDraftForSsh(iCell) < -bottomDepth(iCell))) then
            ! the ice draft lies below the sea floor, so the ocean holds a thin
            ! film under the ice.  When coupled to glc, the ice floats wherever
            ! glc's does, so the film can melt, though it does not freeze (see
            ! ocn_land_ice_in_thin_film).  Otherwise, the ice is grounded.
            if (config_glc_ice_shelf_coupling) then
               grounded = (landIceFloatingFraction(iCell) <= 0.0_RKIND)
            else
               grounded = .true.
            end if
         end if
         if (grounded) then
            landIceFloatingMask(iCell) = 0
            landIceFloatingFraction(iCell) = 0.0_RKIND
         else
            ! keep the floating fraction from its input (the initial condition,
            ! time-varying land-ice forcing or glc), which also sets the land-ice
            ! pressure that decides where the ice is grounded
            landIceFloatingMask(iCell) = 1
         endif
      enddo
      !$omp end do
      !$omp end parallel

   end subroutine ocn_wetting_drying_update_land_ice

end module ocn_wetting_drying

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||

! vim: foldmethod=marker
