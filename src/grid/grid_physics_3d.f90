module grid_physics

  use core_lib
  use type_photon
  use type_grid_cell
  use grid_io, only : read_grid_4d, grid_exists
  use dust_main ! many variables and routines
  use type_dust
  use grid_geometry
  use settings
  use mpi_core
  use mpi_hdf5_io

  implicit none
  save

  private
  public :: setup_grid_physics
  public :: scale_specific_energy_spectrum
  public :: deposit_specific_energy_spectrum
  public :: sublimate_dust
  public :: update_alpha_inv_planck
  public :: check_energy_abs
  public :: update_energy_abs
  public :: update_energy_abs_tot
  public :: select_dust_chi_rho
  public :: select_dust_specific_energy_rho
  public :: emit_from_grid
  public :: precompute_jnu_var
  public :: tau_inv_planck_to_closest_wall
  public :: specific_energy_converged
  public :: trap_on, trap_prepare, trap_emit, trap_report, trap_cond_note, trap_v3_aim

  ! Density (immutable)
  real(dp),allocatable,target, public :: density(:,:)
  real(dp),allocatable, public :: density_original(:,:)

  ! Variable quantities (made public for MPI)
  integer(idp),allocatable, public :: n_photons(:)
  integer(idp),allocatable, public :: last_photon_id(:)
  real(dp),allocatable, public :: specific_energy(:,:)
  real(dp),allocatable, public :: specific_energy_spectrum(:,:,:) 
  real(dp),allocatable, public :: specific_energy_sum(:,:)
  real(dp),allocatable, public :: specific_energy_sum_spectrum(:,:,:)
  ! Frequency bin edges for the specific energy spectrum: n_nu_bins+1
  ! values that define the binning (photons outside the outer edges are not
  ! counted), provided by the Python frontend.
  real(dp),allocatable, public :: nu_bin_edges(:)
  real(dp),allocatable, public :: log_nu_bin_edges(:)

  ! Fraction of the emissivity falling into each frequency bin, for each
  ! emissivity state and dust type - used to distribute energy deposited by
  ! the MRW over the specific energy spectrum. Indexed (bin, state, dust).
  real(dp),allocatable, public :: j_nu_bin_frac(:,:,:)

  real(dp),allocatable, public :: specific_energy_additional(:,:)
  real(dp),allocatable, public :: specific_energy_additional_spectrum(:,:,:)
  real(dp),allocatable, public :: energy_abs_tot(:)
  real(dp),allocatable, public :: minimum_specific_energy(:)

  real(dp), allocatable,target, public :: alpha_inv_planck(:)

  integer, allocatable, public :: jnu_var_id(:,:)
  real(dp), allocatable, public :: jnu_var_frac(:,:)

  logical, allocatable, public :: empty_neighbor(:)

  ! Temporary variables (used for convenience in external modules)
  real(dp), allocatable, public :: tmp_column_density(:)

  !Counting indices
  integer :: id
  integer :: idx 


  type(pdf_discrete_dp) :: absorption

  ! ------------------------------------------------------------------------
  ! TES: trapped-cell escape sampling (DRAFT, untested).  Off unless the
  ! environment variable HYPERION_TRAP_PMAX is set to a probability, e.g.
  ! 1e-3.  A cell is "trapped" when the probability that a re-emitted packet
  ! leaves it, P = sum_k m_k exp(-rho chi_k h), is below that value (m_k =
  ! emissivity mass in frequency bin k, h = HYPERION_TRAP_H (default 0.5)
  ! times the thinnest cell width).  An absorption by the cell's dominant
  ! species is then replaced by (i) the expected deposit of the skipped
  ! absorb/re-emit cycles, (1-P)/P cycles x mean path x kappa, and (ii) a
  ! re-emission drawn from the escaping part of the emissivity, with the next
  ! leg conditioned to reach the cell wall.  See TRAP_ESCAPE_DESIGN.md.
  ! ------------------------------------------------------------------------
  type trap_row_t
     real(dp), allocatable :: ecdf(:)
  end type trap_row_t
  type trap_sp_t
     real(dp), allocatable :: nu(:), chi(:), kappa(:), alb(:)
  end type trap_sp_t
  logical :: trap_on = .false.
  logical :: trap_deposit = .false.
  logical :: trap_checked = .false.
  logical :: trap_iter_active = .false.
  real(dp) :: trap_pmax = 0._dp
  real(dp) :: trap_hfac = 0.5_dp
  integer :: trap_nch = 0
  integer, allocatable :: trap_idx(:)
  integer, allocatable :: trap_sp(:)
  real(dp), allocatable :: trap_dep(:), trap_ncyc(:)
  type(trap_row_t), allocatable :: trap_row(:)
  type(trap_sp_t), allocatable :: trap_tab(:)
  integer(idp) :: trap_n_calls = 0_idp
  real(dp) :: trap_sum_ncyc = 0._dp
  ! TES debugging (plan 2026-11-25 "TES DEBUG"):
  !  HYPERION_TRAP_FIXH2=1     the conditioned leg gets no stock deposit in its own cell (trap_cond_note takes it back) and the
  !                            per-call chain deposit D includes the exact escape-leg term <x exp(-x)> (needs HYPERION_TRAP_CHORDS)
  !  HYPERION_TRAP_DIAG=<pfx>  per rank and Lucy iteration, <pfx>_iterNN_rankNNN.bin = int64 n_cells, int64 n_dust, trap_dg(n_cells,7),
  !                            specific_energy_sum(n_cells,n_dust) (before the MPI collection); trap_dg columns: 1 calls, 2 sum E,
  !                            3 sum E*trap_dep (chain deposit), 4 sum tmin*kappa*E (stock deposit of the conditioned legs in their own
  !                            cell), 5 sum E*tmin (their in-cell path), 6 sum E*r and 8 sum E*r^2 at the emission point (the distance
  !                            to the closest wall of the spherical module also counts the pole cones, so the radius is stored),
  !                            7 sum E*expected skipped cycles
  logical :: trap_fixh2 = .false.
  ! TES v3 prototype (plan 2026-11-25 "TES V3 PROTOTYPE", 1D spherical grids only): the conditioned leg leaves through the wall nearest to
  ! the absorption radius (the entry wall) with probability 1 - T and through the far wall with probability T; T per cell from
  ! HYPERION_TRAP_TFILE (n_cells values, text) or the constant HYPERION_TRAP_TFAR.  The direction is isotropic, conditioned on the first
  ! wall hit being the chosen wall (rejection sampling).  Cell 0-radius cells (balls) always leave through the outer wall.
  logical :: trap_v3 = .false.
  real(dp), allocatable :: trap_tfar(:,:)   ! (n_cells, 2): far-wall probability, column 1 entered at the inner wall, column 2 at the outer wall
  integer(idp) :: trap_v3_n = 0_idp, trap_v3_nfar = 0_idp, trap_v3_nrej = 0_idp
  logical :: trap_diag = .false.
  character(len=256) :: trap_diag_prefix = ''
  integer :: trap_diag_iter = 0
  real(dp), allocatable :: trap_dg(:,:)



contains

  real(dp) function tau_inv_planck_to_closest_wall(p) result(tau)
    implicit none
    type(photon),intent(in) :: p
    tau = alpha_inv_planck(p%icell%ic) * distance_to_closest_wall(p)
  end function tau_inv_planck_to_closest_wall

  integer function select_dust_chi_rho(p) result(id_select)
    implicit none
    type(photon),intent(in) :: p
    if(n_dust == 1) then
       id_select = 1
    else
       do id=1,n_dust
          absorption%pdf(id) = p%current_chi(id) * density(p%icell%ic, id)
       end do
       call find_cdf(absorption)
       id_select = sample_pdf(absorption)
    end if
  end function select_dust_chi_rho

  integer function select_dust_specific_energy_rho(icell) result(id_select)
    implicit none
    type(grid_cell),intent(in) :: icell
    do id=1,n_dust
       absorption%pdf(id) = specific_energy(icell%ic, id) * density(icell%ic, id)
    end do
    call find_cdf(absorption)
    id_select = sample_pdf(absorption)
  end function select_dust_specific_energy_rho

  subroutine setup_grid_physics(group, use_mrw, use_pda, compute_specific_energy_spectrum)

    implicit none

    integer(hid_t),intent(in) :: group
    logical,intent(in) :: use_mrw, use_pda, compute_specific_energy_spectrum
    integer :: n_nu_bins

    ! specific_energy_spectrum is binned onto the frequency bins defined by
    ! the bin edges provided by the Python frontend. The spectrum arrays are
    ! only allocated when the frequency-resolved specific energy is actually
    ! requested (they can be large), so all whole-array operations on them
    ! are guarded by allocated() or compute_specific_energy_spectrum checks.
    if (compute_specific_energy_spectrum) then
       n_nu_bins = size(specific_energy_spectrum_bin_edges) - 1
       if (any(specific_energy_spectrum_bin_edges(2:) <= specific_energy_spectrum_bin_edges(:n_nu_bins))) then
          call error("setup_grid_physics", "specific_energy_spectrum_bin_edges should be strictly increasing")
       end if
    else
       n_nu_bins = 0
    end if
    ! Density
    allocate(density(geo%n_cells, n_dust))
    allocate(specific_energy(geo%n_cells, n_dust))
    if (compute_specific_energy_spectrum) then
       allocate(specific_energy_spectrum(geo%n_cells,n_dust,n_nu_bins))
       ! initialize: this array is only fully populated later (from the
       ! photon deposits, or from the minimum specific energy), but with
       ! specific_energy_type='additional' it is COPIED into
       ! specific_energy_additional_spectrum before that happens -- copying
       ! an uninitialized allocation injects heap garbage into the
       ! frequency-resolved output at every iteration.
       specific_energy_spectrum = 0._dp
    end if

    if(n_dust > 0) then

       if(main_process()) write(*,'(" [grid_physics] reading density grid")')

       ! Read in density
       call read_grid_4d(group, 'density', density, geo)

       ! Check number of dust types for density
       if(size(density, 2).ne.n_dust) call error("setup_grid","density array has wrong number of dust types")

       ! Reset density to zero in masked cells
       if(geo%masked) then
          if(main_process()) write(*, '(" [grid_physics] applying mask to density grid")')
          do id=1,n_dust
             where(.not.geo%mask)
                density(:, id) = 0.
             end where
          end do
       end if

       ! If density difference is requested, save original density
       if(output_density_diff.ne.'none') then
          allocate(density_original(geo%n_cells, n_dust))
          density_original = density
       end if

       if(main_process()) write(*,'(" [grid_physics] reading minimum_specific_energy")')

       ! Read in minimum specific energy
       if(mp_exists_keyword(group, '.', 'minimum_specific_energy')) then
          call mp_read_keyword_vector_auto(group, '.', 'minimum_specific_energy', minimum_specific_energy)
       else
          allocate(minimum_specific_energy(n_dust))
          minimum_specific_energy = 0.
       end if

       if(grid_exists(group, 'specific_energy')) then

          if(main_process()) write(*,'(" [grid_physics] reading specific_energy grid")')

          ! Read in specific_energy
          call read_grid_4d(group, 'specific_energy', specific_energy, geo)

          ! Check number of dust types for specific_energy
          if(size(specific_energy, 2).ne.n_dust) call error("setup_grid","specific_energy array has wrong number of dust types")



          ! Reset specific energy to zero in masked cells
          if(geo%masked) then
             if(main_process()) write(*, '(" [grid_physics] applying mask to specific_energy grid")')
             do id=1,n_dust
                where(.not.geo%mask)
                   specific_energy(:, id) = 0.
                end where
                
                if (compute_specific_energy_spectrum) then
                   do idx=1,n_nu_bins
                      where(.not.geo%mask)
                         specific_energy_spectrum(:, id, idx) = 0.
                      endwhere
                   end do
                end if

             end do
          end if

          if(trim(specific_energy_type) == 'additional') then
             allocate(specific_energy_additional(geo%n_cells, n_dust))
             if (compute_specific_energy_spectrum) then 
                allocate(specific_energy_additional_spectrum(geo%n_cells,n_dust,n_nu_bins))
             end if
             ! We store a copy of the initial specific energy in a separate
             ! array, and we set the specific energy to the minimum specific
             ! energy. After the first iteration, specific_energy will get
             ! re-calculated and we will then add specific_energy_additional
             specific_energy_additional = specific_energy
             if (compute_specific_energy_spectrum) then
                specific_energy_additional_spectrum = specific_energy_spectrum
             end if
             do id=1,n_dust
                specific_energy(:,id) = minimum_specific_energy(id)
                
                if (compute_specific_energy_spectrum) then
                   do idx=1,n_nu_bins
                      specific_energy_spectrum(:,id,idx) = minimum_specific_energy(id)
                   end do
                end if

            end do
          end if


       else

          if(trim(specific_energy_type) == 'additional') then
             call error("setup_grid", "cannot specify specific_energy_type since specific_energy was not given")
          end if

          ! Set all specific_energy to minimum requested
          do id=1,n_dust
             specific_energy(:,id) = minimum_specific_energy(id)

             if (compute_specific_energy_spectrum) then
                do idx = 1,n_nu_bins
                   specific_energy_spectrum(:,id,idx) = minimum_specific_energy(id)
                end do
             end if

          end do

       end if

    end if

    ! Column density for peeling-off
    allocate(tmp_column_density(n_dust))

    ! Specific energy summation
    allocate(specific_energy_sum(geo%n_cells, n_dust))
    specific_energy_sum = 0._dp

    ! Set up basics for the frequency-resolved specific energy
    if (compute_specific_energy_spectrum) then
       allocate(specific_energy_sum_spectrum(geo%n_cells, n_dust, n_nu_bins))
       specific_energy_sum_spectrum = 0._dp
    end if

    ! Cache the frequency bins (and the log of the edges) once so they do
    ! not have to be rebuilt for every photon. Photons are binned by
    ! locating their frequency in the bin edges in log space (see
    ! grid_propagate).
    if (compute_specific_energy_spectrum) then
       allocate(nu_bin_edges(n_nu_bins+1))
       nu_bin_edges = specific_energy_spectrum_bin_edges
       allocate(log_nu_bin_edges(n_nu_bins+1))
       log_nu_bin_edges = log10(nu_bin_edges)

       call setup_j_nu_bin_fractions()
    end if

    ! Total energy absorbed
    allocate(energy_abs_tot(n_dust))
    energy_abs_tot = 0._dp

    ! Update energy absorbed in each cell to check bounds and update total
    call check_energy_abs()

    ! Emissivity index and interpolation fraction
    allocate(jnu_var_id(geo%n_cells, n_dust))
    allocate(jnu_var_frac(geo%n_cells, n_dust))

    ! Modified Random Walk
    if(use_mrw) then

       ! Rosseland extinction coefficient
       allocate(alpha_inv_planck(geo%n_cells))
       alpha_inv_planck = 0._dp

    end if

    ! Partial Diffusion Approximation
    if(use_pda .or. trim(output_n_photons) .ne. 'none') then

       ! Number of photons in each cell
       allocate(n_photons(geo%n_cells))
       n_photons = 0

       ! ID of last photon in each cell
       allocate(last_photon_id(geo%n_cells))
       last_photon_id = 0

    end if

    ! Create PDF for absorption in each cell
    call allocate_pdf(absorption,n_dust)

  end subroutine setup_grid_physics

  subroutine setup_j_nu_bin_fractions()

    ! Pre-compute, for each dust type and emissivity state, the fraction of
    ! the emissivity falling into each frequency bin, stored in
    ! j_nu_bin_frac. This is used to distribute the energy deposited by the
    ! MRW over the specific energy spectrum without sampling.

    implicit none

    integer :: id, iv, n_jnu_max

    n_jnu_max = 0
    do id=1,n_dust
       n_jnu_max = max(n_jnu_max, d(id)%n_jnu)
    end do
    allocate(j_nu_bin_frac(size(nu_bin_edges)-1, n_jnu_max, n_dust))
    j_nu_bin_frac = 0._dp
    do id=1,n_dust
       do iv=1,d(id)%n_jnu
          j_nu_bin_frac(:, iv, id) = get_j_nu_bin_fractions(d(id), iv, nu_bin_edges)
       end do
    end do

  end subroutine setup_j_nu_bin_fractions

  subroutine scale_specific_energy_spectrum(ic, id, factor)

    ! Multiply the frequency-resolved specific energy of a cell and dust
    ! type by the given factor, preserving the spectral shape. Does nothing
    ! if the frequency-resolved specific energy is not being computed.

    implicit none

    integer,intent(in) :: ic, id
    real(dp),intent(in) :: factor

    if(.not.compute_specific_energy_spectrum) return

    specific_energy_spectrum(ic, id, :) = specific_energy_spectrum(ic, id, :) * factor

  end subroutine scale_specific_energy_spectrum

  subroutine deposit_specific_energy_spectrum(ic, id, energy)

    ! Add energy to the frequency-resolved specific energy of a cell and
    ! dust type, distributed over the frequency bins according to the local
    ! emissivity (pre-computed in j_nu_bin_frac), interpolating between the
    ! two adjacent emissivity states. This is used by the MRW, for which
    ! the radiation field is Planckian, so the absorbed energy is
    ! distributed in frequency as kappa_nu * B_nu, which is the local
    ! emissivity. No frequency sampling is involved, so computing the
    ! spectrum does not affect the random number stream. Does nothing if
    ! the frequency-resolved specific energy is not being computed.

    implicit none

    integer,intent(in) :: ic, id
    real(dp),intent(in) :: energy

    integer :: iv
    real(dp) :: fr

    if(.not.compute_specific_energy_spectrum) return

    iv = jnu_var_id(ic, id)
    fr = jnu_var_frac(ic, id)

    specific_energy_sum_spectrum(ic, id, :) = specific_energy_sum_spectrum(ic, id, :) &
         & + energy * ((1._dp - fr) * j_nu_bin_frac(:, iv, id) + fr * j_nu_bin_frac(:, iv + 1, id))

  end subroutine deposit_specific_energy_spectrum

  subroutine update_alpha_inv_planck()

    ! Optimization: could pre-compute alpha_inv_planck just for masked (valid) cells

    implicit none

    integer :: ic

    if(main_process()) write(*,'(" [grid_physics] pre-computing Rosseland absorption coefficient")')
    alpha_inv_planck = 0._dp

    do ic=1,geo%n_cells
       do id=1,n_dust
          if(density(ic, id) > 0._dp) then
             alpha_inv_planck(ic) = alpha_inv_planck(ic) &
                  & + density(ic,id) &
                  & * chi_inv_planck(id, specific_energy(ic,id))
          end if
       end do
    end do

  end subroutine update_alpha_inv_planck

  subroutine sublimate_dust()

    implicit none
    integer :: ic, id
    integer :: reset
    integer :: n_nu_bins

    n_nu_bins = 0
    if (compute_specific_energy_spectrum) n_nu_bins = size(specific_energy_spectrum, 3)

    do id=1,n_dust

       reset = 0

       select case(d(id)%sublimation_mode)
       case(1)

          do ic=1,geo%n_cells
             if(specific_energy(ic, id) > d(id)%sublimation_specific_energy) then
                density(ic, id) = 0.
                specific_energy(ic, id) = minimum_specific_energy(id)
                reset = reset + 1

                if (compute_specific_energy_spectrum) then
                   do idx=1,n_nu_bins
                      specific_energy_spectrum(ic,id,idx) = minimum_specific_energy(id)
                   end do
                end if

             end if
             
          end do
          if(reset > 0) write(*,'(" [sublimate_dust] dust removed in ",I0," cells")') reset

       case(2)

          do ic=1,geo%n_cells
             if (specific_energy(ic,id) > d(id)%sublimation_specific_energy) then
                density(ic,id) = density(ic,id) &
                     & * d(id)%sublimation_specific_energy / specific_energy(ic, id) &
                     & * (chi_rosseland(id, specific_energy(ic,id)) &
                     & / chi_rosseland(id, d(id)%sublimation_specific_energy))**2

                call scale_specific_energy_spectrum(ic, id, &
                     & d(id)%sublimation_specific_energy / specific_energy(ic, id))

                specific_energy(ic,id) = d(id)%sublimation_specific_energy
                reset = reset + 1

             end if
          end do

          if(reset > 0) write(*,'(" [sublimate_dust] density reset due to sublimation in ",I0," cells")') reset

       case(3)

          do ic=1,geo%n_cells
             if(specific_energy(ic, id) > d(id)%sublimation_specific_energy) then

                call scale_specific_energy_spectrum(ic, id, &
                     & d(id)%sublimation_specific_energy / specific_energy(ic, id))

                specific_energy(ic, id) = d(id)%sublimation_specific_energy
                reset = reset + 1

             end if
          end do

          if(reset > 0) write(*,'(" [sublimate_dust] capping dust specific_energy in ",I0," cells")') reset

       end select

    end do

    call update_energy_abs_tot()

    call check_energy_abs()

  end subroutine sublimate_dust

  subroutine update_energy_abs(scale)

    implicit none

    real(dp), intent(in) :: scale

    integer :: id,idx
    integer :: n_nu_bins

    n_nu_bins = 0
    if (compute_specific_energy_spectrum) n_nu_bins = size(specific_energy_spectrum, 3)

    if(main_process()) write(*,'(" [grid_physics] updating energy_abs")')

    do id=1,n_dust
       specific_energy(:,id) = specific_energy_sum(:,id) * scale / geo%volume
       
       if (compute_specific_energy_spectrum) then
          do idx=1,n_nu_bins
             specific_energy_spectrum(:,id,idx) = specific_energy_sum_spectrum(:,id,idx) * scale/geo%volume
             where(geo%volume == 0._dp)
                specific_energy_spectrum(:,id,idx) = 0._dp
             end where
          end do
       end if


       where(geo%volume == 0._dp)
          specific_energy(:,id) = 0._dp
       end where
    end do

    if(count(specific_energy==0.and.density>0.) > 0) then
       write(*,'(" [update_energy_abs] ",I0," cells have no energy")') count(specific_energy==0.and.density>0.)
    end if


    ! Add in additional source of heating
    if(trim(specific_energy_type) == 'additional') then
       if(main_process()) write(*,'(" [grid_physics] adding additional heating source")')
       specific_energy = specific_energy + specific_energy_additional

       
       if (compute_specific_energy_spectrum) then 
          specific_energy_spectrum = specific_energy_spectrum + specific_energy_additional_spectrum
       end if

    end if

    call update_energy_abs_tot()

    call check_energy_abs()

  end subroutine update_energy_abs

  subroutine check_energy_abs()

    implicit none

    integer :: id

    if(main_process()) write(*,'(" [grid_physics] checking energy_abs")')

    do id=1,n_dust

       if(any(specific_energy(:,id) < minimum_specific_energy(id))) then
          if(main_process()) call warn("update_energy_abs","specific_energy below minimum requested in some cells - resetting")
          where(specific_energy(:,id) < minimum_specific_energy(id))
             specific_energy(:,id) = minimum_specific_energy(id)
             
 
          end where

       end if

       if(any(specific_energy(:,id) < d(id)%specific_energy(1))) then
          if(enforce_energy_range) then
             if(main_process()) call warn("update_energy_abs","specific_energy below minimum allowed in some cells - resetting")
             where(specific_energy(:,id) < d(id)%specific_energy(1))
                specific_energy(:,id) = d(id)%specific_energy(1)
                
              end where
          else
             if(main_process()) call warn("update_energy_abs","specific_energy below minimum allowed in some cells - will pick closest emissivities")
          end if
       end if

       if(any(specific_energy(:,id) > d(id)%specific_energy(d(id)%n_e))) then
          if(enforce_energy_range) then
             if(main_process()) call warn("update_energy_abs","specific_energy above maximum allowed in some cells - resetting")
             where(specific_energy(:,id) > d(id)%specific_energy(d(id)%n_e))
                specific_energy(:,id) = d(id)%specific_energy(d(id)%n_e)

             end where
          else
             if(main_process()) call warn("update_energy_abs","specific_energy above maximum allowed in some cells - will pick closest emissivities")
          end if
       end if

    end do

    call update_energy_abs_tot()

  end subroutine check_energy_abs

  subroutine update_energy_abs_tot()
    implicit none
    if(main_process()) write(*,'(" [grid_physics] updating energy_abs_tot")')
    do id=1,n_dust
       energy_abs_tot(id) = sum(specific_energy(:,id)*density(:,id)*geo%volume)
    end do
  end subroutine update_energy_abs_tot

  subroutine precompute_jnu_var()

    ! Optimization: could pre-compute jnu_var_id and jnu_var_frac just for masked (valid) cells

    implicit none

    integer :: ic,id

    if(main_process()) write(*,'(" [grid_physics] pre-computing jnu_var")')

    do ic=1,geo%n_cells
       do id=1,n_dust
          call dust_jnu_var_pos_frac(d(id),specific_energy(ic,id),jnu_var_id(ic,id),jnu_var_frac(ic,id))
       end do
    end do

  end subroutine precompute_jnu_var


  ! ------------------------------------------------------------------------
  ! TES helpers
  ! ------------------------------------------------------------------------

  real(dp) function trap_g(x) result(g)
    ! g(x) = 1 - (1 + x) exp(-x): (probability of interacting inside a path of
    ! optical depth x) x (mean path / (1 / rho chi)), the deposit weight of an
    ! absorbed leg
    implicit none
    real(dp), intent(in) :: x
    if(x < 1.e-3_dp) then
       g = 0.5_dp * x * x * (1._dp - 2._dp * x / 3._dp)
    else
       g = 1._dp - (1._dp + x) * exp(-x)
    end if
  end function trap_g

  function trap_loglog_clamped(x, y, xnew) result(ynew)
    ! log-log interpolation with the target frequencies clamped to the table range
    ! (the emissivity frequency grid of a species can extend beyond its opacity table)
    implicit none
    real(dp), intent(in) :: x(:), y(:), xnew(:)
    real(dp) :: ynew(size(xnew))
    ynew = interp1d_loglog(x, y, min(max(xnew, x(1)), x(size(x))))
  end function trap_loglog_clamped

  function trap_loglin_clamped(x, y, xnew) result(ynew)
    ! as above, linear in y (albedo can be zero)
    implicit none
    real(dp), intent(in) :: x(:), y(:), xnew(:)
    real(dp) :: ynew(size(xnew))
    ynew = interp1d_loglin(x, y, min(max(xnew, x(1)), x(size(x))))
  end function trap_loglin_clamped

  subroutine trap_bin(chi1, chi2, kap1, kap2, alb1, alb2, rho, h, pesc, dep, alb)
    ! Simpson average over a frequency bin (opacities log-interpolated between
    ! the nodes, as update_optconsts does) of the probability pesc that a leg
    ! leaves a cell of escape length h without interacting, and of the mean
    ! deposit kappa * path / (1 - albedo) of a leg that interacts [cm3/g] (times
    ! the probability of interacting).  alb = bin-average albedo.
    implicit none
    real(dp), intent(in)  :: chi1, chi2, kap1, kap2, alb1, alb2, rho, h
    real(dp), intent(out) :: pesc, dep, alb
    integer :: q
    real(dp) :: t, wq, chit, kapt, albt, x
    pesc = 0._dp
    dep = 0._dp
    alb = 0._dp
    do q=1,3
       t = 0.5_dp * real(q - 1, dp)
       wq = merge(4._dp / 6._dp, 1._dp / 6._dp, q == 2)
       if(chi1 > 0._dp .and. chi2 > 0._dp) then
          chit = chi1**(1._dp - t) * chi2**t
       else
          chit = (1._dp - t) * chi1 + t * chi2
       end if
       if(kap1 > 0._dp .and. kap2 > 0._dp) then
          kapt = kap1**(1._dp - t) * kap2**t
       else
          kapt = (1._dp - t) * kap1 + t * kap2
       end if
       albt = (1._dp - t) * alb1 + t * alb2
       x = rho * chit * h
       pesc = pesc + wq * exp(-x)
       if(chit > 0._dp) dep = dep + wq * trap_g(x) * kapt / (rho * chit * (1._dp - albt))
       alb = alb + wq * albt
    end do
  end subroutine trap_bin

  subroutine trap_bin_chords(chi1, chi2, kap1, kap2, alb1, alb2, rho, chord, nch, pesc, dep, alb, desc)
    ! As trap_bin, but the escape probability and the deposit are averaged over
    ! a sample of nch chord lengths (emission point uniform in the cell volume,
    ! isotropic direction, distance to the cell wall) instead of one chord h.
    implicit none
    real(dp), intent(in)  :: chi1, chi2, kap1, kap2, alb1, alb2, rho
    integer, intent(in)   :: nch
    real(dp), intent(in)  :: chord(nch)
    real(dp), intent(out) :: pesc, dep, alb, desc
    integer :: q, i
    real(dp) :: t, wq, chit, kapt, albt, w, x, ps, gs, xs
    pesc = 0._dp
    dep = 0._dp
    alb = 0._dp
    desc = 0._dp     ! expected stock deposit of the leg that reaches the wall (x exp(-x) kappa / (rho chi)), used by HYPERION_TRAP_FIXH2
    do q=1,3
       t = 0.5_dp * real(q - 1, dp)
       wq = merge(4._dp / 6._dp, 1._dp / 6._dp, q == 2)
       if(chi1 > 0._dp .and. chi2 > 0._dp) then
          chit = chi1**(1._dp - t) * chi2**t
       else
          chit = (1._dp - t) * chi1 + t * chi2
       end if
       if(kap1 > 0._dp .and. kap2 > 0._dp) then
          kapt = kap1**(1._dp - t) * kap2**t
       else
          kapt = (1._dp - t) * kap1 + t * kap2
       end if
       albt = (1._dp - t) * alb1 + t * alb2
       w = rho * chit
       ps = 0._dp
       gs = 0._dp
       xs = 0._dp
       do i=1,nch
          x = w * chord(i)
          ps = ps + exp(-x)
          gs = gs + trap_g(x)
          xs = xs + x * exp(-x)
       end do
       pesc = pesc + wq * ps / real(nch, dp)
       if(chit > 0._dp) dep = dep + wq * (gs / real(nch, dp)) * kapt / (w * (1._dp - albt))
       if(chit > 0._dp) desc = desc + wq * (xs / real(nch, dp)) * kapt / w
       alb = alb + wq * albt
    end do
  end subroutine trap_bin_chords

  subroutine trap_sample_chords(ic, nch, chord)
    ! Chord lengths for nch random emission points (uniform in the cell volume)
    ! and isotropic directions: distance from the point to the cell wall along
    ! the direction.  Uses the random number generator of the calling rank, so
    ! the tables differ slightly between ranks (sampling noise only).
    implicit none
    integer, intent(in) :: ic, nch
    real(dp), intent(out) :: chord(nch)
    integer :: i
    type(photon) :: p
    type(angle3d_dp) :: a
    type(wall_id) :: id_min
    logical :: radial
    real(dp) :: tmin
    p%icell = new_grid_cell(ic, geo)
    do i=1,nch
       call random_position_cell(p%icell, p%r)
       call random_sphere_angle3d(a)
       call angle3d_to_vector3d(a, p%v)
       p%on_wall = .false.
       p%on_wall_id = no_wall
       radial = (p%r .dot. p%v) > 0.
       call find_wall(p, radial, tmin, id_min)
       if(id_min == no_wall) call error("trap_sample_chords", "no wall found for a sampled chord")
       chord(i) = tmin
    end do
  end subroutine trap_sample_chords

  subroutine trap_prepare(deposit)

    ! Build, for the current specific energies, the list of trapped cells and
    ! for each the expected deposit of the skipped cycles and the CDF of the
    ! escaping emissivity.  Every rank computes the same tables.

    implicit none

    logical, intent(in) :: deposit
    character(len=64) :: buf
    integer :: blen, bstat
    integer :: ic, s, k, n, nt, idom, jid, idir, n_cand, n_mixed, n_opaque, n_scat
    real(dp) :: rho, h, hmin, mk, pbar, num, frac, score, best, pe, dp_, ab, amass, de_, numesc
    real(dp), allocatable :: ec(:), chi_s(:), pbar_list(:), chord(:)
    integer, allocatable :: tmp_sp(:)
    real(dp), allocatable :: tmp_dep(:), tmp_ncyc(:)
    type(trap_row_t), allocatable :: rows(:)
    type(grid_cell) :: cell
    logical :: eligible
    real(dp) :: tfar_const
    character(len=512) :: tfile
    integer :: tunit, itf

    if(.not.trap_checked) then
       trap_checked = .true.
       call get_environment_variable('HYPERION_TRAP_PMAX', buf, blen, bstat)
       if(bstat == 0 .and. blen > 0) then
          read(buf, *) trap_pmax
          trap_on = trap_pmax > 0._dp
       end if
       call get_environment_variable('HYPERION_TRAP_H', buf, blen, bstat)
       if(bstat == 0 .and. blen > 0) read(buf, *) trap_hfac
       call get_environment_variable('HYPERION_TRAP_CHORDS', buf, blen, bstat)
       if(bstat == 0 .and. blen > 0) read(buf, *) trap_nch
       call get_environment_variable('HYPERION_TRAP_FIXH2', buf, blen, bstat)
       if(bstat == 0 .and. blen > 0) trap_fixh2 = trap_on
       call get_environment_variable('HYPERION_TRAP_DIAG', trap_diag_prefix, blen, bstat)
       if(bstat == 0 .and. blen > 0) trap_diag = trap_on
       if(trap_fixh2 .and. trap_nch <= 0) call error("trap_prepare", "HYPERION_TRAP_FIXH2 needs HYPERION_TRAP_CHORDS > 0")
       call get_environment_variable('HYPERION_TRAP_TFAR', buf, blen, bstat)
       if(bstat == 0 .and. blen > 0 .and. trap_on) then
          trap_v3 = .true.
          allocate(trap_tfar(geo%n_cells, 2))
          read(buf, *) tfar_const
          trap_tfar = tfar_const
       end if
       call get_environment_variable('HYPERION_TRAP_TFILE', tfile, blen, bstat)
       if(bstat == 0 .and. blen > 0 .and. trap_on) then
          trap_v3 = .true.
          if(.not.allocated(trap_tfar)) allocate(trap_tfar(geo%n_cells, 2))
          open(newunit=tunit, file=trim(tfile), status='old', action='read')
          do itf = 1, geo%n_cells
             read(tunit, *) trap_tfar(itf, 1), trap_tfar(itf, 2)
          end do
          close(tunit)
       end if
       if(trap_v3) then
          if(geo%n2 /= 1 .or. geo%n3 /= 1 .or. geo%type /= 'sph_pol') call error("trap_prepare", "the TES v3 prototype exit needs a 1D spherical grid (one theta and one phi cell)")
          if(.not.trap_fixh2) call error("trap_prepare", "the TES v3 prototype exit needs HYPERION_TRAP_FIXH2")
       end if
    end if

    trap_iter_active = .false.
    if(.not.trap_on) return

    if(compute_specific_energy_spectrum) call error("trap_prepare", "HYPERION_TRAP_PMAX is not implemented together with the specific-energy spectrum")

    if(.not.allocated(trap_tab)) then
       allocate(trap_tab(n_dust))
       do s=1,n_dust
          trap_tab(s)%nu = d(s)%j_nu(1)%x
          trap_tab(s)%chi = trap_loglog_clamped(d(s)%nu, d(s)%chi_nu, trap_tab(s)%nu)
          trap_tab(s)%kappa = trap_loglog_clamped(d(s)%nu, d(s)%kappa_nu, trap_tab(s)%nu)
          trap_tab(s)%alb = trap_loglin_clamped(d(s)%nu, d(s)%albedo_nu, trap_tab(s)%nu)
       end do
    end if

    if(allocated(trap_idx)) deallocate(trap_idx, trap_sp, trap_dep, trap_ncyc, trap_row)
    allocate(trap_idx(geo%n_cells))
    trap_idx = 0
    allocate(tmp_sp(geo%n_cells), tmp_dep(geo%n_cells), tmp_ncyc(geo%n_cells), rows(geo%n_cells), pbar_list(geo%n_cells))

    nt = 0
    n_cand = 0
    n_mixed = 0
    n_opaque = 0
    n_scat = 0

    do ic=1,geo%n_cells

       if(geo%volume(ic) <= 0._dp) cycle

       ! Dominant species of the cell
       idom = 0
       best = 0._dp
       do s=1,n_dust
          if(density(ic, s) > 0._dp) then
             score = density(ic, s) * sum(trap_tab(s)%chi) / real(size(trap_tab(s)%chi), dp)
             if(score > best) then
                best = score
                idom = s
             end if
          end if
       end do
       if(idom == 0) cycle
       n_cand = n_cand + 1

       ! Every other species must be negligible (< 5 %) at every node
       eligible = .true.
       do s=1,n_dust
          if(s == idom .or. density(ic, s) <= 0._dp) cycle
          chi_s = trap_loglog_clamped(d(s)%nu, d(s)%chi_nu, trap_tab(idom)%nu)
          if(any(density(ic, s) * chi_s > 0.05_dp * density(ic, idom) * trap_tab(idom)%chi)) then
             eligible = .false.
             exit
          end if
       end do
       if(.not.eligible) then
          n_mixed = n_mixed + 1
          cycle
       end if

       rho = density(ic, idom)
       cell = new_grid_cell(ic, geo)
       hmin = huge(1._dp)
       do idir=1,geo%n_dim
          hmin = min(hmin, cell_width(cell, idir))
       end do
       h = trap_hfac * hmin
       if(trap_nch > 0) then
          if(.not.allocated(chord)) allocate(chord(trap_nch))
          call trap_sample_chords(ic, trap_nch, chord)
       end if

       jid = jnu_var_id(ic, idom)
       frac = jnu_var_frac(ic, idom)
       n = size(trap_tab(idom)%nu)

       allocate(ec(n))
       ec(1) = 0._dp
       pbar = 0._dp
       num = 0._dp
       numesc = 0._dp
       amass = 0._dp
       do k=1,n-1
          mk = (1._dp - frac) * (d(idom)%j_nu(jid)%cdf(k+1) - d(idom)%j_nu(jid)%cdf(k)) &
               & + frac * (d(idom)%j_nu(jid+1)%cdf(k+1) - d(idom)%j_nu(jid+1)%cdf(k))
          if(trap_nch > 0) then
             call trap_bin_chords(trap_tab(idom)%chi(k), trap_tab(idom)%chi(k+1), &
                  &        trap_tab(idom)%kappa(k), trap_tab(idom)%kappa(k+1), &
                  &        trap_tab(idom)%alb(k), trap_tab(idom)%alb(k+1), rho, chord, trap_nch, pe, dp_, ab, de_)
             numesc = numesc + mk * de_
          else
             call trap_bin(trap_tab(idom)%chi(k), trap_tab(idom)%chi(k+1), &
                  &        trap_tab(idom)%kappa(k), trap_tab(idom)%kappa(k+1), &
                  &        trap_tab(idom)%alb(k), trap_tab(idom)%alb(k+1), rho, h, pe, dp_, ab)
          end if
          pbar = pbar + mk * pe
          num = num + mk * dp_
          amass = amass + mk * ab
          ec(k+1) = ec(k) + mk * pe
       end do

       if(pbar >= trap_pmax .or. pbar < 1.e-30_dp) then
          if(pbar < 1.e-30_dp) n_opaque = n_opaque + 1
          deallocate(ec)
          cycle
       end if
       if(amass > 0.05_dp) then
          n_scat = n_scat + 1
          deallocate(ec)
          cycle
       end if

       nt = nt + 1
       trap_idx(ic) = nt
       tmp_sp(nt) = idom
       if(trap_fixh2) then
          tmp_dep(nt) = (num + numesc) / pbar
       else
          tmp_dep(nt) = num / pbar
       end if
       tmp_ncyc(nt) = (1._dp - pbar) / pbar
       pbar_list(nt) = pbar
       ec = ec / ec(n)
       call move_alloc(ec, rows(nt)%ecdf)

    end do

    allocate(trap_sp(nt), trap_dep(nt), trap_ncyc(nt), trap_row(nt))
    trap_sp = tmp_sp(1:nt)
    trap_dep = tmp_dep(1:nt)
    trap_ncyc = tmp_ncyc(1:nt)
    do k=1,nt
       call move_alloc(rows(k)%ecdf, trap_row(k)%ecdf)
    end do

    trap_deposit = deposit
    trap_iter_active = .true.
    if(trap_diag .and. deposit) then
       if(.not.allocated(trap_dg)) allocate(trap_dg(geo%n_cells, 8))
       trap_dg = 0._dp
       trap_diag_iter = trap_diag_iter + 1
    end if
    trap_n_calls = 0_idp
    trap_sum_ncyc = 0._dp

    if(main_process()) then
       if(trap_nch > 0) then
          write(*,'(" [trap] ",I0," of ",I0," cells with one dominant species are trapped (P < ",ES8.1,", chord-sampled escape, ",I0," chords per cell); ",I0," mixed-species, ",I0," scattering and ",I0," fully opaque cells left alone")') &
               & nt, n_cand, trap_pmax, trap_nch, n_mixed, n_scat, n_opaque
       else
          write(*,'(" [trap] ",I0," of ",I0," cells with one dominant species are trapped (P < ",ES8.1,", h = ",F5.2," x thinnest width); ",I0," mixed-species, ",I0," scattering and ",I0," fully opaque cells left alone")') &
               & nt, n_cand, trap_pmax, trap_hfac, n_mixed, n_scat, n_opaque
       end if
       if(nt > 0) write(*,'(" [trap] P min / median / max ",3ES10.2,";  expected cycles skipped per absorption: median ",ES10.2,", max ",ES10.2)') &
            & minval(pbar_list(1:nt)), pbar_list(max(1,nt/2)), maxval(pbar_list(1:nt)), trap_ncyc(max(1,nt/2)), maxval(trap_ncyc)
    end if

  end subroutine trap_prepare

  logical function trap_emit(ic, id_abs, energy, nu, a) result(applied)

    ! Called at an absorption.  If the cell is trapped and the absorber is its
    ! dominant species, deposit the skipped cycles and draw the re-emitted
    ! frequency from the escaping emissivity; direction isotropic.

    implicit none

    integer, intent(in) :: ic, id_abs
    real(dp), intent(in) :: energy
    real(dp), intent(out) :: nu
    type(angle3d_dp), intent(out) :: a
    integer :: it, k, n
    real(dp) :: xi, t, e1, e2

    applied = .false.
    nu = 0._dp
    if(.not.trap_iter_active) return
    it = trap_idx(ic)
    if(it == 0) return
    if(id_abs /= trap_sp(it)) return

    n = size(trap_row(it)%ecdf)
    call random(xi)
    k = locate(trap_row(it)%ecdf, xi)
    k = max(1, min(k, n - 1))
    e1 = trap_row(it)%ecdf(k)
    e2 = trap_row(it)%ecdf(k+1)
    if(e2 > e1) then
       t = (xi - e1) / (e2 - e1)
    else
       t = 0.5_dp
    end if
    t = max(0._dp, min(1._dp, t))
    nu = trap_tab(id_abs)%nu(k) * (trap_tab(id_abs)%nu(k+1) / trap_tab(id_abs)%nu(k))**t

    call random_sphere_angle3d(a)

    if(trap_deposit) specific_energy_sum(ic, id_abs) = specific_energy_sum(ic, id_abs) + trap_dep(it) * energy
    if(trap_diag .and. trap_deposit) then
       trap_dg(ic, 1) = trap_dg(ic, 1) + 1._dp
       trap_dg(ic, 2) = trap_dg(ic, 2) + energy
       trap_dg(ic, 3) = trap_dg(ic, 3) + trap_dep(it) * energy
       trap_dg(ic, 7) = trap_dg(ic, 7) + trap_ncyc(it) * energy
    end if

    trap_n_calls = trap_n_calls + 1_idp
    trap_sum_ncyc = trap_sum_ncyc + trap_ncyc(it)
    applied = .true.

  end function trap_emit

  subroutine trap_v3_aim(p)
    ! TES v3 prototype: replace the isotropic direction of the conditioned leg by one that leaves the cell through the chosen wall.
    implicit none
    type(photon), intent(inout) :: p
    integer :: ic, i1, itry
    real(dp) :: r1, r2, rr, xi, tmin
    logical :: far, near_inner, want_inner, ok, radial
    type(wall_id) :: id_min

    if(.not.trap_v3) return
    ic = p%icell%ic
    i1 = p%icell%i1
    r1 = geo%w1(i1)
    r2 = geo%w1(i1 + 1)
    rr = sqrt(p%r%x * p%r%x + p%r%y * p%r%y + p%r%z * p%r%z)
    call random(xi)
    near_inner = (rr - r1) < (r2 - rr)
    ! the wall nearest the absorption point stands in for the wall the packet came in through
    if(near_inner) then
       far = xi < trap_tfar(ic, 1)
    else
       far = xi < trap_tfar(ic, 2)
    end if
    if(r1 <= 0._dp) then
       want_inner = .false.
       far = .true.
    else
       want_inner = (near_inner .neqv. far)
    end if
    trap_v3_n = trap_v3_n + 1_idp
    if(far) trap_v3_nfar = trap_v3_nfar + 1_idp
    do itry = 1, 100000
       radial = (p%r .dot. p%v) > 0.
       call find_wall(p, radial, tmin, id_min)
       if(id_min == no_wall) return
       if(want_inner) then
          ok = (id_min%w1 == -1)
       else
          ok = (id_min%w1 == +1)
       end if
       if(ok) return
       trap_v3_nrej = trap_v3_nrej + 1_idp
       call random_sphere_angle3d(p%a)
       call angle3d_to_vector3d(p%a, p%v)
    end do
    call error("trap_v3_aim", "no direction reaches the chosen wall")
  end subroutine trap_v3_aim

  subroutine trap_cond_note(p, tmin)
    ! Called by trap_tau_wall for a conditioned leg that will cross the cell wall after tmin: the stock deposit it will make in its
    ! own cell is tmin * kappa * E per species.  HYPERION_TRAP_FIXH2 takes it back; HYPERION_TRAP_DIAG records it.
    implicit none
    type(photon), intent(in) :: p
    real(dp), intent(in) :: tmin
    integer :: ic, id, it
    if(.not.(trap_fixh2 .or. trap_diag)) return
    if(.not.trap_deposit) return
    ic = p%icell%ic
    if(trap_fixh2) then
       do id=1,n_dust
          if(density(ic, id) > 0._dp) specific_energy_sum(ic, id) = specific_energy_sum(ic, id) - tmin * p%current_kappa(id) * p%energy
       end do
    end if
    if(trap_diag .and. allocated(trap_dg)) then
       it = trap_idx(ic)
       if(it > 0) then
          id = trap_sp(it)
          trap_dg(ic, 4) = trap_dg(ic, 4) + tmin * p%current_kappa(id) * p%energy
          trap_dg(ic, 5) = trap_dg(ic, 5) + p%energy * tmin
          trap_dg(ic, 6) = trap_dg(ic, 6) + p%energy * sqrt(p%r .dot. p%r)
          trap_dg(ic, 8) = trap_dg(ic, 8) + p%energy * (p%r .dot. p%r)
       end if
    end if
  end subroutine trap_cond_note

  subroutine trap_report()
    implicit none
    character(len=512) :: fn
    integer :: u
    if(trap_diag .and. trap_iter_active .and. trap_deposit .and. allocated(trap_dg)) then
       write(fn, '(A,"_iter",I2.2,"_rank",I3.3,".bin")') trim(trap_diag_prefix), trap_diag_iter, rank
       open(newunit=u, file=trim(fn), access='stream', form='unformatted', status='replace')
       write(u) int(geo%n_cells, 8), int(n_dust, 8), trap_dg, specific_energy_sum
       close(u)
    end if
    if(trap_iter_active .and. main_process() .and. trap_v3 .and. trap_v3_n > 0) then
       write(*,'(" [trap] rank 0 v3 exit: ",I0," exits, far-wall fraction ",F7.4,", rejected directions per exit ",F6.2)') &
            & trap_v3_n, real(trap_v3_nfar, dp) / real(trap_v3_n, dp), real(trap_v3_nrej, dp) / real(trap_v3_n, dp)
       trap_v3_n = 0_idp
       trap_v3_nfar = 0_idp
       trap_v3_nrej = 0_idp
    end if
    if(trap_iter_active .and. main_process()) then
       if(trap_n_calls > 0) then
          write(*,'(" [trap] rank 0: ",I0," accelerated absorptions, mean expected cycles skipped ",ES10.3)') &
               & trap_n_calls, trap_sum_ncyc / real(trap_n_calls, dp)
       else
          write(*,'(" [trap] rank 0: no accelerated absorptions")')
       end if
    end if
    trap_iter_active = .false.
  end subroutine trap_report

  real(dp) elemental function difference_ratio(a, b)
    implicit none
    real(dp), intent(in) :: a, b
    difference_ratio = max(a/b, b/a)
  end function difference_ratio

  logical function specific_energy_converged() result(converged)

    implicit none

    real(dp) :: value
    real(dp), save :: value_prev = huge(1._dp)
    real(dp), allocatable, save :: specific_energy_prev(:,:)

    write(*,'(" [specific_energy_converged] checking convergence")')

    if(.not.allocated(specific_energy_prev)) then
       allocate(specific_energy_prev(geo%n_cells, n_dust))
       specific_energy_prev = specific_energy
       converged = .false.
       return
    end if

    if(all(specific_energy_prev .eq. specific_energy)) then
       value = 0._dp
    else if(all(specific_energy_prev .eq. specific_energy .or. specific_energy_prev == 0 .or. specific_energy == 0.)) then
       write(*,*)
       write(*,'(" [specific_energy_converged] could not check for convergence, as the only cells that changed had zero value before or after")')
       converged = .false.
       return
    else
       value = quantile(reshape(difference_ratio(specific_energy_prev, specific_energy), (/geo%n_cells*n_dust/)), &
            &           convergence_percentile, &
            &           mask=reshape(specific_energy_prev > 0 .and. specific_energy > 0. .and. &
            &                        specific_energy_prev .ne. specific_energy, (/geo%n_cells*n_dust/)))
    end if

    write(*,*)
    write(*,'("     -> Percentile: ",F7.2)') convergence_percentile
    write(*,'("     -> Value @ Percentile: ",E10.3)') value
    if(value_prev < huge(1._dp)) then
       if(value == 0._dp) then
          write(*,'("     -> Exact convergence")')
          converged = .true.
       else
          write(*,'("     -> Difference from previous iteration: ", F10.2)') difference_ratio(value_prev, value)
          converged = value < convergence_absolute .and. &
               &      abs(difference_ratio(value_prev, value)) < convergence_relative
       end if
    else
       converged = .false.
    end if
    write(*,*)

    specific_energy_prev = specific_energy

    value_prev = value

  end function specific_energy_converged

  type(photon) function emit_from_grid(inu) result(p)

    implicit none

    real(dp) :: xi
    real(dp) :: mass

    integer,intent(in),optional :: inu
    real(dp) :: prob

    if(present(inu)) then

       p%nu = frequencies(inu)
       p%inu = inu

       call prepare_photon(p)
       call update_optconsts(p)

    end if

    call random(xi)
    p%dust_id = max(ceiling(xi*real(n_dust,dp)), 1)

    ! Pick random cell
    p%icell = random_masked_cell()
    p%in_cell = .true.

    ! Find random position inside cell
    call random_position_cell(p%icell, p%r) ! can probably make this a function

    ! Sample an isotropic direction
    call random_sphere_angle3d(p%a)
    call angle3d_to_vector3d(p%a, p%v)

    ! Set stokes parameters to unpolarized light
    p%s = stokes_dp(1._dp,0._dp,0._dp,0._dp)

    ! Find the relative energy of the photon (relative to grid average energy)
    if(energy_abs_tot(p%dust_id) > 0._dp) then
       mass = density(p%icell%ic,p%dust_id) * geo%volume(p%icell%ic)
       p%energy = specific_energy(p%icell%ic,p%dust_id) &
            & * mass * dble(geo%n_masked) / energy_abs_tot(p%dust_id)
    else
       p%energy = 0._dp
    end if

    ! Set how frequency should be sampled for this photon
    p%emiss_type = 3
    p%emiss_var_id = jnu_var_id(p%icell%ic,p%dust_id)
    p%emiss_var_frac = jnu_var_frac(p%icell%ic,p%dust_id)

    if(present(inu)) then
       call dust_sample_emit_probability(d(p%dust_id),p%emiss_var_id,p%emiss_var_frac,p%nu,prob)
       p%energy = p%energy * prob
    end if

    p%scattered=.false.
    p%reprocessed=.true.
    p%last_isotropic = .true.
    ! p%dust_id already set
    p%last = 'de'

  end function emit_from_grid

end module grid_physics
