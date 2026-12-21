module apsis_de442_barycentric_kinematics
  !! Manifest-bound DE442 barycentric geometric kinematics receipt.
  !!
  !! This boundary joins two independently authenticated inputs: the Type-2
  !! trajectory SPK and the DE442 technical-comments GM profile.  Its origin is
  !! the solar-system barycenter and its axes are ICRF/J2000.  It performs only
  !! geometric center composition and explicitly does not perform a
  !! relativistic BCRS-to-GCRS Cartesian transformation.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_de442_constants, only: de442_constants_provenance_t, &
      de442_constants_result_t, de442_constants_t, de442_gm_result_t, &
      load_de442_constants
  use apsis_de442_spk_type2, only: de442_spk_provenance_t, &
      de442_spk_type2_result_t, de442_spk_type2_t, &
      ephemeris_body_earth, ephemeris_body_earth_barycenter, &
      ephemeris_body_jupiter_barycenter, ephemeris_body_mars_barycenter, &
      ephemeris_body_mercury, ephemeris_body_mercury_barycenter, &
      ephemeris_body_moon, ephemeris_body_neptune_barycenter, &
      ephemeris_body_pluto_barycenter, ephemeris_body_saturn_barycenter, &
      ephemeris_body_ssb, ephemeris_body_sun, &
      ephemeris_body_uranus_barycenter, ephemeris_body_venus, &
      ephemeris_body_venus_barycenter, ephemeris_frame_icrf_j2000, &
      ephemeris_state_result_t, load_de442_spk_type2
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, status_ok
  use apsis_time_types, only: epoch_t
  implicit none
  private

  integer, parameter, public :: de442_barycentric_target_count = 14
  integer(i32), parameter, public :: de442_barycentric_targets( &
      de442_barycentric_target_count) = [ &
      ephemeris_body_mercury_barycenter, ephemeris_body_venus_barycenter, &
      ephemeris_body_earth_barycenter, ephemeris_body_mars_barycenter, &
      ephemeris_body_jupiter_barycenter, ephemeris_body_saturn_barycenter, &
      ephemeris_body_uranus_barycenter, ephemeris_body_neptune_barycenter, &
      ephemeris_body_pluto_barycenter, ephemeris_body_sun, &
      ephemeris_body_mercury, ephemeris_body_venus, ephemeris_body_moon, &
      ephemeris_body_earth]
  character(len=*), parameter, public :: de442_barycentric_frame = &
      "BCRS geometric; ICRF/J2000 axes"
  character(len=*), parameter, public :: de442_barycentric_origin = &
      "solar-system barycenter (SSB)"
  character(len=*), parameter, public :: de442_barycentric_units = &
      "position:m; velocity:m/s; acceleration:m/s2; jerk:m/s3; snap:m/s4; GM:m3/s2"

  type, public :: de442_barycentric_kinematics_receipt_t
    type(epoch_t) :: epoch_tdb
    integer(i32) :: target = 0_i32
    integer(i32) :: center = 0_i32
    integer(i32) :: frame_code = 0_i32
    real(r64) :: position_m(3) = 0.0_r64
    real(r64) :: velocity_m_per_s(3) = 0.0_r64
    real(r64) :: acceleration_m_per_s2(3) = 0.0_r64
    real(r64) :: jerk_m_per_s3(3) = 0.0_r64
    real(r64) :: snap_m_per_s4(3) = 0.0_r64
    real(r64) :: target_gm_m3_per_s2 = 0.0_r64
    logical :: target_gm_has_value = .false.
    character(len=:), allocatable :: target_gm_source_symbol
    character(len=:), allocatable :: coordinate_frame
    character(len=:), allocatable :: coordinate_origin
    character(len=:), allocatable :: units
    character(len=:), allocatable :: trajectory_provider
    character(len=:), allocatable :: trajectory_model
    character(len=:), allocatable :: trajectory_release
    character(len=:), allocatable :: trajectory_source_uri
    character(len=:), allocatable :: trajectory_payload_sha256
    character(len=:), allocatable :: trajectory_upstream_sha256
    character(len=:), allocatable :: constants_provider
    character(len=:), allocatable :: constants_model
    character(len=:), allocatable :: constants_release
    character(len=:), allocatable :: constants_source_uri
    character(len=:), allocatable :: constants_payload_sha256
    character(len=:), allocatable :: constants_upstream_sha256
    logical :: trajectory_complete_kernel = .false.
    logical :: trajectory_fixture_only = .false.
    logical :: geometric = .false.
    logical :: includes_relativistic_bcrs_gcrs_transform = .false.
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type de442_barycentric_kinematics_receipt_t

  type, public :: de442_barycentric_kinematics_batch_receipt_t
    type(de442_barycentric_kinematics_receipt_t), allocatable :: values(:)
    type(operation_status_t) :: status
    integer(i32) :: first_failed_index = 0_i32
    logical :: has_value = .false.
  end type de442_barycentric_kinematics_batch_receipt_t

  type, public :: de442_barycentric_kinematics_t
    private
    type(de442_spk_type2_t) :: trajectories
    type(de442_constants_t) :: constants
    logical :: initialized = .false.
  contains
    procedure, public :: kinematics_at => barycentric_kinematics_at
    procedure, public :: kinematics_batch => barycentric_kinematics_batch
    procedure, public :: earth_kinematics_at => earth_barycentric_kinematics_at
    procedure, public :: all_body_kinematics_at => all_body_barycentric_kinematics_at
    procedure, public :: is_initialized => barycentric_provider_is_initialized
    procedure, public :: is_complete_kernel => barycentric_provider_is_complete_kernel
  end type de442_barycentric_kinematics_t

  type, public :: de442_barycentric_kinematics_result_t
    type(de442_barycentric_kinematics_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type de442_barycentric_kinematics_result_t

  public :: load_de442_barycentric_kinematics

contains

  function load_de442_barycentric_kinematics(trajectory_manifest_path, &
      constants_manifest_path, ephemeris_model) result(result)
    !! ephemeris_model selects the pinned profile (default DE442); the trajectory and
    !! constants manifests must both belong to it.
    character(len=*), intent(in) :: trajectory_manifest_path
    character(len=*), intent(in) :: constants_manifest_path
    integer(i32), intent(in), optional :: ephemeris_model
    type(de442_barycentric_kinematics_result_t) :: result
    type(de442_spk_type2_result_t) :: trajectories
    type(de442_constants_result_t) :: constants

    trajectories = load_de442_spk_type2(trajectory_manifest_path, ephemeris_model)
    if (.not. trajectories%has_value) then
      result%status = trajectories%status
      return
    end if
    constants = load_de442_constants(constants_manifest_path, ephemeris_model)
    if (.not. constants%has_value) then
      result%status = constants%status
      return
    end if
    result%value%trajectories = trajectories%value
    result%value%constants = constants%value
    result%value%initialized = .true.
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function load_de442_barycentric_kinematics

  function barycentric_kinematics_at(self, target, epoch_tdb) result(receipt)
    class(de442_barycentric_kinematics_t), intent(in) :: self
    integer(i32), intent(in) :: target
    type(epoch_t), intent(in) :: epoch_tdb
    type(de442_barycentric_kinematics_receipt_t) :: receipt
    type(ephemeris_state_result_t) :: state
    type(de442_gm_result_t) :: gm
    type(de442_spk_provenance_t) :: trajectory_provenance
    type(de442_constants_provenance_t) :: constants_provenance

    if (.not. self%initialized .or. &
        .not. self%constants%is_initialized()) then
      call fail_receipt(receipt, status_missing_data, &
          "DE442 barycentric kinematics provider is not initialized")
      return
    end if
    state = self%trajectories%barycentric_state_at(target, epoch_tdb)
    if (.not. state%has_value) then
      receipt%status = state%status
      return
    end if
    trajectory_provenance = self%trajectories%provenance()
    constants_provenance = self%constants%provenance()
    if (.not. trajectory_provenance%has_value .or. &
        .not. constants_provenance%has_value) then
      call fail_receipt(receipt, status_missing_data, &
          "DE442 barycentric provenance is incomplete")
      return
    end if
    if (state%value%target /= target .or. &
        state%value%center /= ephemeris_body_ssb .or. &
        state%value%frame /= ephemeris_frame_icrf_j2000) then
      call fail_receipt(receipt, status_invalid_data, &
          "DE442 barycentric state metadata is inconsistent")
      return
    end if
    if (.not. finite_kinematics(state)) then
      call fail_receipt(receipt, status_invalid_data, &
          "DE442 barycentric PVAJS is not finite")
      return
    end if

    gm = self%constants%gm_for_body(target)
    if (target /= ephemeris_body_ssb .and. .not. gm%has_value) then
      receipt%status = gm%status
      return
    end if

    receipt%epoch_tdb = epoch_tdb
    receipt%target = target
    receipt%center = ephemeris_body_ssb
    receipt%frame_code = ephemeris_frame_icrf_j2000
    receipt%position_m = state%value%position_m
    receipt%velocity_m_per_s = state%value%velocity_m_per_s
    receipt%acceleration_m_per_s2 = state%value%acceleration_m_per_s2
    receipt%jerk_m_per_s3 = state%value%jerk_m_per_s3
    receipt%snap_m_per_s4 = state%value%snap_m_per_s4
    if (gm%has_value) then
      receipt%target_gm_m3_per_s2 = gm%gm_m3_per_s2
      receipt%target_gm_source_symbol = gm%source_symbol
      receipt%target_gm_has_value = .true.
    end if
    receipt%coordinate_frame = de442_barycentric_frame
    receipt%coordinate_origin = de442_barycentric_origin
    receipt%units = de442_barycentric_units
    receipt%trajectory_provider = trajectory_provenance%provider
    receipt%trajectory_model = trajectory_provenance%model
    receipt%trajectory_release = trajectory_provenance%release
    receipt%trajectory_source_uri = trajectory_provenance%source_uri
    receipt%trajectory_payload_sha256 = trajectory_provenance%payload_sha256
    receipt%trajectory_upstream_sha256 = trajectory_provenance%upstream_sha256
    receipt%constants_provider = constants_provenance%provider
    receipt%constants_model = constants_provenance%model
    receipt%constants_release = constants_provenance%release
    receipt%constants_source_uri = constants_provenance%source_uri
    receipt%constants_payload_sha256 = constants_provenance%payload_sha256
    receipt%constants_upstream_sha256 = constants_provenance%upstream_sha256
    receipt%trajectory_complete_kernel = self%trajectories%is_complete_kernel()
    receipt%trajectory_fixture_only = .not. receipt%trajectory_complete_kernel
    receipt%geometric = .true.
    receipt%includes_relativistic_bcrs_gcrs_transform = .false.
    receipt%status%code = status_ok
    receipt%status%message = "ok"
    receipt%has_value = .true.
  end function barycentric_kinematics_at

  function barycentric_kinematics_batch(self, targets, epochs_tdb) result(result)
    class(de442_barycentric_kinematics_t), intent(in) :: self
    integer(i32), intent(in) :: targets(:)
    type(epoch_t), intent(in) :: epochs_tdb(:)
    type(de442_barycentric_kinematics_batch_receipt_t) :: result
    type(de442_barycentric_kinematics_receipt_t), allocatable :: candidate(:)
    integer :: index, allocation_status

    if (size(targets) == 0 .or. size(targets) /= size(epochs_tdb)) then
      call fail_batch(result, status_invalid_argument, &
          "DE442 barycentric batch requires equal nonempty target and epoch arrays")
      return
    end if
    allocate(candidate(size(targets)), stat=allocation_status)
    if (allocation_status /= 0) then
      call fail_batch(result, status_invalid_data, &
          "cannot allocate DE442 barycentric batch")
      return
    end if
    do index = 1, size(targets)
      candidate(index) = self%kinematics_at(targets(index), epochs_tdb(index))
      if (.not. candidate(index)%has_value) then
        result%status = candidate(index)%status
        result%first_failed_index = int(index, i32)
        deallocate(candidate)
        return
      end if
    end do
    call move_alloc(candidate, result%values)
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function barycentric_kinematics_batch

  function earth_barycentric_kinematics_at(self, epoch_tdb) result(receipt)
    class(de442_barycentric_kinematics_t), intent(in) :: self
    type(epoch_t), intent(in) :: epoch_tdb
    type(de442_barycentric_kinematics_receipt_t) :: receipt

    receipt = self%kinematics_at(ephemeris_body_earth, epoch_tdb)
  end function earth_barycentric_kinematics_at

  function all_body_barycentric_kinematics_at(self, epoch_tdb) result(result)
    class(de442_barycentric_kinematics_t), intent(in) :: self
    type(epoch_t), intent(in) :: epoch_tdb
    type(de442_barycentric_kinematics_batch_receipt_t) :: result
    type(epoch_t) :: epochs_tdb(de442_barycentric_target_count)

    epochs_tdb = epoch_tdb
    result = self%kinematics_batch(de442_barycentric_targets, epochs_tdb)
  end function all_body_barycentric_kinematics_at

  pure logical function barycentric_provider_is_initialized(self)
    class(de442_barycentric_kinematics_t), intent(in) :: self

    barycentric_provider_is_initialized = self%initialized .and. &
        self%constants%is_initialized()
  end function barycentric_provider_is_initialized

  pure logical function barycentric_provider_is_complete_kernel(self)
    class(de442_barycentric_kinematics_t), intent(in) :: self

    barycentric_provider_is_complete_kernel = self%initialized .and. &
        self%trajectories%is_complete_kernel()
  end function barycentric_provider_is_complete_kernel

  pure logical function finite_kinematics(state)
    type(ephemeris_state_result_t), intent(in) :: state

    finite_kinematics = all(ieee_is_finite(state%value%position_m)) .and. &
        all(ieee_is_finite(state%value%velocity_m_per_s)) .and. &
        all(ieee_is_finite(state%value%acceleration_m_per_s2)) .and. &
        all(ieee_is_finite(state%value%jerk_m_per_s3)) .and. &
        all(ieee_is_finite(state%value%snap_m_per_s4))
  end function finite_kinematics

  subroutine fail_receipt(receipt, code, message)
    type(de442_barycentric_kinematics_receipt_t), intent(inout) :: receipt
    integer, intent(in) :: code
    character(len=*), intent(in) :: message

    receipt = de442_barycentric_kinematics_receipt_t()
    receipt%status%code = int(code, i32)
    receipt%status%message = message
  end subroutine fail_receipt

  subroutine fail_batch(result, code, message)
    type(de442_barycentric_kinematics_batch_receipt_t), intent(inout) :: result
    integer, intent(in) :: code
    character(len=*), intent(in) :: message

    if (allocated(result%values)) deallocate(result%values)
    result%status%code = int(code, i32)
    result%status%message = message
    result%first_failed_index = 0_i32
    result%has_value = .false.
  end subroutine fail_batch

end module apsis_de442_barycentric_kinematics
