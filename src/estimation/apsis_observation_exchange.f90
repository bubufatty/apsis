module apsis_observation_exchange
  !! Canonical scalar observation exchange boundary used by CRD and RINEX 3 source parsers.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, status_invalid_data, status_ok
  use apsis_time_types, only: epoch_t, time_scale_tt, time_scale_utc
  implicit none
  private

  integer(i32), parameter, public :: observation_schema_major = 1_i32
  integer(i32), parameter, public :: observation_schema_minor = 0_i32

  integer(i32), parameter, public :: observation_family_unknown = 0_i32
  integer(i32), parameter, public :: observation_family_laser_ranging = 2_i32
  integer(i32), parameter, public :: observation_family_gnss = 6_i32

  integer(i32), parameter, public :: observation_kind_unknown = 0_i32
  integer(i32), parameter, public :: observation_kind_range = 10_i32
  integer(i32), parameter, public :: observation_kind_gnss_pseudorange = 30_i32
  integer(i32), parameter, public :: observation_kind_gnss_carrier_phase = 31_i32
  integer(i32), parameter, public :: observation_kind_gnss_doppler = 32_i32
  integer(i32), parameter, public :: observation_kind_gnss_signal_strength = 33_i32

  integer(i32), parameter, public :: observation_epoch_role_unknown = 0_i32
  integer(i32), parameter, public :: observation_epoch_role_reception = 1_i32
  integer(i32), parameter, public :: observation_epoch_role_transmission = 2_i32
  integer(i32), parameter, public :: observation_epoch_role_midpoint = 3_i32
  integer(i32), parameter, public :: observation_epoch_role_normal_point = 4_i32

  integer(i32), parameter, public :: observation_path_unknown = 0_i32
  integer(i32), parameter, public :: observation_path_direct = 1_i32
  integer(i32), parameter, public :: observation_path_one_way = 2_i32
  integer(i32), parameter, public :: observation_path_two_way = 3_i32

  type, public :: observation_identity_t
    character(len=64) :: record_id = ""
    character(len=64) :: event_id = ""
    character(len=64) :: target_id = ""
    character(len=64) :: observer_primary = ""
    character(len=64) :: observer_secondary = ""
    character(len=64) :: source_id = ""
    character(len=64) :: source_format = ""
    character(len=128) :: source_record_id = ""
    character(len=256) :: provenance = ""
  end type observation_identity_t

  type, public :: unified_observation_record_t
    type(observation_identity_t) :: identity
    integer(i32) :: family = observation_family_unknown
    integer(i32) :: kind = observation_kind_unknown
    type(epoch_t) :: epoch_utc
    type(epoch_t) :: epoch_tt
    integer(i32) :: epoch_role = observation_epoch_role_unknown
    integer(i32) :: path = observation_path_unknown
    character(len=16) :: source_time_system = ""
    character(len=32) :: source_time_tag = ""
    character(len=64) :: clock_owner = ""
    character(len=128) :: clock_conversion_model = ""
    real(r64) :: value = 0.0_r64
    real(r64) :: sigma = 0.0_r64
    character(len=16) :: unit = ""
    character(len=32) :: reference_system = ""
    character(len=64) :: reference_origin = ""
    real(r64) :: carrier_frequency_hz = 0.0_r64
    real(r64) :: integration_time_s = 0.0_r64
    character(len=8) :: frequency_band = ""
    character(len=128) :: correction_model = ""
    integer(i32) :: quality_flags = 0_i32
    logical :: valid = .false.
  contains
    procedure, public :: validate => validate_unified_observation_record
  end type unified_observation_record_t

  type, public :: unified_observation_dataset_t
    integer(i32) :: schema_major = observation_schema_major
    integer(i32) :: schema_minor = observation_schema_minor
    character(len=128) :: producer = ""
    type(unified_observation_record_t), allocatable :: records(:)
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type unified_observation_dataset_t

  public :: make_gnss_observation
  public :: build_unified_observation_dataset

contains

  function make_gnss_observation(identity, epoch_utc, epoch_tt, kind, value, &
      sigma, carrier_frequency_hz, integration_time_s, frequency_band, &
      reference_system, reference_origin, source_time_tag, quality_flags, &
      correction_model) result(record)
    type(observation_identity_t), intent(in) :: identity
    type(epoch_t), intent(in) :: epoch_utc, epoch_tt
    integer(i32), intent(in) :: kind, quality_flags
    real(r64), intent(in) :: value, sigma, carrier_frequency_hz, integration_time_s
    character(len=*), intent(in) :: frequency_band, reference_system, reference_origin
    character(len=*), intent(in) :: source_time_tag, correction_model
    type(unified_observation_record_t) :: record
    type(operation_status_t) :: status

    record%identity = identity
    record%family = observation_family_gnss
    record%kind = kind
    record%epoch_utc = epoch_utc
    record%epoch_tt = epoch_tt
    record%epoch_role = observation_epoch_role_reception
    record%path = observation_path_direct
    record%value = value
    record%sigma = sigma
    select case (kind)
    case (observation_kind_gnss_pseudorange, observation_kind_gnss_carrier_phase)
      record%unit = "m"
    case (observation_kind_gnss_doppler)
      record%unit = "Hz"
    case (observation_kind_gnss_signal_strength)
      record%unit = "dB-Hz"
    end select
    record%reference_system = trim(reference_system)
    record%reference_origin = trim(reference_origin)
    record%correction_model = trim(correction_model)
    record%source_time_system = "UTC"
    record%source_time_tag = trim(source_time_tag)
    record%clock_owner = trim(identity%observer_primary)
    record%clock_conversion_model = "canonical UTC and TT supplied"
    record%carrier_frequency_hz = carrier_frequency_hz
    record%integration_time_s = integration_time_s
    record%frequency_band = trim(frequency_band)
    record%quality_flags = quality_flags
    status = record%validate()
    record%valid = status%code == status_ok
  end function make_gnss_observation

  function build_unified_observation_dataset(records, producer) result(dataset)
    type(unified_observation_record_t), intent(in) :: records(:)
    character(len=*), intent(in) :: producer
    type(unified_observation_dataset_t) :: dataset
    type(operation_status_t) :: st
    integer :: i, alloc_stat

    dataset%producer = trim(producer)
    if (len_trim(dataset%producer) == 0 .or. size(records) == 0) then
      dataset%status%code = status_invalid_argument
      dataset%status%message = "dataset requires producer and at least one record"
      return
    end if
    do i = 1, size(records)
      st = records(i)%validate()
      if (st%code /= status_ok) then
        dataset%status = st
        return
      end if
    end do
    allocate(dataset%records(size(records)), stat=alloc_stat)
    if (alloc_stat /= 0) then
      dataset%status%code = status_invalid_data
      dataset%status%message = "cannot allocate observation dataset"
      return
    end if
    dataset%records = records
    dataset%status%code = status_ok
    dataset%status%message = "ok"
    dataset%has_value = .true.
  end function build_unified_observation_dataset

  pure function validate_unified_observation_record(self) result(status)
    class(unified_observation_record_t), intent(in) :: self
    type(operation_status_t) :: status

    if (len_trim(self%identity%record_id) == 0 .or. &
        len_trim(self%identity%target_id) == 0 .or. &
        len_trim(self%identity%observer_primary) == 0) then
      status%code = status_invalid_argument
      status%message = "observation identity requires record_id, target_id, and observer_primary"
      return
    end if
    if (self%epoch_utc%scale /= time_scale_utc .or. self%epoch_tt%scale /= time_scale_tt .or. &
        .not. ieee_is_finite(self%value) .or. .not. ieee_is_finite(self%sigma) .or. &
        self%sigma <= 0.0_r64 .or. len_trim(self%unit) == 0) then
      status%code = status_invalid_argument
      status%message = "observation record has invalid epoch scale, value, sigma, or unit"
      return
    end if
    status%code = status_ok
    status%message = "ok"
  end function validate_unified_observation_record

end module apsis_observation_exchange
