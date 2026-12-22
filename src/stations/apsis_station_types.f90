module apsis_station_types
  use apsis_kinds, only: i32, r64
  use apsis_reference_data_io, only: reference_data_manifest_t
  use apsis_status, only: operation_status_t
  use apsis_time_types, only: epoch_t
  implicit none
  private

  real(r64), parameter, public :: seconds_per_julian_year = &
      365.25_r64 * 86400.0_r64

  integer(i32), parameter, public :: station_quality_catalog_velocity = 1_i32
  integer(i32), parameter, public :: station_quality_pmm_horizontal = 2_i32

  type, public :: station_estimate_t
    character(len=4) :: code = ""
    character(len=2) :: point = ""
    character(len=9) :: domes = ""
    integer(i32) :: solution = 0_i32
    type(epoch_t) :: reference_tt
    real(r64) :: position_m(3) = 0.0_r64
    real(r64) :: velocity_m_per_s(3) = 0.0_r64
    real(r64) :: position_sigma_m(3) = 0.0_r64
    real(r64) :: velocity_sigma_m_per_s(3) = 0.0_r64
    logical :: has_catalog_velocity = .false.
    type(epoch_t) :: observation_start_tt
    type(epoch_t) :: observation_end_tt
    logical :: has_observation_span = .false.
  end type station_estimate_t

  type, public :: station_segment_t
    character(len=4) :: code = ""
    character(len=2) :: point = ""
    integer(i32) :: solution = 0_i32
    type(epoch_t) :: start_tt
    type(epoch_t) :: end_tt
    logical :: open_start = .false.
    logical :: open_end = .false.
    integer(i32) :: estimate_index = 0_i32
  end type station_segment_t

  type, public :: station_catalog_t
    type(reference_data_manifest_t) :: coordinate_manifest
    type(reference_data_manifest_t) :: discontinuity_manifest
    type(station_estimate_t), allocatable :: estimates(:)
    type(station_segment_t), allocatable :: segments(:)
  end type station_catalog_t

  type, public :: station_catalog_result_t
    type(station_catalog_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type station_catalog_result_t

  type, public :: station_state_result_t
    real(r64) :: position_m(3) = 0.0_r64
    real(r64) :: velocity_m_per_s(3) = 0.0_r64
    real(r64) :: postseismic_displacement_m(3) = 0.0_r64
    real(r64) :: postseismic_velocity_m_per_s(3) = 0.0_r64
    integer(i32) :: velocity_quality = 0_i32
    integer(i32) :: solution = 0_i32
    integer(i32) :: postseismic_term_count = 0_i32
    character(len=9) :: domes = ""
    logical :: outside_observation_span = .false.
    logical :: vertical_velocity_modeled = .true.
    logical :: postseismic_modeled = .false.
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type station_state_result_t

  type, public :: station_position_result_t
    real(r64) :: position_m(3) = 0.0_r64
    real(r64) :: solid_earth_tide_m(3) = 0.0_r64
    real(r64) :: solid_earth_pole_tide_m(3) = 0.0_r64
    real(r64) :: ocean_tidal_loading_m(3) = 0.0_r64
    real(r64) :: ocean_pole_tide_loading_m(3) = 0.0_r64
    real(r64) :: atmospheric_loading_m(3) = 0.0_r64
    character(len=2) :: ocean_loading_reference_frame = ""
    logical :: ocean_loading_cmc_applied = .false.
    character(len=2) :: ocean_pole_tide_reference_frame = ""
    logical :: ocean_pole_tide_cmc_applied = .false.
    character(len=2) :: atmospheric_loading_reference_frame = ""
    character(len=16) :: atmospheric_loading_provider = ""
    character(len=16) :: atmospheric_loading_model = ""
    logical :: atmospheric_tides_removed = .false.
    type(station_state_result_t) :: secular_state
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type station_position_result_t

  type, public :: station_position_batch_result_t
    !! Atomic batch result for conventional station displacement composition.
    !! Each retained entry is the same provenance-bearing result returned by
    !! the scalar station-service API.
    type(station_position_result_t), allocatable :: position(:)
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type station_position_batch_result_t

end module apsis_station_types
