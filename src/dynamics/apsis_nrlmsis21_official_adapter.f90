module apsis_nrlmsis21_official_adapter
  !! Adapter for the official NRLMSIS 2.1 Fortran distribution.
  !!
  !! The upstream model keeps mutable module state and consumes a binary
  !! parameter set.  This module initializes that state once, converts the
  !! typed Apsis request into the MSISCALC interface, and maps the official
  !! species ordering into the nine-species Apsis SI contract.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use msis_calc, only: msiscalc
  use msis_constants, only: dmissing, rp
  use msis_init, only: initflag, msisinit
  use apsis_sha256, only: sha256_file, sha256_result_t
  use apsis_atmosphere_contract, only: atmosphere_density_result_t, &
      atmosphere_species_anomalous_o, atmosphere_species_ar, &
      atmosphere_species_h, atmosphere_species_he, atmosphere_species_n, &
      atmosphere_species_n2, atmosphere_species_no, atmosphere_species_o, &
      atmosphere_species_o2, nrlmsis21_request_t
  use apsis_kinds, only: i32, r64
  use apsis_nrlmsis21_provider, only: make_nrlmsis21_provider, &
      nrlmsis21_provider_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_missing_data, status_ok
  implicit none
  private

  character(len=*), parameter, public :: nrlmsis21_official_archive_sha256 = &
      '4B2EF2E9989681D3D5C1EADE0C7F91F2050E839B4492D56BA9DE21231D635FD8'
  character(len=*), parameter, public :: nrlmsis21_official_parameter_sha256 = &
      'A322A749F368E73117DD20F3FDCF7389DABC5509F4C27073CC5580999381B508'
  character(len=*), parameter, public :: nrlmsis21_official_source_id = &
      'NRLMSIS 2.1 official Fortran/storm Ap history (archive SHA-256 4B2EF2E9...)'
  integer(i32), parameter, public :: nrlmsis21_driver_mode_unbound = 0_i32
  integer(i32), parameter, public :: nrlmsis21_driver_mode_storm_history = 1_i32

  type, public :: official_nrlmsis21_provider_result_t
    !! Auditable result of binding the official evaluator to its binary
    !! parameter set.  ``has_value`` is true only after the file exists, its
    !! digest matches the pinned release, and the upstream initializer
    !! reports success.
    type(nrlmsis21_provider_t) :: value
    character(len=:), allocatable :: parameter_path
    character(len=:), allocatable :: parameter_sha256
    integer(i32) :: driver_mode = nrlmsis21_driver_mode_unbound
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type official_nrlmsis21_provider_result_t

  public :: initialize_official_nrlmsis21_provider
  public :: make_nrlmsis21_ap_vector

contains

  function initialize_official_nrlmsis21_provider(parameter_directory) &
      result(result)
    !! Initialize the official provider with explicit, reproducible failure
    !! diagnostics.  This is the production entry point; the legacy ``make``
    !! wrapper remains for callers that only need a nullable provider.
    character(len=*), intent(in) :: parameter_directory
    type(official_nrlmsis21_provider_result_t) :: result
    character(len=:), allocatable :: directory
    character(len=:), allocatable :: parameter_file
    type(sha256_result_t) :: parameter_digest
    logical :: exists
    real(4) :: switch_legacy(25)

    if (storage_size(1.0_rp) /= 64 .or. precision(1.0_rp) < precision(1.0_r64)) then
      call fail_initialization(result, status_invalid_data, &
          'NRLMSIS 2.1 requires real64 arithmetic; rebuild the upstream model with DBLE')
      return
    end if
    if (len_trim(parameter_directory) == 0) then
      call fail_initialization(result, status_invalid_argument, &
          'NRLMSIS 2.1 parameter directory is empty')
      return
    end if
    directory = with_directory_separator(parameter_directory)
    parameter_file = directory // 'msis21.parm'
    result%parameter_path = parameter_file
    inquire(file=parameter_file, exist=exists)
    if (.not. exists) then
      call fail_initialization(result, status_missing_data, &
          'NRLMSIS 2.1 parameter file is missing')
      return
    end if

    !! The upstream initializer reads a binary parameter set and otherwise
    !! gives no typed provenance or integrity result.  Pin the exact official
    !! payload before allowing its mutable global state to be initialized.
    parameter_digest = sha256_file(parameter_file)
    if (.not. parameter_digest%has_value) then
      call fail_initialization(result, parameter_digest%status%code, &
          'cannot hash NRLMSIS 2.1 parameter file')
      return
    end if
    result%parameter_sha256 = parameter_digest%digest
    if (parameter_digest%digest /= nrlmsis21_official_parameter_sha256) then
      call fail_initialization(result, status_invalid_data, &
          'NRLMSIS 2.1 parameter file SHA-256 mismatch')
      return
    end if

    !! This upstream instance is initialized exclusively in storm-time mode,
    !! where AP(2:7) are mandatory history values.  Daily mode needs an
    !! independently initialized upstream instance and is not emulated by
    !! broadcasting AP_daily into the history slots.
    switch_legacy = 1.0
    switch_legacy(9) = -1.0
    call msisinit(parmpath=directory, parmfile='msis21.parm', &
                  lzalt_type=.true., switch_legacy=switch_legacy)
    if (.not. initflag) then
      call fail_initialization(result, status_invalid_data, &
          'NRLMSIS 2.1 upstream initializer failed')
      return
    end if

    result%value = make_nrlmsis21_provider(official_nrlmsis21_evaluator, &
                                           nrlmsis21_official_source_id)
    if (.not. result%value%is_initialized()) then
      call fail_initialization(result, status_invalid_data, &
          'cannot construct NRLMSIS 2.1 provider')
      return
    end if
    result%driver_mode = nrlmsis21_driver_mode_storm_history
    result%status%code = status_ok
    result%status%message = 'ok'
    result%has_value = .true.
  end function initialize_official_nrlmsis21_provider

  function official_nrlmsis21_evaluator(request) result(result)
    use msis_init, only: masswgt
    type(nrlmsis21_request_t), intent(in) :: request
    type(atmosphere_density_result_t) :: result
    real(kind=rp) :: day
    real(kind=rp) :: utsec
    real(kind=rp) :: altitude_km
    real(kind=rp) :: latitude_deg
    real(kind=rp) :: longitude_deg
    real(kind=rp) :: sfluxavg
    real(kind=rp) :: sflux
    real(kind=rp) :: ap(7)
    real(kind=rp) :: tn
    real(kind=rp) :: tex
    real(kind=rp) :: dn(10)
    real(kind=rp) :: mass_density
    character(len=384) :: output_summary

    if (.not. request%has_value .or. request%status%code /= status_ok) then
      call fail(result, 'NRLMSIS 2.1 request is not valid', &
                status_invalid_data)
      return
    end if
    if (.not. request%has_ap_history) then
      call fail(result, &
          'official NRLMSIS 2.1 storm mode requires six-slot Ap history', &
          status_invalid_argument)
      return
    end if

    day = real(request%day_of_year, kind=rp) + &
          real(request%seconds_of_day, kind=rp) / 86400.0_rp
    utsec = real(request%seconds_of_day, kind=rp)
    altitude_km = real(request%altitude_km, kind=rp)
    latitude_deg = real(request%latitude_deg, kind=rp)
    longitude_deg = real(request%longitude_deg, kind=rp)
    sfluxavg = real(request%f107_81_day_sfu, kind=rp)
    sflux = real(request%f107_previous_day_sfu, kind=rp)
    ap = make_nrlmsis21_ap_vector(request)

    call msiscalc(day, utsec, altitude_km, latitude_deg, longitude_deg, &
                  sfluxavg, sflux, ap, tn, dn, tex)

    !! The upstream MSISCALC currently computes DN(1) with
    !! DOT_PRODUCT(DN,MASSWGT), before assigning DN(1), even though
    !! MASSWGT(1) is zero.  That reads an undefined output element and can
    !! yield a NaN.  Reconstruct the same model-defined mass sum from species
    !! outputs only; this leaves the vendored upstream source untouched.
    mass_density = dot_product(dn(2:10), masswgt(2:10))
    if (.not. all(ieee_is_finite(dn(2:10))) .or. &
        .not. ieee_is_finite(tn) .or. .not. ieee_is_finite(tex) .or. &
        .not. ieee_is_finite(mass_density) .or. mass_density <= dmissing .or. &
        tn <= 0.0_rp .or. tex <= 0.0_rp .or. any(dn(2:10) < 0.0_rp)) then
      write(output_summary, '(A,7(1X,L1),A,4(1X,ES14.6))') &
          'checks finite_species/tn/tex/mass,missing_mass,nonpositive_temp,negative_species=', &
          all(ieee_is_finite(dn(2:10))), ieee_is_finite(tn), &
          ieee_is_finite(tex), ieee_is_finite(mass_density), &
          mass_density <= dmissing, &
          tn <= 0.0_rp .or. tex <= 0.0_rp, any(dn(2:10) < 0.0_rp), &
          '; values recomputed_mass_density,min_species_density,neutral_temperature,exospheric_temperature=', &
          mass_density, minval(dn(2:10)), tn, tex
      call fail(result, 'NRLMSIS 2.1 returned missing or invalid values; '// &
          trim(output_summary), status_missing_data)
      return
    end if

    !! MSISCALC: [mass,N2,O2,O,He,H,Ar,N,anomalous-O,NO].
    result%mass_density_kg_m3 = real(mass_density, r64)
    result%number_density_m3(atmosphere_species_h) = map_density(dn(6))
    result%number_density_m3(atmosphere_species_he) = map_density(dn(5))
    result%number_density_m3(atmosphere_species_n) = map_density(dn(8))
    result%number_density_m3(atmosphere_species_o) = map_density(dn(4))
    result%number_density_m3(atmosphere_species_n2) = map_density(dn(2))
    result%number_density_m3(atmosphere_species_o2) = map_density(dn(3))
    result%number_density_m3(atmosphere_species_ar) = map_density(dn(7))
    result%number_density_m3(atmosphere_species_anomalous_o) = map_density(dn(9))
    result%number_density_m3(atmosphere_species_no) = map_density(dn(10))
    result%neutral_temperature_K = real(tn, r64)
    result%exospheric_temperature_K = real(tex, r64)
    result%status%code = status_ok
    result%status%message = 'ok'
    result%has_value = .true.
  end function official_nrlmsis21_evaluator

  pure function make_nrlmsis21_ap_vector(request) result(ap)
    !! Map the typed Apsis drivers to the official seven-element AP array.
    !! AP(1) is the daily value; the six typed history values are AP(2:7)
    !! in the upstream order documented by ``msis_calc.F90``.
    type(nrlmsis21_request_t), intent(in) :: request
    real(kind=rp) :: ap(7)

    ap(1) = real(request%ap_daily, kind=rp)
    ap(2:7) = 0.0_rp
    if (request%has_ap_history) ap(2:7) = real(request%ap_history, kind=rp)
  end function make_nrlmsis21_ap_vector

  pure real(r64) function map_density(value)
    real(kind=rp), intent(in) :: value

    if (value <= dmissing) then
      map_density = 0.0_r64
    else
      map_density = real(value, r64)
    end if
  end function map_density

  pure function with_directory_separator(path) result(directory)
    character(len=*), intent(in) :: path
    character(len=:), allocatable :: directory
    integer :: length

    length = len_trim(path)
    if (length == 0) then
      directory = './'
    else if (path(length:length) == '/' .or. path(length:length) == '\') then
      directory = path(:length)
    else
      directory = path(:length) // '/'
    end if
  end function with_directory_separator

  subroutine fail(result, message, code)
    type(atmosphere_density_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message
    integer, intent(in) :: code

    result = atmosphere_density_result_t()
    result%status%code = code
    result%status%message = message
  end subroutine fail

  subroutine fail_initialization(result, code, message)
    type(official_nrlmsis21_provider_result_t), intent(inout) :: result
    integer, intent(in) :: code
    character(len=*), intent(in) :: message

    result%has_value = .false.
    result%status%code = code
    result%status%message = message
  end subroutine fail_initialization

end module apsis_nrlmsis21_official_adapter
