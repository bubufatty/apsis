module apsis_spacecraft_parameters
  !! One rule for every orbit computation: each spacecraft parameter comes from the user's input
  !! if given, else the versioned public-source catalog, else a fixed built-in value. The tier and
  !! source of every value are reported, so a built-in value is a visible degradation, never a
  !! hidden default. The catalog is filled offline from public sources; nothing queries the network
  !! at run time, which keeps a run reproducible.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: r64
  implicit none
  private

  character(len=*), parameter, public :: spacecraft_parameter_rule_version = &
      "user-public-builtin-v1"
  integer, parameter, public :: spacecraft_tier_user = 1
  integer, parameter, public :: spacecraft_tier_public = 2
  integer, parameter, public :: spacecraft_tier_builtin = 3
  integer, parameter, public :: spacecraft_parameter_count = 6
  character(len=*), parameter :: builtin_source = "built-in nominal value, not target data"
  ! Nominal values for a target with no user or public data.
  real(r64), parameter, public :: builtin_mass_kg = 1000.0_r64
  real(r64), parameter, public :: builtin_srp_area_m2 = 10.0_r64
  real(r64), parameter, public :: builtin_drag_area_m2 = 10.0_r64
  real(r64), parameter, public :: builtin_earth_radiation_area_m2 = 10.0_r64
  real(r64), parameter, public :: builtin_reflectivity = 1.3_r64
  real(r64), parameter, public :: builtin_drag_coefficient = 2.2_r64

  !! Zero means not given.
  type, public :: spacecraft_parameter_input_t
    real(r64) :: mass_kg = 0.0_r64
    real(r64) :: srp_area_m2 = 0.0_r64
    real(r64) :: drag_area_m2 = 0.0_r64
    real(r64) :: earth_radiation_area_m2 = 0.0_r64
    real(r64) :: reflectivity = 0.0_r64
    real(r64) :: drag_coefficient = 0.0_r64
    character(len=256) :: source = ''
  end type spacecraft_parameter_input_t

  type, public :: resolved_spacecraft_parameter_t
    real(r64) :: value = 0.0_r64
    integer :: tier = 0
    character(len=256) :: source = ''
  end type resolved_spacecraft_parameter_t

  type, public :: spacecraft_parameters_t
    type(resolved_spacecraft_parameter_t) :: mass_kg
    type(resolved_spacecraft_parameter_t) :: srp_area_m2
    type(resolved_spacecraft_parameter_t) :: drag_area_m2
    type(resolved_spacecraft_parameter_t) :: earth_radiation_area_m2
    type(resolved_spacecraft_parameter_t) :: reflectivity
    type(resolved_spacecraft_parameter_t) :: drag_coefficient
    logical :: valid = .false.
    character(len=128) :: problem = ''
  end type spacecraft_parameters_t

  public :: read_spacecraft_parameter_input
  public :: resolve_spacecraft_parameters
  public :: spacecraft_parameter_report
  public :: spacecraft_tier_label

contains

  pure function resolve_spacecraft_parameters(user, public_catalog) result(parameters)
    type(spacecraft_parameter_input_t), intent(in) :: user, public_catalog
    type(spacecraft_parameters_t) :: parameters

    parameters%valid = .false.
    if (.not. input_is_valid(user) .or. .not. input_is_valid(public_catalog)) then
      parameters%problem = 'spacecraft parameters must be finite and not negative'
      return
    end if
    parameters%mass_kg = pick(user%mass_kg, public_catalog%mass_kg, builtin_mass_kg)
    parameters%srp_area_m2 = pick(user%srp_area_m2, public_catalog%srp_area_m2, builtin_srp_area_m2)
    parameters%drag_area_m2 = pick(user%drag_area_m2, public_catalog%drag_area_m2, builtin_drag_area_m2)
    parameters%earth_radiation_area_m2 = pick(user%earth_radiation_area_m2, &
        public_catalog%earth_radiation_area_m2, builtin_earth_radiation_area_m2)
    parameters%reflectivity = pick(user%reflectivity, public_catalog%reflectivity, builtin_reflectivity)
    parameters%drag_coefficient = pick(user%drag_coefficient, public_catalog%drag_coefficient, &
        builtin_drag_coefficient)
    parameters%valid = .true.

  contains

    pure function pick(user_value, public_value, builtin_value) result(chosen)
      real(r64), intent(in) :: user_value, public_value, builtin_value
      type(resolved_spacecraft_parameter_t) :: chosen

      if (user_value > 0.0_r64) then
        chosen%value = user_value
        chosen%tier = spacecraft_tier_user
        chosen%source = user%source
      else if (public_value > 0.0_r64) then
        chosen%value = public_value
        chosen%tier = spacecraft_tier_public
        chosen%source = public_catalog%source
      else
        chosen%value = builtin_value
        chosen%tier = spacecraft_tier_builtin
        chosen%source = builtin_source
      end if
    end function pick
  end function resolve_spacecraft_parameters

  pure logical function input_is_valid(input)
    type(spacecraft_parameter_input_t), intent(in) :: input
    real(r64) :: values(spacecraft_parameter_count)

    values = [input%mass_kg, input%srp_area_m2, input%drag_area_m2, &
        input%earth_radiation_area_m2, input%reflectivity, input%drag_coefficient]
    input_is_valid = all(ieee_is_finite(values)) .and. all(values >= 0.0_r64)
  end function input_is_valid

  subroutine read_spacecraft_parameter_input(path, input, ok, message)
    !! Reads one &spacecraft namelist, the common file format of user input and catalog records.
    character(len=*), intent(in) :: path
    type(spacecraft_parameter_input_t), intent(out) :: input
    logical, intent(out) :: ok
    character(len=*), intent(out) :: message
    real(r64) :: mass_kg, srp_area_m2, drag_area_m2, earth_radiation_area_m2
    real(r64) :: reflectivity, drag_coefficient
    character(len=256) :: source
    integer :: unit, io
    namelist /spacecraft/ mass_kg, srp_area_m2, drag_area_m2, earth_radiation_area_m2, &
        reflectivity, drag_coefficient, source

    ok = .false.
    mass_kg = 0; srp_area_m2 = 0; drag_area_m2 = 0; earth_radiation_area_m2 = 0
    reflectivity = 0; drag_coefficient = 0; source = ''
    open(newunit=unit, file=path, status='old', action='read', iostat=io)
    if (io /= 0) then
      message = 'cannot open spacecraft parameter file'
      return
    end if
    read(unit, nml=spacecraft, iostat=io)
    close(unit)
    if (io /= 0) then
      message = 'cannot read the &spacecraft namelist'
      return
    end if
    input%mass_kg = mass_kg
    input%srp_area_m2 = srp_area_m2
    input%drag_area_m2 = drag_area_m2
    input%earth_radiation_area_m2 = earth_radiation_area_m2
    input%reflectivity = reflectivity
    input%drag_coefficient = drag_coefficient
    input%source = source
    ok = .true.
    message = ''
  end subroutine read_spacecraft_parameter_input

  pure function spacecraft_tier_label(tier) result(label)
    integer, intent(in) :: tier
    character(len=:), allocatable :: label

    select case (tier)
    case (spacecraft_tier_user)
      label = 'user'
    case (spacecraft_tier_public)
      label = 'public-catalog'
    case (spacecraft_tier_builtin)
      label = 'built-in-DEGRADED'
    case default
      label = 'unresolved'
    end select
  end function spacecraft_tier_label

  subroutine spacecraft_parameter_report(parameters, unit, prefix)
    type(spacecraft_parameters_t), intent(in) :: parameters
    integer, intent(in) :: unit
    character(len=*), intent(in) :: prefix

    call line('mass_kg', parameters%mass_kg)
    call line('srp_area_m2', parameters%srp_area_m2)
    call line('drag_area_m2', parameters%drag_area_m2)
    call line('earth_radiation_area_m2', parameters%earth_radiation_area_m2)
    call line('reflectivity', parameters%reflectivity)
    call line('drag_coefficient', parameters%drag_coefficient)

  contains

    subroutine line(name, parameter)
      character(len=*), intent(in) :: name
      type(resolved_spacecraft_parameter_t), intent(in) :: parameter

      write(unit, '(a,a,1x,es23.16,1x,a,1x,a)') prefix, name, parameter%value, &
          spacecraft_tier_label(parameter%tier), trim(parameter%source)
    end subroutine line
  end subroutine spacecraft_parameter_report

end module apsis_spacecraft_parameters
