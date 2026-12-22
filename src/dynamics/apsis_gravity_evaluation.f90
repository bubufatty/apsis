module apsis_gravity_evaluation
  !! Evaluation of a static, fully-normalized ICGEM gravity field in ITRS.
  !!
  !! The implementation evaluates the potential in a Cartesian solid-harmonic
  !! form.  In particular, it never divides a longitude derivative by
  !! ``cos(latitude)``: the resulting acceleration therefore remains defined
  !! on the terrestrial rotation axis.  ICGEM's fully-normalized, no
  !! Condon--Shortley convention is used throughout.
  !!
  !! ``evaluate_icgem_static_gravity`` includes the n=0 central term exactly
  !! once (and retains any n=1 terms supplied by a field).  The explicitly
  !! separate perturbing interface starts at n=2, which prevents an orbit
  !! propagator from accidentally applying the central term twice.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: i64, r64
  use apsis_icgem_gravity, only: icgem_static_gravity_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_ok, &
                              status_outside_validity
  implicit none
  private

  type, public :: gravity_evaluation_result_t
    !! Positive gravitational potential (m2 s-2) and its ITRS gradient
    !! (m s-2).  The acceleration deliberately contains no centrifugal term.
    real(r64) :: potential_m2_per_s2 = 0.0_r64
    real(r64) :: acceleration_itrs_m_per_s2(3) = 0.0_r64
    !! Analytic Cartesian derivative d(acceleration_i)/d(position_j) in
    !! ITRS.  This is the Hessian of the positive gravitational potential;
    !! no centrifugal or frame-rate term is included.
    real(r64) :: position_jacobian_itrs_per_s2(3, 3) = 0.0_r64
    real(r64) :: gm_partial_per_m2(3) = 0.0_r64
    integer :: maximum_degree = -1
    integer :: maximum_order = -1
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type gravity_evaluation_result_t

  type, public :: icgem_gravity_evaluator_t
    private
    real(r64) :: gm_m3_per_s2 = 0.0_r64
    real(r64) :: reference_radius_m = 0.0_r64
    integer :: maximum_degree = -1
    integer :: maximum_order = -1
    logical :: adaptive_degree_enabled = .false.
    integer :: adaptive_minimum_degree = 2
    real(r64) :: adaptive_acceleration_tolerance_m_per_s2 = 0.0_r64
    real(r64), allocatable :: cbar(:)
    real(r64), allocatable :: sbar(:)
    real(r64), allocatable :: degree_coefficient_norm(:)
    real(r64), allocatable :: remaining_degree_weight_max(:)
    real(r64), allocatable :: recurrence_a_cache(:)
    real(r64), allocatable :: recurrence_b_cache(:)
    real(r64), allocatable :: diagonal_factor_cache(:)
    real(r64), allocatable :: first_subdiagonal_factor_cache(:)
  contains
    procedure, public :: gm => prepared_gravity_gm
    procedure, public :: configure_adaptive_degree => configure_prepared_adaptive_degree
    procedure, public :: active_degree_at => prepared_active_degree_at
    procedure, public :: evaluate => evaluate_prepared_gravity
    procedure, public :: evaluate_perturbing => evaluate_prepared_perturbing_gravity
  end type icgem_gravity_evaluator_t

  type, public :: icgem_gravity_evaluator_result_t
    type(icgem_gravity_evaluator_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type icgem_gravity_evaluator_result_t

  public :: prepare_icgem_gravity_evaluator
  public :: prepare_gravity_evaluator_from_coefficients
  public :: move_prepared_gravity_evaluator
  public :: evaluate_perturbing_gravity_from_coefficients

contains

  subroutine move_prepared_gravity_evaluator(source, target)
    !! Transfer a prepared cache without a second allocatable-component copy.
    type(icgem_gravity_evaluator_t), intent(inout) :: source
    type(icgem_gravity_evaluator_t), intent(out) :: target

    target%gm_m3_per_s2 = source%gm_m3_per_s2
    target%reference_radius_m = source%reference_radius_m
    target%maximum_degree = source%maximum_degree
    target%maximum_order = source%maximum_order
    target%adaptive_degree_enabled = source%adaptive_degree_enabled
    target%adaptive_minimum_degree = source%adaptive_minimum_degree
    target%adaptive_acceleration_tolerance_m_per_s2 = &
        source%adaptive_acceleration_tolerance_m_per_s2
    call move_alloc(source%cbar, target%cbar)
    call move_alloc(source%sbar, target%sbar)
    call move_alloc(source%degree_coefficient_norm, &
        target%degree_coefficient_norm)
    call move_alloc(source%remaining_degree_weight_max, &
        target%remaining_degree_weight_max)
    call move_alloc(source%recurrence_a_cache, target%recurrence_a_cache)
    call move_alloc(source%recurrence_b_cache, target%recurrence_b_cache)
    call move_alloc(source%diagonal_factor_cache, &
        target%diagonal_factor_cache)
    call move_alloc(source%first_subdiagonal_factor_cache, &
        target%first_subdiagonal_factor_cache)
    source%gm_m3_per_s2 = 0.0_r64
    source%reference_radius_m = 0.0_r64
    source%maximum_degree = -1
    source%maximum_order = -1
    source%adaptive_degree_enabled = .false.
  end subroutine move_prepared_gravity_evaluator

  pure real(r64) function prepared_gravity_gm(self)
    class(icgem_gravity_evaluator_t), intent(in) :: self

    prepared_gravity_gm = self%gm_m3_per_s2
  end function prepared_gravity_gm

  subroutine configure_prepared_adaptive_degree(self, minimum_degree, &
      acceleration_tolerance_m_per_s2, status)
    class(icgem_gravity_evaluator_t), intent(inout) :: self
    integer, intent(in) :: minimum_degree
    real(r64), intent(in) :: acceleration_tolerance_m_per_s2
    type(operation_status_t), intent(out) :: status

    if (.not. prepared_evaluator_is_valid(self)) then
      status%code = status_invalid_data
      status%message = "prepared gravity evaluator is invalid"
      return
    end if
    if (minimum_degree < 2 .or. minimum_degree > self%maximum_degree .or. &
        .not. ieee_is_finite(acceleration_tolerance_m_per_s2) .or. &
        acceleration_tolerance_m_per_s2 <= 0.0_r64) then
      status%code = status_invalid_argument
      status%message = &
          "adaptive gravity degree requires a valid minimum and positive tolerance"
      return
    end if
    self%adaptive_minimum_degree = minimum_degree
    self%adaptive_acceleration_tolerance_m_per_s2 = &
        acceleration_tolerance_m_per_s2
    self%adaptive_degree_enabled = .true.
    status%code = status_ok
    status%message = "ok"
  end subroutine configure_prepared_adaptive_degree

  pure integer function prepared_active_degree_at(self, position_m) result(active_degree)
    class(icgem_gravity_evaluator_t), intent(in) :: self
    real(r64), intent(in) :: position_m(3)
    real(r64) :: radius_m
    real(r64) :: radial_ratio
    real(r64) :: radial_power
    real(r64) :: acceleration_scale
    real(r64) :: omitted_bound

    active_degree = self%maximum_degree
    if (.not. self%adaptive_degree_enabled) return
    if (.not. position_has_representable_radius(position_m)) return
    radius_m = norm2(position_m)
    if (.not. ieee_is_finite(radius_m) .or. radius_m <= self%reference_radius_m) return
    radial_ratio = self%reference_radius_m / radius_m
    acceleration_scale = self%gm_m3_per_s2 / (radius_m * radius_m)
    active_degree = self%adaptive_minimum_degree
    radial_power = radial_ratio ** (self%adaptive_minimum_degree + 1)
    do while (active_degree < self%maximum_degree)
      omitted_bound = acceleration_scale * radial_power * &
          self%remaining_degree_weight_max(active_degree + 1) / &
          (1.0_r64 - radial_ratio)
      if (omitted_bound <= &
          self%adaptive_acceleration_tolerance_m_per_s2) exit
      active_degree = active_degree + 1
      radial_power = radial_power * radial_ratio
    end do
  end function prepared_active_degree_at

  function prepare_icgem_gravity_evaluator(model, max_degree, max_order) &
      result(result)
    type(icgem_static_gravity_t), intent(in) :: model
    integer, intent(in), optional :: max_degree
    integer, intent(in), optional :: max_order
    type(icgem_gravity_evaluator_result_t) :: result
    logical :: valid

    call resolve_evaluation(model, max_degree, max_order, &
        result%value%maximum_degree, result%value%maximum_order, &
        result%value%gm_m3_per_s2, result%value%reference_radius_m, &
        result%status, valid)
    if (.not. valid) return
    call materialize_coefficients(model, result%value%maximum_degree, &
        result%value%maximum_order, result%value%cbar, result%value%sbar, &
        result%status, valid)
    if (.not. valid) return
    call initialize_degree_norm(result%value, result%status, valid)
    if (.not. valid) return
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function prepare_icgem_gravity_evaluator

  function prepare_gravity_evaluator_from_coefficients(gm_m3_per_s2, &
      reference_radius_m, cbar, sbar, max_degree, max_order) result(result)
    !! Build a reusable evaluator from a complete packed triangular field.
    !!
    !! This neutral entry point lets product-specific time-variable providers
    !! materialize coefficients for one epoch while reusing the same
    !! pole-safe Cartesian solid-harmonic kernel as the static ICGEM model.
    real(r64), intent(in) :: gm_m3_per_s2
    real(r64), intent(in) :: reference_radius_m
    real(r64), intent(in) :: cbar(:)
    real(r64), intent(in) :: sbar(:)
    integer, intent(in) :: max_degree
    integer, intent(in), optional :: max_order
    type(icgem_gravity_evaluator_result_t) :: result
    integer :: degree
    integer :: first
    integer :: last
    integer :: resolved_order
    integer(i64) :: coefficient_count
    integer(i64) :: packed_product
    logical :: valid

    if (max_degree < 0) then
      result%status%code = status_invalid_argument
      result%status%message = "gravity maximum degree must be nonnegative"
      return
    end if
    packed_product = (int(max_degree, i64) + 1_i64) * &
        (int(max_degree, i64) + 2_i64)
    if (packed_product <= 0_i64 .or. &
        packed_product > int(huge(0), i64)) then
      result%status%code = status_invalid_argument
      result%status%message = &
          "gravity maximum degree exceeds packed-index integer capacity"
      return
    end if
    coefficient_count = packed_product / 2_i64
    resolved_order = max_degree
    if (present(max_order)) resolved_order = max_order
    if (resolved_order < 0 .or. resolved_order > max_degree) then
      result%status%code = status_invalid_argument
      result%status%message = &
          "gravity maximum order must lie between zero and maximum degree"
      return
    end if
    if (.not. ieee_is_finite(gm_m3_per_s2) .or. gm_m3_per_s2 <= 0.0_r64 .or. &
        .not. ieee_is_finite(reference_radius_m) .or. &
        reference_radius_m <= 0.0_r64) then
      result%status%code = status_invalid_argument
      result%status%message = "gravity GM and reference radius must be finite and positive"
      return
    end if
    if (int(size(cbar), i64) /= coefficient_count .or. &
        int(size(sbar), i64) /= coefficient_count .or. &
        .not. all(ieee_is_finite(cbar)) .or. &
        .not. all(ieee_is_finite(sbar))) then
      result%status%code = status_invalid_data
      result%status%message = &
          "gravity coefficients must be a finite complete packed triangle"
      return
    end if

    result%value%gm_m3_per_s2 = gm_m3_per_s2
    result%value%reference_radius_m = reference_radius_m
    result%value%maximum_degree = max_degree
    result%value%maximum_order = resolved_order
    allocate(result%value%cbar(size(cbar)), result%value%sbar(size(sbar)))
    result%value%cbar = cbar
    result%value%sbar = sbar
    if (resolved_order < max_degree) then
      do degree = resolved_order + 1, max_degree
        first = packed_index(degree, resolved_order + 1)
        last = packed_index(degree, degree)
        result%value%cbar(first:last) = 0.0_r64
        result%value%sbar(first:last) = 0.0_r64
      end do
    end if
    call initialize_degree_norm(result%value, result%status, valid)
    if (.not. valid) return
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function prepare_gravity_evaluator_from_coefficients

  function evaluate_perturbing_gravity_from_coefficients(gm_m3_per_s2, &
      reference_radius_m, cbar, sbar, max_degree, max_order, &
      position_itrs_m, include_position_jacobian) result(result)
    !! Evaluate one complete packed triangular perturbing field without
    !! materializing a second coefficient cache.  This is intended for
    !! epoch-dependent providers whose coefficient arrays already own the
    !! exact field for the current force evaluation.
    real(r64), intent(in) :: gm_m3_per_s2
    real(r64), intent(in) :: reference_radius_m
    real(r64), intent(in) :: cbar(:)
    real(r64), intent(in) :: sbar(:)
    integer, intent(in) :: max_degree
    integer, intent(in) :: max_order
    real(r64), intent(in) :: position_itrs_m(3)
    logical, intent(in), optional :: include_position_jacobian
    type(gravity_evaluation_result_t) :: result
    integer(i64) :: coefficient_count
    integer(i64) :: packed_product
    logical :: compute_position_jacobian
    logical :: evaluation_valid

    if (max_degree < 0) then
      result%status%code = status_invalid_argument
      result%status%message = "gravity maximum degree must be nonnegative"
      return
    end if
    packed_product = (int(max_degree, i64) + 1_i64) * &
        (int(max_degree, i64) + 2_i64)
    if (packed_product <= 0_i64 .or. &
        packed_product > int(huge(0), i64)) then
      result%status%code = status_invalid_argument
      result%status%message = &
          "gravity maximum degree exceeds packed-index integer capacity"
      return
    end if
    coefficient_count = packed_product / 2_i64
    if (max_order < 0 .or. max_order > max_degree) then
      result%status%code = status_invalid_argument
      result%status%message = &
          "gravity maximum order must lie between zero and maximum degree"
      return
    end if
    if (.not. ieee_is_finite(gm_m3_per_s2) .or. gm_m3_per_s2 <= 0.0_r64 .or. &
        .not. ieee_is_finite(reference_radius_m) .or. &
        reference_radius_m <= 0.0_r64) then
      result%status%code = status_invalid_argument
      result%status%message = &
          "gravity GM and reference radius must be finite and positive"
      return
    end if
    if (int(size(cbar), i64) /= coefficient_count .or. &
        int(size(sbar), i64) /= coefficient_count .or. &
        .not. all(ieee_is_finite(cbar)) .or. &
        .not. all(ieee_is_finite(sbar))) then
      result%status%code = status_invalid_data
      result%status%message = &
          "gravity coefficients must be a finite complete packed triangle"
      return
    end if
    if (.not. position_has_representable_radius(position_itrs_m)) then
      call fail_single(result, &
          "ITRS gravity position must be finite and non-zero")
      return
    end if

    compute_position_jacobian = .true.
    if (present(include_position_jacobian)) then
      compute_position_jacobian = include_position_jacobian
    end if
    call evaluate_materialized(position_itrs_m, gm_m3_per_s2, &
        reference_radius_m, cbar, sbar, max_degree, max_order, 2, &
        result%potential_m2_per_s2, result%acceleration_itrs_m_per_s2, &
        result%position_jacobian_itrs_per_s2, evaluation_valid, &
        compute_position_jacobian)
    if (.not. evaluation_valid) then
      call fail_single(result, &
          "gravity position is outside the numerical validity domain", &
          status_outside_validity)
      return
    end if
    result%gm_partial_per_m2 = result%acceleration_itrs_m_per_s2 / &
        gm_m3_per_s2
    result%maximum_degree = max_degree
    result%maximum_order = max_order
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function evaluate_perturbing_gravity_from_coefficients

  function evaluate_prepared_gravity(self, position_itrs_m, include_position_jacobian) result(result)
    class(icgem_gravity_evaluator_t), intent(in) :: self
    real(r64), intent(in) :: position_itrs_m(3)
    logical, intent(in), optional :: include_position_jacobian
    type(gravity_evaluation_result_t) :: result

    call evaluate_prepared_one(self, position_itrs_m, 0, result, include_position_jacobian)
  end function evaluate_prepared_gravity

  function evaluate_prepared_perturbing_gravity(self, position_itrs_m, include_position_jacobian) &
      result(result)
    class(icgem_gravity_evaluator_t), intent(in) :: self
    real(r64), intent(in) :: position_itrs_m(3)
    logical, intent(in), optional :: include_position_jacobian
    type(gravity_evaluation_result_t) :: result

    call evaluate_prepared_one(self, position_itrs_m, 2, result, include_position_jacobian)
  end function evaluate_prepared_perturbing_gravity

  subroutine evaluate_prepared_one(self, position_itrs_m, first_degree, result, include_position_jacobian)
    class(icgem_gravity_evaluator_t), intent(in) :: self
    real(r64), intent(in) :: position_itrs_m(3)
    integer, intent(in) :: first_degree
    type(gravity_evaluation_result_t), intent(out) :: result
    logical, intent(in), optional :: include_position_jacobian
    logical :: evaluation_valid
    logical :: compute_position_jacobian
    integer :: active_degree
    integer :: active_order

    compute_position_jacobian = .true.
    if (present(include_position_jacobian)) compute_position_jacobian = include_position_jacobian

    if (.not. prepared_evaluator_is_valid(self)) then
      result%status%code = status_invalid_data
      result%status%message = "prepared ICGEM gravity evaluator is invalid"
      return
    end if
    if (.not. position_has_representable_radius(position_itrs_m)) then
      call fail_single(result, "ITRS gravity position must be finite and non-zero")
      return
    end if

    active_degree = self%active_degree_at(position_itrs_m)
    active_order = min(self%maximum_order, active_degree)
    call evaluate_materialized(position_itrs_m, self%gm_m3_per_s2, &
        self%reference_radius_m, self%cbar, self%sbar, active_degree, &
        active_order, first_degree, result%potential_m2_per_s2, &
        result%acceleration_itrs_m_per_s2, &
        result%position_jacobian_itrs_per_s2, evaluation_valid, &
        compute_position_jacobian, self%recurrence_a_cache, &
        self%recurrence_b_cache, self%diagonal_factor_cache, &
        self%first_subdiagonal_factor_cache)
    if (.not. evaluation_valid) then
      call fail_single(result, &
          "gravity position is outside the numerical validity domain", &
          status_outside_validity)
      return
    end if
    result%gm_partial_per_m2 = result%acceleration_itrs_m_per_s2 / &
                               self%gm_m3_per_s2
    result%maximum_degree = active_degree
    result%maximum_order = active_order
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end subroutine evaluate_prepared_one

  pure logical function prepared_evaluator_is_valid(self)
    class(icgem_gravity_evaluator_t), intent(in) :: self

    prepared_evaluator_is_valid = .false.
    if (self%maximum_degree < 0 .or. self%maximum_order < 0 .or. &
        self%maximum_order > self%maximum_degree) return
    if (.not. ieee_is_finite(self%gm_m3_per_s2) .or. &
        self%gm_m3_per_s2 <= 0.0_r64 .or. &
        .not. ieee_is_finite(self%reference_radius_m) .or. &
        self%reference_radius_m <= 0.0_r64) return
    if (.not. allocated(self%cbar) .or. .not. allocated(self%sbar) .or. &
        .not. allocated(self%degree_coefficient_norm) .or. &
        .not. allocated(self%remaining_degree_weight_max) .or. &
        .not. allocated(self%recurrence_a_cache) .or. &
        .not. allocated(self%recurrence_b_cache) .or. &
        .not. allocated(self%diagonal_factor_cache) .or. &
        .not. allocated(self%first_subdiagonal_factor_cache)) return
    prepared_evaluator_is_valid = &
        size(self%cbar) == packed_count(self%maximum_degree) .and. &
        size(self%sbar) == packed_count(self%maximum_degree) .and. &
        size(self%recurrence_a_cache) == packed_count(self%maximum_degree) .and. &
        size(self%recurrence_b_cache) == packed_count(self%maximum_degree) .and. &
        lbound(self%diagonal_factor_cache, 1) == 0 .and. &
        ubound(self%diagonal_factor_cache, 1) == self%maximum_order .and. &
        lbound(self%first_subdiagonal_factor_cache, 1) == 0 .and. &
        ubound(self%first_subdiagonal_factor_cache, 1) == self%maximum_order .and. &
        lbound(self%degree_coefficient_norm, 1) == 0 .and. &
        ubound(self%degree_coefficient_norm, 1) == self%maximum_degree .and. &
        lbound(self%remaining_degree_weight_max, 1) == 0 .and. &
        ubound(self%remaining_degree_weight_max, 1) == self%maximum_degree + 1
  end function prepared_evaluator_is_valid

  subroutine initialize_degree_norm(self, status, valid)
    type(icgem_gravity_evaluator_t), intent(inout) :: self
    type(operation_status_t), intent(out) :: status
    logical, intent(out) :: valid
    integer :: allocation_status
    integer :: degree
    integer :: order
    integer :: first
    integer :: last
    integer :: packed

    valid = .false.
    allocate(self%degree_coefficient_norm(0:self%maximum_degree), &
        self%remaining_degree_weight_max(0:self%maximum_degree + 1), &
        self%recurrence_a_cache(packed_count(self%maximum_degree)), &
        self%recurrence_b_cache(packed_count(self%maximum_degree)), &
        self%diagonal_factor_cache(0:self%maximum_order), &
        self%first_subdiagonal_factor_cache(0:self%maximum_order), &
        stat=allocation_status)
    if (allocation_status /= 0) then
      status%code = status_invalid_data
      status%message = "cannot allocate gravity degree-power/recurrence cache"
      return
    end if
    self%recurrence_a_cache = 0.0_r64
    self%recurrence_b_cache = 0.0_r64
    self%diagonal_factor_cache = 1.0_r64
    self%first_subdiagonal_factor_cache = 0.0_r64
    do order = 1, self%maximum_order
      if (order == 1) then
        self%diagonal_factor_cache(order) = sqrt(3.0_r64)
      else
        self%diagonal_factor_cache(order) = sqrt( &
            real(2 * order + 1, r64) / real(2 * order, r64))
      end if
    end do
    do order = 0, min(self%maximum_order, self%maximum_degree - 1)
      self%first_subdiagonal_factor_cache(order) = &
          sqrt(real(2 * order + 3, r64))
      do degree = order + 2, self%maximum_degree
        packed = packed_index(degree, order)
        self%recurrence_a_cache(packed) = sqrt( &
            real(2 * degree - 1, r64) * real(2 * degree + 1, r64) / &
            (real(degree - order, r64) * real(degree + order, r64)))
        self%recurrence_b_cache(packed) = sqrt( &
            real(2 * degree + 1, r64) * &
            real(degree - 1 - order, r64) * &
            real(degree - 1 + order, r64) / &
            (real(2 * degree - 3, r64) * &
             real(degree - order, r64) * real(degree + order, r64)))
      end do
    end do
    do degree = 0, self%maximum_degree
      first = packed_index(degree, 0)
      last = packed_index(degree, degree)
      self%degree_coefficient_norm(degree) = sqrt(sum( &
          self%cbar(first:last)**2 + self%sbar(first:last)**2))
    end do
    self%remaining_degree_weight_max(self%maximum_degree + 1) = 0.0_r64
    do degree = self%maximum_degree, 0, -1
      self%remaining_degree_weight_max(degree) = max( &
          self%remaining_degree_weight_max(degree + 1), &
          real(degree + 1, r64) * sqrt(real(2 * degree + 1, r64)) * &
          self%degree_coefficient_norm(degree))
    end do
    if (.not. all(ieee_is_finite(self%degree_coefficient_norm)) .or. &
        .not. all(ieee_is_finite(self%remaining_degree_weight_max)) .or. &
        .not. all(ieee_is_finite(self%recurrence_a_cache)) .or. &
        .not. all(ieee_is_finite(self%recurrence_b_cache)) .or. &
        .not. all(ieee_is_finite(self%diagonal_factor_cache)) .or. &
        .not. all(ieee_is_finite(self%first_subdiagonal_factor_cache))) then
      status%code = status_invalid_data
      status%message = "gravity degree-power/recurrence cache is non-finite"
      return
    end if
    status%code = status_ok
    status%message = "ok"
    valid = .true.
  end subroutine initialize_degree_norm

  subroutine resolve_evaluation(model, requested_degree, requested_order, &
      maximum_degree, maximum_order, gm_m3_per_s2, reference_radius_m, status, valid)
    type(icgem_static_gravity_t), intent(in) :: model
    integer, intent(in), optional :: requested_degree
    integer, intent(in), optional :: requested_order
    integer, intent(out) :: maximum_degree
    integer, intent(out) :: maximum_order
    real(r64), intent(out) :: gm_m3_per_s2
    real(r64), intent(out) :: reference_radius_m
    type(operation_status_t), intent(out) :: status
    logical, intent(out) :: valid
    integer :: loaded_degree

    valid = .false.
    maximum_degree = -1
    maximum_order = -1
    gm_m3_per_s2 = model%gm()
    reference_radius_m = model%reference_radius()
    loaded_degree = model%max_degree()
    if (loaded_degree < 0 .or. .not. ieee_is_finite(gm_m3_per_s2) .or. &
        .not. ieee_is_finite(reference_radius_m) .or. gm_m3_per_s2 <= 0.0_r64 .or. &
        reference_radius_m <= 0.0_r64) then
      status%code = status_invalid_data
      status%message = "ICGEM gravity model is unavailable or invalid"
      return
    end if

    maximum_degree = loaded_degree
    if (present(requested_degree)) maximum_degree = requested_degree
    if (maximum_degree < 0 .or. maximum_degree > loaded_degree) then
      status%code = status_invalid_argument
      status%message = "gravity maximum degree is outside the loaded model"
      return
    end if
    maximum_order = maximum_degree
    if (present(requested_order)) maximum_order = requested_order
    if (maximum_order < 0 .or. maximum_order > maximum_degree) then
      status%code = status_invalid_argument
      status%message = "gravity maximum order must lie between zero and maximum degree"
      return
    end if
    status%code = status_ok
    status%message = "ok"
    valid = .true.
  end subroutine resolve_evaluation

  subroutine materialize_coefficients(model, maximum_degree, maximum_order, &
      cbar, sbar, status, valid)
    type(icgem_static_gravity_t), intent(in) :: model
    integer, intent(in) :: maximum_degree
    integer, intent(in) :: maximum_order
    real(r64), allocatable, intent(out) :: cbar(:)
    real(r64), allocatable, intent(out) :: sbar(:)
    type(operation_status_t), intent(out) :: status
    logical, intent(out) :: valid

    valid = .false.
    call model%copy_coefficients(maximum_degree, maximum_order, cbar, sbar, status)
    valid = status%is_ok() .and. allocated(cbar) .and. allocated(sbar) .and. &
        all(ieee_is_finite(cbar)) .and. all(ieee_is_finite(sbar))
    if (.not. valid .and. status%is_ok()) then
      status%code = status_invalid_data
      status%message = "gravity coefficient cache contains invalid data"
    end if
  end subroutine materialize_coefficients

  pure subroutine evaluate_materialized(position_itrs_m, gm_m3_per_s2, &
      reference_radius_m, cbar, sbar, maximum_degree, maximum_order, first_degree, &
      potential_m2_per_s2, acceleration_itrs_m_per_s2, &
      position_jacobian_itrs_per_s2, valid, include_position_jacobian, &
      recurrence_a_values, recurrence_b_values, diagonal_factor_values, &
      first_subdiagonal_factor_values)
    !! Cartesian solid-harmonic gradient.  With p = r/r and h_n(p) the degree
    !! n angular part, the contribution is
    !!
    !!   GM (a/r)^n / r^2 [grad_p h_n - p((n+1)h_n + p.grad_p h_n)].
    !!
    !! The projection removes the arbitrary off-unit-sphere extension of the
    !! polynomial q_nm(z/r) Re[(x/r+i y/r)^m], so no polar longitude division
    !! is introduced.
    real(r64), intent(in) :: position_itrs_m(3)
    real(r64), intent(in) :: gm_m3_per_s2
    real(r64), intent(in) :: reference_radius_m
    real(r64), intent(in) :: cbar(:)
    real(r64), intent(in) :: sbar(:)
    integer, intent(in) :: maximum_degree
    integer, intent(in) :: maximum_order
    integer, intent(in) :: first_degree
    real(r64), intent(out) :: potential_m2_per_s2
    real(r64), intent(out) :: acceleration_itrs_m_per_s2(3)
    real(r64), intent(out) :: position_jacobian_itrs_per_s2(3, 3)
    logical, intent(out) :: valid
    logical, intent(in), optional :: include_position_jacobian
    real(r64), intent(in), optional :: recurrence_a_values(:)
    real(r64), intent(in), optional :: recurrence_b_values(:)
    real(r64), intent(in), optional :: diagonal_factor_values(0:)
    real(r64), intent(in), optional :: first_subdiagonal_factor_values(0:)
    real(r64) :: h(0:maximum_degree)
    real(r64) :: h_correction(0:maximum_degree)
    real(r64) :: gradient_u(0:maximum_degree)
    real(r64) :: gradient_u_correction(0:maximum_degree)
    real(r64) :: gradient_v(0:maximum_degree)
    real(r64) :: gradient_v_correction(0:maximum_degree)
    real(r64) :: gradient_t(0:maximum_degree)
    real(r64) :: gradient_t_correction(0:maximum_degree)
    real(r64) :: hessian_uu(0:maximum_degree)
    real(r64) :: hessian_uu_correction(0:maximum_degree)
    real(r64) :: hessian_uv(0:maximum_degree)
    real(r64) :: hessian_uv_correction(0:maximum_degree)
    real(r64) :: hessian_ut(0:maximum_degree)
    real(r64) :: hessian_ut_correction(0:maximum_degree)
    real(r64) :: hessian_vv(0:maximum_degree)
    real(r64) :: hessian_vv_correction(0:maximum_degree)
    real(r64) :: hessian_vt(0:maximum_degree)
    real(r64) :: hessian_vt_correction(0:maximum_degree)
    real(r64) :: hessian_tt(0:maximum_degree)
    real(r64) :: hessian_tt_correction(0:maximum_degree)
    real(r64) :: position_scale
    real(r64) :: radius_scaled
    real(r64) :: radius_m
    real(r64) :: p(3)
    real(r64) :: radial_ratio
    real(r64) :: radial_power
    ! Each solid-harmonic state stores real/imaginary rows and columns for
    ! value, d/du, d/dv, d/dt, d2/du2, d2/dudv, d2/dudt,
    ! d2/dv2, d2/dvdt, and d2/dt2. Recursing on the product
    ! q_nm(t)*(u+i*v)^m avoids the q_nm overflow / power underflow pair that a
    ! factored representation suffers near the rotation axis at high degree.
    real(r64) :: diagonal(2, 10)
    real(r64) :: previous_diagonal(2, 10)
    real(r64) :: n_minus_two(2, 10)
    real(r64) :: n_minus_one(2, 10)
    real(r64) :: current(2, 10)
    real(r64) :: diagonal_factor
    real(r64) :: recurrence_a
    real(r64) :: recurrence_b
    real(r64) :: degree_gradient(3)
    real(r64) :: degree_hessian(3, 3)
    real(r64) :: tangent_projector(3, 3)
    real(r64) :: acceleration_angular_derivative(3, 3)
    real(r64) :: q_gradient(3)
    real(r64) :: radial_projection
    real(r64) :: potential_correction
    real(r64) :: acceleration_correction(3)
    real(r64) :: jacobian_correction(3, 3)
    real(r64) :: term_acceleration(3)
    real(r64) :: term_jacobian(3, 3)
    real(r64) :: term_potential
    real(r64) :: acceleration_scale
    real(r64) :: angular_scalar
    integer :: degree
    integer :: order
    integer :: component
    integer :: component_count
    logical :: compute_position_jacobian
    logical :: use_recurrence_cache
    logical :: any_recurrence_cache

    potential_m2_per_s2 = 0.0_r64
    acceleration_itrs_m_per_s2 = 0.0_r64
    position_jacobian_itrs_per_s2 = 0.0_r64
    valid = .false.
    compute_position_jacobian = .true.
    if (present(include_position_jacobian)) compute_position_jacobian = include_position_jacobian
    any_recurrence_cache = present(recurrence_a_values) .or. &
        present(recurrence_b_values) .or. present(diagonal_factor_values) .or. &
        present(first_subdiagonal_factor_values)
    use_recurrence_cache = present(recurrence_a_values) .and. &
        present(recurrence_b_values) .and. present(diagonal_factor_values) .and. &
        present(first_subdiagonal_factor_values)
    if (any_recurrence_cache .and. .not. use_recurrence_cache) return
    if (.not. compute_position_jacobian) then
      call evaluate_materialized_acceleration_only(position_itrs_m, &
          gm_m3_per_s2, reference_radius_m, cbar, sbar, maximum_degree, &
          maximum_order, first_degree, potential_m2_per_s2, &
          acceleration_itrs_m_per_s2, valid, recurrence_a_values, &
          recurrence_b_values, diagonal_factor_values, &
          first_subdiagonal_factor_values)
      return
    end if
    component_count = 4
    if (compute_position_jacobian) component_count = 10
    if (.not. position_has_representable_radius(position_itrs_m)) return

    position_scale = maxval(abs(position_itrs_m))
    radius_scaled = norm2(position_itrs_m / position_scale)
    radius_m = position_scale * radius_scaled
    if (.not. ieee_is_finite(radius_m) .or. radius_m <= 0.0_r64) return
    ! This is an exterior spherical-harmonic model. Reject internal points
    ! before forming (a/r)^n; doing so also prevents silent overflow for tiny
    ! but representable non-zero radii.
    if (radius_m < reference_radius_m) return
    p = position_itrs_m / radius_m
    radial_ratio = reference_radius_m / radius_m
    if (.not. all(ieee_is_finite(p)) .or. .not. ieee_is_finite(radial_ratio)) return

    h = 0.0_r64
    h_correction = 0.0_r64
    gradient_u = 0.0_r64
    gradient_u_correction = 0.0_r64
    gradient_v = 0.0_r64
    gradient_v_correction = 0.0_r64
    gradient_t = 0.0_r64
    gradient_t_correction = 0.0_r64
    hessian_uu = 0.0_r64
    hessian_uu_correction = 0.0_r64
    hessian_uv = 0.0_r64
    hessian_uv_correction = 0.0_r64
    hessian_ut = 0.0_r64
    hessian_ut_correction = 0.0_r64
    hessian_vv = 0.0_r64
    hessian_vv_correction = 0.0_r64
    hessian_vt = 0.0_r64
    hessian_vt_correction = 0.0_r64
    hessian_tt = 0.0_r64
    hessian_tt_correction = 0.0_r64
    diagonal = 0.0_r64
    diagonal(1, 1) = 1.0_r64
    do order = 0, maximum_order
      if (order > 0) then
        previous_diagonal(:, 1:component_count) = &
            diagonal(:, 1:component_count)
        if (use_recurrence_cache) then
          diagonal_factor = diagonal_factor_values(order)
        else if (order == 1) then
          diagonal_factor = sqrt(3.0_r64)
        else
          diagonal_factor = sqrt( &
              real(2 * order + 1, r64) / real(2 * order, r64))
        end if
        do component = 1, component_count
          diagonal(1, component) = diagonal_factor * &
              (p(1) * previous_diagonal(1, component) - &
               p(2) * previous_diagonal(2, component))
          diagonal(2, component) = diagonal_factor * &
              (p(2) * previous_diagonal(1, component) + &
               p(1) * previous_diagonal(2, component))
        end do
        diagonal(1, 2) = diagonal(1, 2) + &
                         diagonal_factor * previous_diagonal(1, 1)
        diagonal(2, 2) = diagonal(2, 2) + &
                         diagonal_factor * previous_diagonal(2, 1)
        diagonal(1, 3) = diagonal(1, 3) - &
                         diagonal_factor * previous_diagonal(2, 1)
        diagonal(2, 3) = diagonal(2, 3) + &
                         diagonal_factor * previous_diagonal(1, 1)
        if (compute_position_jacobian) then
          diagonal(1, 5) = diagonal(1, 5) + &
                           2.0_r64 * diagonal_factor * previous_diagonal(1, 2)
          diagonal(2, 5) = diagonal(2, 5) + &
                           2.0_r64 * diagonal_factor * previous_diagonal(2, 2)
          diagonal(1, 6) = diagonal(1, 6) + diagonal_factor * &
              (previous_diagonal(1, 3) - previous_diagonal(2, 2))
          diagonal(2, 6) = diagonal(2, 6) + diagonal_factor * &
              (previous_diagonal(2, 3) + previous_diagonal(1, 2))
          diagonal(:, 7) = diagonal(:, 7) + &
                           diagonal_factor * previous_diagonal(:, 4)
          diagonal(1, 8) = diagonal(1, 8) - &
                           2.0_r64 * diagonal_factor * previous_diagonal(2, 3)
          diagonal(2, 8) = diagonal(2, 8) + &
                           2.0_r64 * diagonal_factor * previous_diagonal(1, 3)
          diagonal(1, 9) = diagonal(1, 9) - &
                           diagonal_factor * previous_diagonal(2, 4)
          diagonal(2, 9) = diagonal(2, 9) + &
                           diagonal_factor * previous_diagonal(1, 4)
        end if
      end if
      call add_harmonic_term(order, order, diagonal, cbar, sbar, h, h_correction, &
          gradient_u, gradient_u_correction, gradient_v, gradient_v_correction, &
          gradient_t, gradient_t_correction, hessian_uu, hessian_uu_correction, &
          hessian_uv, hessian_uv_correction, hessian_ut, hessian_ut_correction, &
          hessian_vv, hessian_vv_correction, hessian_vt, hessian_vt_correction, &
          hessian_tt, hessian_tt_correction, component_count)

      if (order >= maximum_degree) cycle
      n_minus_two(:, 1:component_count) = diagonal(:, 1:component_count)
      if (use_recurrence_cache) then
        diagonal_factor = first_subdiagonal_factor_values(order)
      else
        diagonal_factor = sqrt(real(2 * order + 3, r64))
      end if
      n_minus_one(:, 1:component_count) = diagonal_factor * p(3) * &
          diagonal(:, 1:component_count)
      n_minus_one(:, 4) = diagonal_factor * &
          (diagonal(:, 1) + p(3) * diagonal(:, 4))
      if (compute_position_jacobian) then
        n_minus_one(:, 7) = diagonal_factor * &
            (diagonal(:, 2) + p(3) * diagonal(:, 7))
        n_minus_one(:, 9) = diagonal_factor * &
            (diagonal(:, 3) + p(3) * diagonal(:, 9))
        n_minus_one(:, 10) = diagonal_factor * &
            (2.0_r64 * diagonal(:, 4) + p(3) * diagonal(:, 10))
      end if
      call add_harmonic_term(order + 1, order, n_minus_one, cbar, sbar, h, h_correction, &
          gradient_u, gradient_u_correction, gradient_v, gradient_v_correction, &
          gradient_t, gradient_t_correction, hessian_uu, hessian_uu_correction, &
          hessian_uv, hessian_uv_correction, hessian_ut, hessian_ut_correction, &
          hessian_vv, hessian_vv_correction, hessian_vt, hessian_vt_correction, &
          hessian_tt, hessian_tt_correction, component_count)

      do degree = order + 2, maximum_degree
        if (use_recurrence_cache) then
          recurrence_a = recurrence_a_values(packed_index(degree, order))
          recurrence_b = recurrence_b_values(packed_index(degree, order))
        else
          recurrence_a = sqrt( &
              real(2 * degree - 1, r64) * real(2 * degree + 1, r64) / &
              (real(degree - order, r64) * real(degree + order, r64)))
          recurrence_b = sqrt( &
              real(2 * degree + 1, r64) * &
              real(degree - 1 - order, r64) * &
              real(degree - 1 + order, r64) / &
              (real(2 * degree - 3, r64) * &
               real(degree - order, r64) * real(degree + order, r64)))
        end if
        current(:, 1:component_count) = recurrence_a * p(3) * &
            n_minus_one(:, 1:component_count) - recurrence_b * &
            n_minus_two(:, 1:component_count)
        current(:, 4) = recurrence_a * &
            (n_minus_one(:, 1) + p(3) * n_minus_one(:, 4)) - &
            recurrence_b * n_minus_two(:, 4)
        if (compute_position_jacobian) then
          current(:, 7) = recurrence_a * &
              (n_minus_one(:, 2) + p(3) * n_minus_one(:, 7)) - &
              recurrence_b * n_minus_two(:, 7)
          current(:, 9) = recurrence_a * &
              (n_minus_one(:, 3) + p(3) * n_minus_one(:, 9)) - &
              recurrence_b * n_minus_two(:, 9)
          current(:, 10) = recurrence_a * &
              (2.0_r64 * n_minus_one(:, 4) + p(3) * n_minus_one(:, 10)) - &
              recurrence_b * n_minus_two(:, 10)
        end if
        call add_harmonic_term(degree, order, current, cbar, sbar, h, h_correction, &
            gradient_u, gradient_u_correction, gradient_v, gradient_v_correction, &
            gradient_t, gradient_t_correction, hessian_uu, hessian_uu_correction, &
            hessian_uv, hessian_uv_correction, hessian_ut, hessian_ut_correction, &
            hessian_vv, hessian_vv_correction, hessian_vt, hessian_vt_correction, &
            hessian_tt, hessian_tt_correction, component_count)
        n_minus_two(:, 1:component_count) = n_minus_one(:, 1:component_count)
        n_minus_one(:, 1:component_count) = current(:, 1:component_count)
      end do
    end do

    radial_power = 1.0_r64
    potential_correction = 0.0_r64
    acceleration_correction = 0.0_r64
    jacobian_correction = 0.0_r64
    tangent_projector = -outer_product_3(p, p)
    do component = 1, 3
      tangent_projector(component, component) = &
          tangent_projector(component, component) + 1.0_r64
    end do
    do degree = 0, maximum_degree
      ! At sufficiently large radius the exterior radial series can
      ! underflow to an exact zero.  All remaining higher-degree terms are
      ! then mathematically zero; stop before forming term_acceleration /
      ! acceleration_scale (0/0), which would falsely invalidate a finite
      ! far-field evaluation.
      if (radial_power == 0.0_r64) exit
      if (degree >= first_degree) then
        degree_gradient = [gradient_u(degree), gradient_v(degree), &
                           gradient_t(degree)]
        radial_projection = dot_product(p, degree_gradient)
        term_potential = gm_m3_per_s2 / radius_m * radial_power * h(degree)
        acceleration_scale = gm_m3_per_s2 / (radius_m * radius_m) * &
            radial_power
        if (acceleration_scale == 0.0_r64) exit
        angular_scalar = radial_projection + &
            real(degree + 1, r64) * h(degree)
        term_acceleration = acceleration_scale * &
            (degree_gradient - p * angular_scalar)
        term_jacobian = 0.0_r64
        if (compute_position_jacobian) then
          degree_hessian(1, :) = [hessian_uu(degree), hessian_uv(degree), &
                                  hessian_ut(degree)]
          degree_hessian(2, :) = [hessian_uv(degree), hessian_vv(degree), &
                                  hessian_vt(degree)]
          degree_hessian(3, :) = [hessian_ut(degree), hessian_vt(degree), &
                                  hessian_tt(degree)]
          q_gradient = real(degree + 2, r64) * degree_gradient + &
              matmul(degree_hessian, p)
          acceleration_angular_derivative = degree_hessian - &
              outer_product_3(p, q_gradient)
          do component = 1, 3
            acceleration_angular_derivative(component, component) = &
                acceleration_angular_derivative(component, component) - &
                angular_scalar
          end do
          term_jacobian = acceleration_scale / radius_m * &
              (matmul(acceleration_angular_derivative, tangent_projector) - &
               real(degree + 2, r64) * &
               outer_product_3(term_acceleration / acceleration_scale, p))
        end if
        if (.not. ieee_is_finite(term_potential) .or. &
            .not. all(ieee_is_finite(term_acceleration)) .or. &
            .not. all(ieee_is_finite(term_jacobian))) return
        call compensated_add(potential_m2_per_s2, potential_correction, term_potential)
        call compensated_add(acceleration_itrs_m_per_s2(1), acceleration_correction(1), &
                             term_acceleration(1))
        call compensated_add(acceleration_itrs_m_per_s2(2), acceleration_correction(2), &
                             term_acceleration(2))
        call compensated_add(acceleration_itrs_m_per_s2(3), acceleration_correction(3), &
                             term_acceleration(3))
        if (compute_position_jacobian) then
          call compensated_add_matrix(position_jacobian_itrs_per_s2, &
                                      jacobian_correction, term_jacobian)
        end if
      end if
      if (degree < maximum_degree) then
        radial_power = radial_power * radial_ratio
        if (.not. ieee_is_finite(radial_power)) return
      end if
    end do
    valid = ieee_is_finite(potential_m2_per_s2) .and. &
            all(ieee_is_finite(acceleration_itrs_m_per_s2)) .and. &
            all(ieee_is_finite(position_jacobian_itrs_per_s2))
  end subroutine evaluate_materialized

  pure subroutine evaluate_materialized_acceleration_only(position_itrs_m, &
      gm_m3_per_s2, reference_radius_m, cbar, sbar, maximum_degree, &
      maximum_order, first_degree, potential_m2_per_s2, &
      acceleration_itrs_m_per_s2, valid, recurrence_a_values, &
      recurrence_b_values, diagonal_factor_values, &
      first_subdiagonal_factor_values)
    !! Four-component value/gradient recurrence used when an STM is not
    !! requested.  Keeping Hessian states out of this path is materially
    !! faster than carrying ten solid-harmonic components filled with zeros.
    real(r64), intent(in) :: position_itrs_m(3)
    real(r64), intent(in) :: gm_m3_per_s2
    real(r64), intent(in) :: reference_radius_m
    real(r64), intent(in) :: cbar(:)
    real(r64), intent(in) :: sbar(:)
    integer, intent(in) :: maximum_degree
    integer, intent(in) :: maximum_order
    integer, intent(in) :: first_degree
    real(r64), intent(out) :: potential_m2_per_s2
    real(r64), intent(out) :: acceleration_itrs_m_per_s2(3)
    logical, intent(out) :: valid
    real(r64), intent(in), optional :: recurrence_a_values(:)
    real(r64), intent(in), optional :: recurrence_b_values(:)
    real(r64), intent(in), optional :: diagonal_factor_values(0:)
    real(r64), intent(in), optional :: first_subdiagonal_factor_values(0:)
    real(r64) :: h(0:maximum_degree)
    real(r64) :: h_correction(0:maximum_degree)
    real(r64) :: gradient_u(0:maximum_degree)
    real(r64) :: gradient_u_correction(0:maximum_degree)
    real(r64) :: gradient_v(0:maximum_degree)
    real(r64) :: gradient_v_correction(0:maximum_degree)
    real(r64) :: gradient_t(0:maximum_degree)
    real(r64) :: gradient_t_correction(0:maximum_degree)
    real(r64) :: diagonal(2, 4)
    real(r64) :: previous_diagonal(2, 4)
    real(r64) :: n_minus_two(2, 4)
    real(r64) :: n_minus_one(2, 4)
    real(r64) :: current(2, 4)
    real(r64) :: position_scale
    real(r64) :: radius_scaled
    real(r64) :: radius_m
    real(r64) :: p(3)
    real(r64) :: radial_ratio
    real(r64) :: radial_power
    real(r64) :: diagonal_factor
    real(r64) :: recurrence_a
    real(r64) :: recurrence_b
    real(r64) :: degree_gradient(3)
    real(r64) :: radial_projection
    real(r64) :: potential_correction
    real(r64) :: acceleration_correction(3)
    real(r64) :: term_acceleration(3)
    real(r64) :: term_potential
    real(r64) :: acceleration_scale
    real(r64) :: angular_scalar
    integer :: degree
    integer :: order
    integer :: component
    logical :: use_recurrence_cache

    potential_m2_per_s2 = 0.0_r64
    acceleration_itrs_m_per_s2 = 0.0_r64
    valid = .false.
    use_recurrence_cache = present(recurrence_a_values) .and. &
        present(recurrence_b_values) .and. present(diagonal_factor_values) .and. &
        present(first_subdiagonal_factor_values)
    if (.not. position_has_representable_radius(position_itrs_m)) return
    position_scale = maxval(abs(position_itrs_m))
    radius_scaled = norm2(position_itrs_m / position_scale)
    radius_m = position_scale * radius_scaled
    if (.not. ieee_is_finite(radius_m) .or. radius_m <= 0.0_r64) return
    if (radius_m < reference_radius_m) return
    p = position_itrs_m / radius_m
    radial_ratio = reference_radius_m / radius_m
    if (.not. all(ieee_is_finite(p)) .or. &
        .not. ieee_is_finite(radial_ratio)) return

    h = 0.0_r64
    h_correction = 0.0_r64
    gradient_u = 0.0_r64
    gradient_u_correction = 0.0_r64
    gradient_v = 0.0_r64
    gradient_v_correction = 0.0_r64
    gradient_t = 0.0_r64
    gradient_t_correction = 0.0_r64
    diagonal = 0.0_r64
    diagonal(1, 1) = 1.0_r64
    do order = 0, maximum_order
      if (order > 0) then
        previous_diagonal = diagonal
        if (use_recurrence_cache) then
          diagonal_factor = diagonal_factor_values(order)
        else if (order == 1) then
          diagonal_factor = sqrt(3.0_r64)
        else
          diagonal_factor = sqrt( &
              real(2 * order + 1, r64) / real(2 * order, r64))
        end if
        do component = 1, 4
          diagonal(1, component) = diagonal_factor * &
              (p(1) * previous_diagonal(1, component) - &
               p(2) * previous_diagonal(2, component))
          diagonal(2, component) = diagonal_factor * &
              (p(2) * previous_diagonal(1, component) + &
               p(1) * previous_diagonal(2, component))
        end do
        diagonal(1, 2) = diagonal(1, 2) + &
                         diagonal_factor * previous_diagonal(1, 1)
        diagonal(2, 2) = diagonal(2, 2) + &
                         diagonal_factor * previous_diagonal(2, 1)
        diagonal(1, 3) = diagonal(1, 3) - &
                         diagonal_factor * previous_diagonal(2, 1)
        diagonal(2, 3) = diagonal(2, 3) + &
                         diagonal_factor * previous_diagonal(1, 1)
      end if
      call add_harmonic_term_acceleration(order, order, diagonal, cbar, sbar, &
          h, h_correction, gradient_u, gradient_u_correction, gradient_v, &
          gradient_v_correction, gradient_t, gradient_t_correction)

      if (order >= maximum_degree) cycle
      n_minus_two = diagonal
      if (use_recurrence_cache) then
        diagonal_factor = first_subdiagonal_factor_values(order)
      else
        diagonal_factor = sqrt(real(2 * order + 3, r64))
      end if
      n_minus_one = diagonal_factor * p(3) * diagonal
      n_minus_one(:, 4) = diagonal_factor * &
          (diagonal(:, 1) + p(3) * diagonal(:, 4))
      call add_harmonic_term_acceleration(order + 1, order, n_minus_one, &
          cbar, sbar, h, h_correction, gradient_u, gradient_u_correction, &
          gradient_v, gradient_v_correction, gradient_t, &
          gradient_t_correction)

      do degree = order + 2, maximum_degree
        if (use_recurrence_cache) then
          recurrence_a = recurrence_a_values(packed_index(degree, order))
          recurrence_b = recurrence_b_values(packed_index(degree, order))
        else
          recurrence_a = sqrt( &
              real(2 * degree - 1, r64) * real(2 * degree + 1, r64) / &
              (real(degree - order, r64) * real(degree + order, r64)))
          recurrence_b = sqrt( &
              real(2 * degree + 1, r64) * &
              real(degree - 1 - order, r64) * &
              real(degree - 1 + order, r64) / &
              (real(2 * degree - 3, r64) * &
               real(degree - order, r64) * real(degree + order, r64)))
        end if
        current = recurrence_a * p(3) * n_minus_one - &
                  recurrence_b * n_minus_two
        current(:, 4) = recurrence_a * &
            (n_minus_one(:, 1) + p(3) * n_minus_one(:, 4)) - &
            recurrence_b * n_minus_two(:, 4)
        call add_harmonic_term_acceleration(degree, order, current, cbar, &
            sbar, h, h_correction, gradient_u, gradient_u_correction, &
            gradient_v, gradient_v_correction, gradient_t, &
            gradient_t_correction)
        n_minus_two = n_minus_one
        n_minus_one = current
      end do
    end do

    radial_power = 1.0_r64
    potential_correction = 0.0_r64
    acceleration_correction = 0.0_r64
    do degree = 0, maximum_degree
      if (radial_power == 0.0_r64) exit
      if (degree >= first_degree) then
        degree_gradient = [gradient_u(degree), gradient_v(degree), &
                           gradient_t(degree)]
        radial_projection = dot_product(p, degree_gradient)
        term_potential = gm_m3_per_s2 / radius_m * radial_power * h(degree)
        acceleration_scale = gm_m3_per_s2 / (radius_m * radius_m) * &
            radial_power
        if (acceleration_scale == 0.0_r64) exit
        angular_scalar = radial_projection + &
            real(degree + 1, r64) * h(degree)
        term_acceleration = acceleration_scale * &
            (degree_gradient - p * angular_scalar)
        if (.not. ieee_is_finite(term_potential) .or. &
            .not. all(ieee_is_finite(term_acceleration))) return
        call compensated_add(potential_m2_per_s2, potential_correction, &
                             term_potential)
        do component = 1, 3
          call compensated_add(acceleration_itrs_m_per_s2(component), &
              acceleration_correction(component), term_acceleration(component))
        end do
      end if
      if (degree < maximum_degree) then
        radial_power = radial_power * radial_ratio
        if (.not. ieee_is_finite(radial_power)) return
      end if
    end do
    valid = ieee_is_finite(potential_m2_per_s2) .and. &
            all(ieee_is_finite(acceleration_itrs_m_per_s2))
  end subroutine evaluate_materialized_acceleration_only

  pure subroutine add_harmonic_term_acceleration(degree, order, solid, cbar, &
      sbar, h, h_correction, gradient_u, gradient_u_correction, gradient_v, &
      gradient_v_correction, gradient_t, gradient_t_correction)
    integer, intent(in) :: degree, order
    real(r64), intent(in) :: solid(2, 4), cbar(:), sbar(:)
    real(r64), intent(inout) :: h(0:), h_correction(0:), gradient_u(0:), gradient_u_correction(0:)
    real(r64), intent(inout) :: gradient_v(0:), gradient_v_correction(0:), gradient_t(0:), gradient_t_correction(0:)
    real(r64) :: term(4)
    integer :: packed

    packed = packed_index(degree, order)
    term = cbar(packed) * solid(1, :) + sbar(packed) * solid(2, :)
    call compensated_add(h(degree), h_correction(degree), term(1))
    call compensated_add(gradient_u(degree), gradient_u_correction(degree), term(2))
    call compensated_add(gradient_v(degree), gradient_v_correction(degree), term(3))
    call compensated_add(gradient_t(degree), gradient_t_correction(degree), term(4))
  end subroutine add_harmonic_term_acceleration

  pure subroutine add_harmonic_term(degree, order, solid, cbar, sbar, h, &
      h_correction, gradient_u, gradient_u_correction, gradient_v, &
      gradient_v_correction, gradient_t, gradient_t_correction, &
      hessian_uu, hessian_uu_correction, hessian_uv, &
      hessian_uv_correction, hessian_ut, hessian_ut_correction, &
      hessian_vv, hessian_vv_correction, hessian_vt, &
      hessian_vt_correction, hessian_tt, hessian_tt_correction, &
      component_count)
    integer, intent(in) :: degree, order, component_count
    real(r64), intent(in) :: solid(2, 10), cbar(:), sbar(:)
    real(r64), intent(inout) :: h(0:), h_correction(0:), gradient_u(0:), gradient_u_correction(0:)
    real(r64), intent(inout) :: gradient_v(0:), gradient_v_correction(0:), gradient_t(0:), gradient_t_correction(0:)
    real(r64), intent(inout) :: hessian_uu(0:), hessian_uu_correction(0:), hessian_uv(0:), hessian_uv_correction(0:)
    real(r64), intent(inout) :: hessian_ut(0:), hessian_ut_correction(0:), hessian_vv(0:), hessian_vv_correction(0:)
    real(r64), intent(inout) :: hessian_vt(0:), hessian_vt_correction(0:), hessian_tt(0:), hessian_tt_correction(0:)
    real(r64) :: term(10)
    integer :: packed

    packed = packed_index(degree, order)
    term(1:component_count) = cbar(packed) * solid(1, 1:component_count) + &
        sbar(packed) * solid(2, 1:component_count)
    call compensated_add(h(degree), h_correction(degree), term(1))
    call compensated_add(gradient_u(degree), gradient_u_correction(degree), term(2))
    call compensated_add(gradient_v(degree), gradient_v_correction(degree), term(3))
    call compensated_add(gradient_t(degree), gradient_t_correction(degree), term(4))
    if (component_count == 10) then
      call compensated_add(hessian_uu(degree), hessian_uu_correction(degree), term(5))
      call compensated_add(hessian_uv(degree), hessian_uv_correction(degree), term(6))
      call compensated_add(hessian_ut(degree), hessian_ut_correction(degree), term(7))
      call compensated_add(hessian_vv(degree), hessian_vv_correction(degree), term(8))
      call compensated_add(hessian_vt(degree), hessian_vt_correction(degree), term(9))
      call compensated_add(hessian_tt(degree), hessian_tt_correction(degree), term(10))
    end if
  end subroutine add_harmonic_term

  pure subroutine compensated_add(sum_value, correction, term)
    real(r64), intent(inout) :: sum_value
    real(r64), intent(inout) :: correction
    real(r64), intent(in) :: term
    real(r64) :: adjusted
    real(r64) :: temporary

    adjusted = term - correction
    temporary = sum_value + adjusted
    correction = (temporary - sum_value) - adjusted
    sum_value = temporary
  end subroutine compensated_add

  pure subroutine compensated_add_matrix(sum_value, correction, term)
    real(r64), intent(inout) :: sum_value(3, 3)
    real(r64), intent(inout) :: correction(3, 3)
    real(r64), intent(in) :: term(3, 3)
    integer :: row
    integer :: column

    do column = 1, 3
      do row = 1, 3
        call compensated_add(sum_value(row, column), correction(row, column), &
                             term(row, column))
      end do
    end do
  end subroutine compensated_add_matrix

  pure function outer_product_3(left, right) result(product)
    real(r64), intent(in) :: left(3)
    real(r64), intent(in) :: right(3)
    real(r64) :: product(3, 3)
    integer :: row
    integer :: column

    do column = 1, 3
      do row = 1, 3
        product(row, column) = left(row) * right(column)
      end do
    end do
  end function outer_product_3

  pure logical function position_has_representable_radius(position_itrs_m)
    real(r64), intent(in) :: position_itrs_m(3)
    real(r64) :: scale
    real(r64) :: scaled_radius
    real(r64) :: radius_m

    position_has_representable_radius = .false.
    if (.not. all(ieee_is_finite(position_itrs_m))) return
    scale = maxval(abs(position_itrs_m))
    if (scale <= 0.0_r64) return
    scaled_radius = norm2(position_itrs_m / scale)
    radius_m = scale * scaled_radius
    position_has_representable_radius = ieee_is_finite(radius_m) .and. radius_m > 0.0_r64
  end function position_has_representable_radius

  pure integer function packed_index(degree, order)
    integer, intent(in) :: degree
    integer, intent(in) :: order

    packed_index = degree * (degree + 1) / 2 + order + 1
  end function packed_index

  pure integer function packed_count(maximum_degree)
    integer, intent(in) :: maximum_degree

    if (maximum_degree < 0) then
      packed_count = 0
    else
      packed_count = (maximum_degree + 1) * (maximum_degree + 2) / 2
    end if
  end function packed_count

  subroutine fail_single(result, message, code)
    type(gravity_evaluation_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message
    integer, intent(in), optional :: code

    result%status%code = status_invalid_argument
    if (present(code)) result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_single

end module apsis_gravity_evaluation
