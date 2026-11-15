"
Replacements for important math functions which aren't normally bit-identical on every machine.
The contents of this file allow MarkovJunior.jl to be deterministic across every machine,
  though not necessarily across every Julia version when it comes to random stuff.

*(maintained mostly by Claude because I didn't want to rewrite a math standard library myself)*

Julia's own `exp`, `log`, `^`, `sin` etc. use `muladd`, which is fused into a single instruction
  only when the CPU (and the compile target) supports FMA, so their last bits vary between machines.
That's enough to change a whole procedural-generation run, so the engine uses these instead.

They aren't correctly rounded (they're accurate to a few ulps for reasonable inputs);
  what matters is that they're *reproducible*.
They are built only from operations that IEEE 754 defines exactly:
  `+ - * /`, `sqrt`, comparisons, and exact exponent manipulation (`ldexp`, `frexp`, `round`).
Julia never fuses or reorders those on its own (Base's `TwicePrecision` ranges depend on it),
  and `check_determinism()` verifies that while precompiling and on every load.

Rules for editing this file:
* No `muladd`, `fma`, `evalpoly`, `@fastmath`, `@simd`, or Base's transcendental functions.
* Polynomials are written out with Horner's rule, in a fixed order.
* Changing any formula changes results; update the bits in `SELF_CHECK_CASES` deliberately when you do.
"
module DeterministicMath

export det_exp, det_exp2, det_log, det_log2, det_log10, det_pow,
       det_sin, det_cos, det_tan, det_sind, det_cosd, det_tand, det_sin_turns, det_cos_turns,
       sequential_sum, sequential_prod, sequential_mean, sequential_std


###############
#  Constants

const LN2 = 0.6931471805599453
# `ln(2)` split so that `n * LN2_HI` is exact for any exponent `n` we'll see (from fdlibm).
const LN2_HI = 6.93147180369123816490e-01
const LN2_LO = 1.90821492927058770002e-10
const INV_LN2 = 1.4426950408889634
const INV_LN10 = 0.4342944819032518
const SQRT_HALF = 0.7071067811865476

# Taylor series of `e^r`: 1/k! for k = 0 to 13, enough for |r| <= ln(2)/2.
const EXP_COEFFS = ntuple(k -> 1.0 / Float64(factorial(k - 1)), 14)
# Series of `atanh(s) / s`: 1/(2k+1) for k = 0 to 11, enough for |s| <= 0.1716.
const LOG_COEFFS = ntuple(k -> 1.0 / Float64(2k - 1), 12)

const PI = 3.141592653589793
const TWO_OVER_PI = 0.6366197723675814
const RADIANS_PER_DEGREE = PI / 180.0
const RADIANS_PER_TURN = 2.0 * PI
# `pi/2` split into three parts of 33 bits each (from fdlibm),
#   so `n * PIO2_1` etc are exact for any `|n| < 2^20` (`|x|` up to about 1.6 million).
const PIO2_1 = 1.57079632673412561417e+00
const PIO2_2 = 6.07710050630396597660e-11
const PIO2_3 = 2.02226624871116645580e-21
# Taylor series of `(sin(r) - r) / r^3` and `(cos(r) - 1) / r^2`, in powers of `r^2`:
#   (-1)^k / (2k+1)! and (-1)^k / (2k)! for k = 1 to 10, enough for |r| a little past pi/4.
const SIN_COEFFS = ntuple(k -> (isodd(k) ? -1.0 : 1.0) / Float64(factorial(2k + 1)), 9)
const COS_COEFFS = ntuple(k -> (isodd(k) ? -1.0 : 1.0) / Float64(factorial(2k)), 10)


##############
#  Helpers

"`e^r` for small `r` (|r| <= ln(2)/2), by Horner's rule"
function exp_core(r::Float64)::Float64
    polynomial = EXP_COEFFS[14]
    for k in 13:-1:1
        polynomial = (polynomial * r) + EXP_COEFFS[k]
    end
    return polynomial
end

"
Splits a positive finite `x` into `(mantissa, power_of_two)` with `x == mantissa * 2^power_of_two`
  and `mantissa` in `[sqrt(1/2), sqrt(2))`, then returns `(ln(mantissa), power_of_two)`.
"
function log_core(x::Float64)::Tuple{Float64, Float64}
    (mantissa, power_of_two) = frexp(x) # Mantissa in [0.5, 1)
    if mantissa < SQRT_HALF
        mantissa *= 2.0 # Exact
        power_of_two -= 1
    end

    # Note that ln(m) = 2 * atanh(s), where s = (m - 1) / (m + 1).
    atanh_arg = (mantissa - 1.0) / (mantissa + 1.0)
    atanh_arg_squared = atanh_arg * atanh_arg
    polynomial = LOG_COEFFS[12]
    for k in 11:-1:1
        polynomial = (polynomial * atanh_arg_squared) + LOG_COEFFS[k]
    end
    return ((2.0 * atanh_arg) * polynomial, Float64(power_of_two))
end

"Raises `x` to a non-negative integer power by repeated squaring, always in the same order"
function pow_by_squaring(x::Float64, power::Int)::Float64
    result = 1.0
    squared_base = x
    remaining_power = power
    while remaining_power > 0
        if isodd(remaining_power)
            result *= squared_base
        end
        remaining_power >>= 1
        if remaining_power > 0
            squared_base *= squared_base
        end
    end
    return result
end

"`sin(r)` for small `r` (|r| <= about pi/4)"
function sin_core(r::Float64)::Float64
    r_squared = r * r
    polynomial = SIN_COEFFS[9]
    for k in 8:-1:1
        polynomial = (polynomial * r_squared) + SIN_COEFFS[k]
    end
    return r + ((r * r_squared) * polynomial)
end
"`cos(r)` for small `r` (|r| <= about pi/4)"
function cos_core(r::Float64)::Float64
    r_squared = r * r
    polynomial = COS_COEFFS[10]
    for k in 9:-1:1
        polynomial = (polynomial * r_squared) + COS_COEFFS[k]
    end
    return 1.0 + (r_squared * polynomial)
end

"
Splits a finite `x` into `(remainder, quadrant)` with `x == remainder + n * pi/2`,
  `|remainder| <= about pi/4`, and `quadrant == n mod 4`.
The remainder is accurate to a few ulps while `|x|` is below about 1.6 million;
  past that it gets less accurate, but it's still reproducible.
"
function reduce_pio2(x::Float64)::Tuple{Float64, Int}
    n_quarter_turns = round(x * TWO_OVER_PI)
    remainder = ((x - (n_quarter_turns * PIO2_1)) - (n_quarter_turns * PIO2_2)) - (n_quarter_turns * PIO2_3)
    return (remainder, quadrant_of(n_quarter_turns))
end
"`n mod 4` for an integer-valued float, which is exact as `rem` is"
function quadrant_of(n_quarter_turns::Float64)::Int
    quadrant = rem(n_quarter_turns, 4.0)
    return Int((quadrant < 0.0) ? (quadrant + 4.0) : quadrant)
end

"`sin(r + quadrant * pi/2)`, given `sin(r)` and `cos(r)`"
function sin_of_quadrant(sin_r::Float64, cos_r::Float64, quadrant::Int)::Float64
    if quadrant == 0
        return sin_r
    elseif quadrant == 1
        return cos_r
    elseif quadrant == 2
        return -sin_r
    else
        return -cos_r
    end
end
"`cos(r + quadrant * pi/2)`, given `sin(r)` and `cos(r)`"
function cos_of_quadrant(sin_r::Float64, cos_r::Float64, quadrant::Int)::Float64
    if quadrant == 0
        return cos_r
    elseif quadrant == 1
        return -sin_r
    elseif quadrant == 2
        return -cos_r
    else
        return sin_r
    end
end

"
Splits a finite angle `x`, in units where a quarter turn is `quarter` (90 for degrees, 0.25 for turns),
  into `(remainder_radians, quadrant)` where `x == (n * quarter) + remainder`, `quadrant == n mod 4`,
  and the remainder (about pi/4 or less) is converted to radians.
Everything but that final conversion is exact, so multiples of a quarter turn give exact results.
"
function reduce_quarters(x::Float64, quarter::Float64, radians_per_unit::Float64)::Tuple{Float64, Int}
    within_one_turn = rem(x, 4.0 * quarter) # Exact
    n_quarter_turns = round(within_one_turn / quarter)
    # Exact, as `n * quarter` is, and it's close to `within_one_turn`.
    remainder = within_one_turn - (n_quarter_turns * quarter)
    return (remainder * radians_per_unit, quadrant_of(n_quarter_turns))
end

"`sin` of an angle in the given units (see `reduce_quarters()`)"
function sin_of_units(x::Float64, quarter::Float64, radians_per_unit::Float64, name)::Float64
    check_finite_angle(x, name)
    if isnan(x)
        return x
    end

    (remainder, quadrant) = reduce_quarters(x, quarter, radians_per_unit)
    result = sin_of_quadrant(sin_core(remainder), cos_core(remainder), quadrant)
    return (result == 0.0) ? copysign(0.0, x) : result
end
"`cos` of an angle in the given units (see `reduce_quarters()`)"
function cos_of_units(x::Float64, quarter::Float64, radians_per_unit::Float64, name)::Float64
    check_finite_angle(x, name)
    if isnan(x)
        return x
    end

    (remainder, quadrant) = reduce_quarters(x, quarter, radians_per_unit)
    result = cos_of_quadrant(sin_core(remainder), cos_core(remainder), quadrant)
    return (result == 0.0) ? 0.0 : result
end

function check_finite_angle(x::Float64, name)
    if isinf(x)
        throw(DomainError(x, "$name(x) is only defined for finite x"))
    end
    return nothing
end

is_integer_float(y::Float64) = isfinite(y) && (y == round(y))
is_odd_integer_float(y::Float64) = is_integer_float(y) && (abs(y) < 2.0^53) && isodd(Int64(y))


###############
#  Functions

"`e^x`, reproducible on every machine"
function det_exp(x::Float64)::Float64
    if isnan(x)
        return x
    elseif x > 709.782712893384
        return Inf
    elseif x < -745.1332191019412
        return 0.0
    end
    # Note that e^x == 2^n * e^r, where x == n*ln(2) + r.
    n = round(x * INV_LN2)
    remainder = (x - (n * LN2_HI)) - (n * LN2_LO)
    return ldexp(exp_core(remainder), Int(n))
end

"`2^x`, reproducible on every machine"
function det_exp2(x::Float64)::Float64
    if isnan(x)
        return x
    elseif x >= 1024.0
        return Inf
    elseif x < -1075.0
        return 0.0
    end
    whole_part = round(x)
    fractional_part = x - whole_part # Exact
    return ldexp(exp_core(fractional_part * LN2), Int(whole_part))
end

"Natural logarithm, reproducible on every machine. Throws a `DomainError` for negative inputs, like Base"
function det_log(x::Float64)::Float64
    if isnan(x) || (x == Inf)
        return x
    elseif x < 0.0
        throw(DomainError(x, "log was called with a negative argument"))
    elseif x == 0.0
        return -Inf
    end
    (ln_mantissa, power_of_two) = log_core(x)
    return (power_of_two * LN2_HI) + (ln_mantissa + (power_of_two * LN2_LO))
end

"Base-2 logarithm, reproducible on every machine. Throws a `DomainError` for negative inputs, like Base"
function det_log2(x::Float64)::Float64
    if isnan(x) || (x == Inf)
        return x
    elseif x < 0.0
        throw(DomainError(x, "log2 was called with a negative argument"))
    elseif x == 0.0
        return -Inf
    end
    (ln_mantissa, power_of_two) = log_core(x)
    return power_of_two + (ln_mantissa * INV_LN2)
end

"Base-10 logarithm, reproducible on every machine. Throws a `DomainError` for negative inputs, like Base"
det_log10(x::Float64)::Float64 = det_log(x) * INV_LN10

"
`x^y`, reproducible on every machine, following Base's special cases.
Integer powers up to 1024 use repeated squaring (in a fixed order); others use `2^(y * log2(x))`.
Throws a `DomainError` for a negative `x` with a non-integer `y`, like Base.
"
function det_pow(x::Float64, y::Float64)::Float64
    if (y == 0.0) || (x == 1.0)
        return 1.0
    elseif isnan(x) || isnan(y)
        return NaN
    elseif is_integer_float(y) && (abs(y) <= 1024.0)
        power = Int(y)
        return (power >= 0) ?
                   pow_by_squaring(x, power) :
                   (1.0 / pow_by_squaring(x, -power))
    elseif x < 0.0
        if !is_integer_float(y)
            throw(DomainError(x, "Exponentiation yielding a complex result requires a complex argument"))
        end
        magnitude = det_exp2(y * det_log2(-x))
        return is_odd_integer_float(y) ? -magnitude : magnitude
    elseif x == 0.0
        return (y > 0.0) ? 0.0 : Inf
    else
        return det_exp2(y * det_log2(x))
    end
end

"Sine, reproducible on every machine. Throws a `DomainError` for infinite inputs, like Base"
function det_sin(x::Float64)::Float64
    check_finite_angle(x, "sin")
    if isnan(x) || (x == 0.0)
        return x
    end
    (remainder, quadrant) = reduce_pio2(x)
    return sin_of_quadrant(sin_core(remainder), cos_core(remainder), quadrant)
end
"Cosine, reproducible on every machine. Throws a `DomainError` for infinite inputs, like Base"
function det_cos(x::Float64)::Float64
    check_finite_angle(x, "cos")
    if isnan(x)
        return x
    end
    (remainder, quadrant) = reduce_pio2(x)
    return cos_of_quadrant(sin_core(remainder), cos_core(remainder), quadrant)
end
"Tangent, reproducible on every machine. Throws a `DomainError` for infinite inputs, like Base"
function det_tan(x::Float64)::Float64
    check_finite_angle(x, "tan")
    if isnan(x) || (x == 0.0)
        return x
    end
    (remainder, quadrant) = reduce_pio2(x)
    (sin_r, cos_r) = (sin_core(remainder), cos_core(remainder))
    return isodd(quadrant) ? (-cos_r / sin_r) : (sin_r / cos_r)
end

"
Sine of an angle in degrees, reproducible on every machine.
It's exact at multiples of 90 degrees, and accurate for any finite angle.
Throws a `DomainError` for infinite inputs, like Base's `sind`.
"
det_sind(x::Float64)::Float64 = sin_of_units(x, 90.0, RADIANS_PER_DEGREE, "sind")
"
Cosine of an angle in degrees, reproducible on every machine.
It's exact at multiples of 90 degrees, and accurate for any finite angle.
Throws a `DomainError` for infinite inputs, like Base's `cosd`.
"
det_cosd(x::Float64)::Float64 = cos_of_units(x, 90.0, RADIANS_PER_DEGREE, "cosd")
"
Tangent of an angle in degrees, reproducible on every machine.
It's exact at multiples of 90 degrees (infinite at odd ones), and accurate for any finite angle.
Throws a `DomainError` for infinite inputs, like Base's `tand`.
"
function det_tand(x::Float64)::Float64
    check_finite_angle(x, "tand")
    if isnan(x)
        return x
    end
    (remainder, quadrant) = reduce_quarters(x, 90.0, RADIANS_PER_DEGREE)
    (sin_r, cos_r) = (sin_core(remainder), cos_core(remainder))
    if !isodd(quadrant)
        return sin_r / cos_r
    elseif !iszero(sin_r)
        return -cos_r / sin_r
    elseif quadrant == 1
        return Inf
    else
        return -Inf
    end
end

"
`sin(2pi * t)`: the sine of `t` full turns, so it has a period of 1. Reproducible on every machine.
It's exact at multiples of a quarter turn, and accurate for any finite `t`.
Throws a `DomainError` for infinite inputs.
"
det_sin_turns(t::Float64)::Float64 = sin_of_units(t, 0.25, RADIANS_PER_TURN, "sinT")
"
`cos(2pi * t)`: the cosine of `t` full turns, so it has a period of 1. Reproducible on every machine.
It's exact at multiples of a quarter turn, and accurate for any finite `t`.
Throws a `DomainError` for infinite inputs.
"
det_cos_turns(t::Float64)::Float64 = cos_of_units(t, 0.25, RADIANS_PER_TURN, "cosT")

# Other number types go through Float64, which is exact for every Float32 and for Ints up to 2^53;
#   rounding the result back to Float32 is exact-rounded too.
for f in (:det_exp, :det_exp2, :det_log, :det_log2, :det_log10,
          :det_sin, :det_cos, :det_tan, :det_sind, :det_cosd, :det_tand, :det_sin_turns, :det_cos_turns)
    @eval $f(x::Real)::Float64 = $f(convert(Float64, x))
    @eval $f(x::Float32)::Float32 = Float32($f(convert(Float64, x)))
end
det_pow(x::Real, y::Real)::Float64 = det_pow(convert(Float64, x), convert(Float64, y))
det_pow(x::Float32, y::Float32)::Float32 = Float32(det_pow(convert(Float64, x), convert(Float64, y)))
"Integer powers are exact (or overflow) in Base's own implementation"
det_pow(x::Integer, y::Integer) = x ^ y


################
#  Reductions

# Base's `sum` and Statistics' `mean`/`std` may add in a different order depending on the CPU's vector width,
#   which changes the last bits of a float result; these always go from left to right.
sequential_sum(a) = foldl(+, a)
sequential_prod(a) = foldl(*, a)
sequential_mean(a) = sequential_sum(a) / length(a)
"The corrected (n-1) standard deviation, like Statistics' `std`"
function sequential_std(a)
    mean = sequential_mean(a)
    squared_error_sum = foldl(a; init=zero(mean)) do total, value
        deviation = value - mean
        return total + (deviation * deviation)
    end
    return sqrt(squared_error_sum / (length(a) - 1))
end


################
#  Self-check

# `@noinline` and inputs read from a mutable array, so nothing here is constant-folded:
#   the checks have to run the machine code that's actually used.
@noinline multiply_add(a::Float64, b::Float64, c::Float64) = (a * b) + c
@noinline add_then_subtract(a::Float64, b::Float64) = (a + b) - a

"The inputs for checking that plain arithmetic isn't fused or reordered"
const SELF_CHECK_ARITHMETIC_INPUTS = Float64[ 1.0 + 2.0^-30, 1.0e16 ]
"
Each function's inputs, and the exact bits of its result as recorded from this implementation.
If any differ, this machine (or Julia version) would generate different results from everyone else.
"
const SELF_CHECK_CASES = Tuple{Any, Vector{Float64}, UInt64}[
    (det_exp, [ 1.0 ], 0x4005bf0a8b14576a),
    (det_exp, [ -3.7 ], 0x3f99511fc6871044),
    (det_exp2, [ 0.3 ], 0x3ff3b2c47bff8329),
    (det_exp2, [ -10.25 ], 0x3f4ae89f995ad3ae),
    (det_log, [ 10.0 ], 0x40026bb1bbb55516),
    (det_log, [ 0.001 ], 0xc01ba18a998fffa0),
    (det_log2, [ 3.0 ], 0x3ff95c01a39fbd69),
    (det_log10, [ 7.5 ], 0x3fec00807a8870ff),
    (det_pow, [ 0.37, 2.5 ], 0x3fb551616d6a40d4),
    (det_pow, [ 2.0, 0.5 ], 0x3ff6a09e667f3bcc),
    (det_pow, [ 10.0, -3.3 ], 0x3f406c4363887514),
    (det_pow, [ 0.123, 3.0 ], 0x3f5e7d0aba0fa836),
    (det_pow, [ -2.0, 5.0 ], 0xc040000000000000),
    (det_sin, [ 0.5 ], 0x3fdeaee8744b05f0),
    (det_cos, [ 2.0 ], 0xbfdaa22657537205),
    (det_tan, [ -1.2 ], 0xc00493c43acb164c),
    (det_sin, [ 1000.3 ], 0x3fee98b851de55be),
    (det_cos, [ 123456.789 ], 0x3faa74d27c41b22a),
    (det_sind, [ 30.0 ], 0x3fdfffffffffffff),
    (det_cosd, [ -1234.5 ], 0xbfece1fa88c445bb),
    (det_tand, [ 89.0 ], 0x404ca51d76749a71),
    (det_sin_turns, [ 0.3 ], 0x3fee6f0e13445500),
    (det_cos_turns, [ -2.71 ], 0xbfcfd511fa1c079e)
]

"
Throws an error if this machine's floating-point math isn't reproducible:
  if Julia fused or reordered plain arithmetic, or any function here gives different bits than recorded.
"
function check_determinism()
    # Check the arithmetic itself.
    (x, big) = SELF_CHECK_ARITHMETIC_INPUTS
    if multiply_add(x, x, -1.0) != 2.0^-29
        error("DeterministicMath: `a * b + c` was fused into a single operation, ",
              "so results won't be reproducible across machines")
    end
    if add_then_subtract(big, 1.0) != 0.0
        error("DeterministicMath: `(a + b) - a` was reordered, ",
              "so results won't be reproducible across machines")
    end

    # Check each function.
    for (f, inputs, expected_bits) in SELF_CHECK_CASES
        actual_bits = reinterpret(UInt64, f(inputs...)::Float64)
        if actual_bits != expected_bits
            error("DeterministicMath: `", f, "(", join(inputs, ", "), ")`",
                  " gave bits ", repr(actual_bits), " instead of ", repr(expected_bits),
                  ", so results won't be reproducible across machines")
        end
    end

    return nothing
end

# Check while precompiling, and again on the machine that loads the code.
check_determinism()
__init__() = check_determinism()

end # module
