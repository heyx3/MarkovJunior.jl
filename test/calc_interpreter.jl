# Tests for `CalcInterpreter`, the calculator language.

const CI = MJ.CalcInterpreter

(() -> begin

ENV_GRID = CI.CalcEnvironment(inputs = (:area, :scale), arrays = (:grid_size, ),
                              constants = (k = 3, ))

"Gets a calculation's result, or `:error` if it raised a `CalcError` (`on_error` isn't used, to test the raw behavior)"
function calc_result(to_do)
    try
        return to_do()
    catch e
        if e isa CI.CalcError
            return :error
        else
            rethrow()
        end
    end
end
"
Checks that the precompiled version of a calculation gives the same result (or error),
  and leaves the RNG in the same state, as the interpreter did.
`rng_before` is a copy of the RNG from before the interpreter ran, and `rng_after` is the one it used.
"
function check_precompiled(program, interpreted_result, rng_before, rng_after; inputs...)
    rng_precompiled = copy(rng_before)
    precompiled_result = calc_result(() -> CI.calc_evaluate(CI.calc_precompile(program), rng_precompiled,
                                                            values(inputs)))
    @bp_check(precompiled_result === interpreted_result,
              "`", program, "`: precompiled gave ", precompiled_result, " (", typeof(precompiled_result), "), ",
              "interpreter gave ", interpreted_result, " (", typeof(interpreted_result), ")")
    if interpreted_result !== :error
        @bp_check(rand(copy(rng_precompiled), UInt64) == rand(copy(rng_after), UInt64),
                  "`", program, "`: precompiled version used the RNG differently")
    end
end

"
Compiles and evaluates the given expression,
  checking that its precompiled version behaves identically
"
function calc(expr, env = CI.CalcEnvironment(); rng = PRNG(0x1234), inputs...)
    program = CI.calc_compile(expr, env)
    rng_before = copy(rng)
    result = calc_result(() -> CI.calc_evaluate(program, rng, values(inputs)))
    check_precompiled(program, result, rng_before, rng; inputs...)
    if result === :error
        CI.calc_evaluate(program, copy(rng_before), values(inputs)) # Re-throw the error
    end
    return result
end
"Checks the value and its exact type (allowing for float error)"
function check_calc(expr, env::CI.CalcEnvironment, expected; kw...)
    actual = calc(expr, env; kw...)
    @bp_check((actual === expected) || (actual isa Float64 && expected isa Float64 && isapprox(actual, expected)),
              "`", expr, "` gave ", actual, " (", typeof(actual), "), expected ", expected, " (", typeof(expected), ")")
end
check_calc(expr, expected; kw...) = check_calc(expr, CI.CalcEnvironment(), expected; kw...)
"
Checks that compiling or evaluating fails with a `CalcError` (but not its message, which may change),
  for both the interpreter and the precompiled version
"
function check_calc_fails(expr, env = CI.CalcEnvironment(); inputs...)
    program = try
        CI.calc_compile(expr, env)
    catch e
        @bp_check(e isa CI.CalcError, "Expected a CalcError from `", expr, "`, got: ", sprint(showerror, e))
        return nothing
    end
    rng = PRNG(0x1234)
    rng_before = copy(rng)
    result = calc_result(() -> CI.calc_evaluate(program, rng, values(inputs)))
    @bp_check(result === :error, "Should have failed: `", expr, "`")
    check_precompiled(program, result, rng_before, rng; inputs...)
end


# Literals and arithmetic, following Julia's types.
check_calc(:(1 + 2 * 3), 7)
check_calc(:(7 / 2), 3.5)
check_calc(:(7 ÷ 2), 3)
check_calc(:(sin(90)), 1.0) # Degrees
check_calc(:(cos(0)), 1.0)
check_calc(:(sinT(0.25) + cosT(0.5)), 0.0) # Full turns
# Bitwise operators, on Ints or Bools.
check_calc(:(6 & 3), 2)
check_calc(:(6 | 3), 7)
check_calc(:(1 | 2 | 4), 7)
check_calc(:(xor(6, 3)), 5)
check_calc(:(6 ⊻ 3), 5)
check_calc(:(~0), -1)
check_calc(:(1 << 4), 16)
check_calc(:(-16 >> 2), -4)
check_calc(:(-16 >>> 60), 15)
check_calc(:((5 & 4) == 4), true) # `&` binds tighter than comparisons
check_calc(:(true & false), false)
check_calc(:(true | false), true)
check_calc(:(~true), false)
check_calc_fails(:(1.5 & 1))
check_calc(:(7 % 3), 1)
check_calc(:(mod(-1, 3)), 2)
# `mod1` wraps into 1 to n, for 1-based coordinates.
for (input, expected) in ((-1, 3), (0, 4), (1, 1), (4, 4), (5, 1))
    check_calc(:(mod1(area, 4)), ENV_GRID, expected; area = input, scale = 0.5)
end
check_calc(:(mod1(-0.5, 4)), 3.5)
check_calc_fails(:(mod1(area, 0)), ENV_GRID; area = 3, scale = 0.5)
check_calc(:(2^10), 1024)
check_calc(:(2.0^-1), 0.5)
check_calc(:(-(1 + 2)), -3)
check_calc(:(2.5f0 * 2), 5.0)
check_calc(:(true + true), 2)
check_calc(5, 5)
check_calc(false, false)

# Constants, including user ones which replace built-ins.
check_calc(:(2pi), 2 * Float64(pi))
check_calc(:(π / 2), Float64(pi) / 2)
check_calc(:(k * 2), ENV_GRID, 6)
check_calc(:(pi), CI.CalcEnvironment(constants = Dict(:pi => 3)), 3)
check_calc(:(-Inf < 0), true)

# Character literals, if the environment gives them values.
ENV_CHARS = CI.CalcEnvironment(inputs = (:cell, ), chars = Dict('b' => 0, 'w' => 1, 'r' => 2.5))
check_calc(:('w'), ENV_CHARS, 1)
check_calc(:('r' * 2), ENV_CHARS, 5.0)
check_calc(:(cell == 'b' ? 'w' : 'b'), ENV_CHARS, 1; cell = 0)
check_calc_fails(:('x'), ENV_CHARS)
check_calc_fails(:('b'))

# Built-in functions.
check_calc(:(clamp(15, 0, 10)), 10)
check_calc(:(sqrt(16)), 4.0)
check_calc(:(√16), 4.0)
check_calc(:(floor(2.7)), 2.0)
check_calc(:(ceil(2.1)), 3.0)
check_calc(:(floor(Int, 2.7)), 2)
check_calc(:(ceil(Int, 2.1)), 3)
check_calc(:(round(Int, 2.5)), 2)
check_calc(:(trunc(Int, -2.7)), -2)
check_calc(:(Int(4.0)), 4)
check_calc(:(Float(4)), 4.0)
check_calc(:(Float(true)), 1.0)
check_calc(:(Float(area)), ENV_GRID, 7.0; area = 7, scale = 0.5)
check_calc(:(Float64(4)), 4.0)
# Reinterpreting bits between Float64 and Int.
check_calc(:(asint(1.0)), reinterpret(Int, 1.0))
check_calc(:(asint(-0.0)), typemin(Int))
check_calc(:(asfloat(4607182418800017408)), 1.0)
check_calc(:(asfloat(asint(scale))), ENV_GRID, 0.3; area = 4, scale = 0.3)
check_calc(:(asint(asfloat(area))), ENV_GRID, 12345; area = 12345, scale = 0.5)
check_calc(:(asint(scale)), ENV_GRID, reinterpret(Int, 0.3); area = 4, scale = 0.3)
# Values which are already the right type pass through, while Bools are converted first.
check_calc(:(asint(5)), 5)
check_calc(:(asint(area)), ENV_GRID, 4; area = 4, scale = 0.3)
check_calc(:(asfloat(1.5)), 1.5)
check_calc(:(asfloat(scale)), ENV_GRID, 0.3; area = 4, scale = 0.3)
check_calc(:(asint(true)), reinterpret(Int, 1.0))
check_calc(:(asfloat(true)), reinterpret(Float64, 1))
check_calc(:(min(5, 2, 8)), 2)
check_calc(:(max(5, 2.5)), 5.0)
# Aggregates of any number of arguments, promoting like Julia.
check_calc(:(sum(4)), 4)
check_calc(:(sum(1, 2, 3, 4, 5)), 15)
check_calc(:(sum(1, 2.5)), 3.5)
check_calc(:(sum(true, true, true)), 3)
check_calc(:(sum(area, scale, k, 1)), ENV_GRID, 8.5; area = 4, scale = 0.5)
check_calc(:(prod(2, 3, 4)), 24)
check_calc(:(prod(2, 0.5)), 1.0)
check_calc(:(prod(true, false)), false)
check_calc(:(prod(area, scale, k, 2)), ENV_GRID, 12.0; area = 4, scale = 0.5)
check_calc(:(average(3)), 3.0)
check_calc(:(average(1, 2)), 1.5)
check_calc(:(average(1, 2, 3, 4)), 2.5)
check_calc(:(average(true, false, false, false)), 0.25)
check_calc(:(average(area, scale, k, 0.5)), ENV_GRID, 2.0; area = 4, scale = 0.5)
# They add from left to right, so float error is deterministic.
check_calc(:(sum(1e16, -1e16, 1.0)), 1.0)
check_calc(:(sum(1.0, 1e16, -1e16)), 0.0)
check_calc(:(average(1.0, 1e16, -1e16)), 0.0)
for f in (:sum, :prod, :average)
    check_calc_fails(Expr(:call, f))
end
# Precompiled code nests variadic built-ins into binary calls, which must match the interpreter
#   (`check_calc()` compares them), including with Union-typed arguments.
check_calc(:(area + scale + true + k), ENV_GRID, 8.5; area = 4, scale = 0.5)
check_calc(:(area * scale * k * true), ENV_GRID, 6.0; area = 4, scale = 0.5)
check_calc(:(min(area, k, scale)), ENV_GRID, 0.5; area = 4, scale = 0.5)
check_calc(:(max(area, k, scale)), ENV_GRID, 4.0; area = 4, scale = 0.5)
check_calc(:(max(area, k, true)), ENV_GRID, 4; area = 4, scale = 0.5)
check_calc(:(sum(area > 2 ? area : scale, area > 5 ? area : scale, true)), ENV_GRID, 5.5; area = 4, scale = 0.5)
check_calc(:(prod(area > 2 ? area : scale, area > 5 ? area : scale, k)), ENV_GRID, 6.0; area = 4, scale = 0.5)
check_calc(:(average(area > 2 ? area : scale, area > 5 ? area : scale, true)), ENV_GRID, 5.5 / 3;
           area = 4, scale = 0.5)
check_calc(:(sum(scale, area * 1e16, area * -1e16)), ENV_GRID, 0.0; area = 4, scale = 0.5)
check_calc(:(average(scale, area * 1e16, area * -1e16)), ENV_GRID, 0.0; area = 4, scale = 0.5)
# Statistics of any number of arguments.
check_calc(:(median(3, 1, 2)), 2.0)
check_calc(:(median(1, 2.5)), 1.75)
check_calc(:(median(true, false)), 0.5)
check_calc(:(median(area, scale, k)), ENV_GRID, 3.0; area = 4, scale = 0.5)
check_calc(:(std(2, 4, 4, 4, 5, 5, 7, 9)), sqrt(32 / 7))
check_calc(:(std(1, 1)), 0.0)
check_calc(:(std(area, k)), ENV_GRID, sqrt(0.5); area = 4, scale = 0.5)
check_calc_fails(:(std(1)))
check_calc(:(spread(3, -1, 2)), 4)
check_calc(:(spread(1, 2.5)), 1.5)
check_calc(:(spread(5)), 0)
check_calc(:(spread(area, scale, k)), ENV_GRID, 3.5; area = 4, scale = 0.5)
check_calc(:(argmin(3, 1, 2, 1)), 2) # The first one wins
check_calc(:(argmax(1, 5.0, 5)), 2)
check_calc(:(argmax(scale, area, k)), ENV_GRID, 2; area = 4, scale = 0.5)
check_calc(:(hypot(3, 4)), 5.0)
check_calc(:(hypot(-2)), 2.0)
check_calc(:(hypot(1, 2, 2)), 3.0)
check_calc(:(hypot(4_000_000_000, 3_000_000_000)), 5e9) # Squares which would overflow an Int
check_calc(:(hypot(area, k)), ENV_GRID, 5.0; area = 4, scale = 0.5)
# Smooth min/max.
check_calc(:(smoothmin(1, 0, 5)), 0.0) # Far apart
check_calc(:(smoothmin(0, 2, 1)), 1.0)
check_calc(:(smoothmin(2, 1, 1)), 0.5) # Pulled down by k/4
check_calc(:(smoothmax(2, 1, 1)), 1.5)
check_calc(:(smoothmax(1, 3)), 3.0)
check_calc(:(smoothmin(2, area, k)), ENV_GRID, 2.875; area = 4, scale = 0.5)
check_calc(:(smoothmax(2, area, k, scale)), ENV_GRID, 4.125; area = 4, scale = 0.5)
check_calc_fails(:(smoothmin(-1, 1, 2)))
check_calc_fails(:(smoothmin(1)))
# Logical aggregates, which need Bools.
check_calc(:(count(true, false, true)), 2)
check_calc(:(any(false, false)), false)
check_calc(:(any(false, true)), true)
check_calc(:(all(true, true)), true)
check_calc(:(all(true, false)), false)
check_calc(:(count(area > 2, scale > 2, k > 2)), ENV_GRID, 2; area = 4, scale = 0.5)
check_calc_fails(:(any(true, 1)))
check_calc_fails(:(count(area)), ENV_GRID; area = 4, scale = 0.5)
# Weighted average, with pair syntax.
check_calc(:(weighted_average(1 => 10, 3 => 20)), 17.5)
check_calc(:(weighted_average(2 => 5)), 5.0)
check_calc(:(weighted_average(area => scale, scale => area)), ENV_GRID, 4 / 4.5; area = 4, scale = 0.5)
check_calc_fails(:(weighted_average(1 => 2, -1 => 3)))
check_calc_fails(:(weighted_average(area => 2, (0 - area) => 3)), ENV_GRID; area = 4, scale = 0.5)
check_calc_fails(:(weighted_average(1, 2)))
check_calc_fails(:(weighted_average()))
# Precompiled code converts these functions' arguments to Float64 one at a time,
#   and nests `spread` into binary calls; both must match the interpreter.
check_calc(:(median(area, scale, k, 1)), ENV_GRID, 2.0; area = 4, scale = 0.5)
check_calc(:(median(area, scale, k, 1, 2, 3, 4, 5, 6, 7)), ENV_GRID, 3.5; area = 4, scale = 0.5)
check_calc(:(median(area, 0 / 0, 1)), ENV_GRID, NaN; area = 4, scale = 0.5)
for grid_size in ((5, 1.5, 3), (2, -0.0, 0.0, 8), (true, 3, 3, 1.5))
    median_expr = Expr(:call, :median, (:( grid_size($i) ) for i in 1:length(grid_size))...)
    check_calc(median_expr, ENV_GRID, calc(:( grid_size_median() ), ENV_GRID; grid_size = grid_size);
               grid_size = grid_size)
end
check_calc(:(spread(area > 2 ? area : scale, scale, k)), ENV_GRID, 3.5; area = 4, scale = 0.5)
check_calc(:(spread(area, true, k, scale, 2, 1, area, k, 3, 2)), ENV_GRID, 3.5; area = 4, scale = 0.5)
check_calc(:(hypot(area > 2 ? area : scale, k)), ENV_GRID, 5.0; area = 4, scale = 0.5)
check_calc(:(std(area > 2 ? area : scale, k)), ENV_GRID, sqrt(0.5); area = 4, scale = 0.5)
check_calc(:(smoothmin(2, area > 2 ? area : scale, k)), ENV_GRID, 2.875; area = 4, scale = 0.5)
check_calc(:(argmax(scale, area > 2 ? area : scale, k, 1, 2, 3, true, 0, -1, area - 1)), ENV_GRID, 2;
           area = 4, scale = 0.5)
check_calc(:(weighted_average(area => (area > 2 ? area : scale), 1 => k)), ENV_GRID, 3.8; area = 4, scale = 0.5)
# Power curves through points, exact at each key.
check_calc(:(power_curve(area, 1000 => 3, 16000 => 12)), ENV_GRID, 3.0; area = 1000, scale = 0.5)
check_calc(:(power_curve(area, 1000 => 3, 16000 => 12)), ENV_GRID, 12.0; area = 16000, scale = 0.5)
check_calc(:(power_curve(area, 1000 => 3, 16000 => 12)), ENV_GRID, 6.0; area = 4000, scale = 0.5)
check_calc(:(power_curve(area, 16000 => 12, 1000 => 3)), ENV_GRID, 6.0; area = 4000, scale = 0.5) # Any order
check_calc(:(power_curve(area, 1000 => 3, 16000 => 12)), ENV_GRID, 24.0; area = 64000, scale = 0.5) # Past the end
check_calc(:(power_curve(area, 1000 => 3, 16000 => 12)), ENV_GRID, 1.5; area = 250, scale = 0.5) # Before the start
check_calc(:(power_curve(area, 1000 => 3, 16000 => 12)), ENV_GRID, 0.0; area = 0, scale = 0.5)
check_calc(:(power_curve(area, 1000 => 1, 2000 => 2)), ENV_GRID, 3.0; area = 3000, scale = 0.5) # area / 1000
check_calc(:(power_curve(area, 1 => -1, 2 => -4)), ENV_GRID, -9.0; area = 3, scale = 0.5)
check_calc(:(power_curve(area, 1 => 3, 2 => 1.5)), ENV_GRID, 0.75; area = 4, scale = 0.5) # Shrinking toward 0
check_calc_fails(:(power_curve(area, 1 => 3, 2 => 1.5)), ENV_GRID; area = 0, scale = 0.5) # ...so infinite at 0
# With more than two points, each piece of the curve fits its two neighboring points.
for (input, expected) in ((0.5, 0.25), (1.5, 2.25), (2, 4.0), (3, 6.0), (8, 16.0))
    check_calc(:(power_curve(area, 4 => 8, 1 => 1, 2 => 4)), ENV_GRID, expected; area = input, scale = 0.5)
end
# A floor shifts what the curve heads toward, and may come before or after a `;`.
for src in (:(power_curve(area, 1000 => 3, 16000 => 12, floor = 2)),
            :(power_curve(area, 1000 => 3, 16000 => 12; floor = 2)),
            :(power_curve(area, floor = scale * 4, 1000 => 3, 16000 => 12)))
    check_calc(src, ENV_GRID, 2.0; area = 0, scale = 0.5)
    check_calc(src, ENV_GRID, 3.0; area = 1000, scale = 0.5)
    check_calc(src, ENV_GRID, 2 + sqrt(10); area = 4000, scale = 0.5)
end
check_calc(:(power_curve(area, 1 => 4, 2 => 2.5, floor = 1)), ENV_GRID, 1.75; area = 4, scale = 0.5)
# Invalid points.
check_calc_fails(:(power_curve(area, 0 => 1, 2 => 2)), ENV_GRID; area = 1, scale = 0.5)
check_calc_fails(:(power_curve(area, 1 => 1, 1 => 2)), ENV_GRID; area = 1, scale = 0.5)
check_calc_fails(:(power_curve(area, 1 => 1, 2 => -1)), ENV_GRID; area = 1, scale = 0.5)
check_calc_fails(:(power_curve(area, 1 => 0, 2 => 1)), ENV_GRID; area = 1, scale = 0.5)
check_calc_fails(:(power_curve(area, 1 => 1, 2 => 3, floor = 2)), ENV_GRID; area = 1, scale = 0.5)
check_calc_fails(:(power_curve(area, 1 => Inf, 2 => 3)), ENV_GRID; area = 1, scale = 0.5)
check_calc_fails(:(power_curve(1, area => 1, 2 => 2)), ENV_GRID; area = 2, scale = 0.5)
check_calc_fails(:(power_curve(1, 1 => area, 2 => 2, floor = scale)), ENV_GRID; area = 0, scale = 0.5)
check_calc_fails(:(power_curve(area, 1 => 1, 2 => 2)), ENV_GRID; area = -1, scale = 0.5)
# Invalid syntax.
check_calc_fails(:(power_curve(area, 1 => 1)), ENV_GRID; area = 1, scale = 0.5)
check_calc_fails(:(power_curve(area, 1, 2)), ENV_GRID; area = 1, scale = 0.5)
check_calc_fails(:(power_curve(1 => 1, 2 => 2)))
check_calc_fails(:(power_curve(area, 1 => 1, 2 => 2, ceil = 3)), ENV_GRID; area = 1, scale = 0.5)
check_calc_fails(:(power_curve(area, 1 => 1, 2 => 2, floor = 0.5; floor = 0.5)), ENV_GRID; area = 1, scale = 0.5)
check_calc_fails(:(max(1, 2, floor = 0)))

# Weighted random choice, with pair syntax.
let program = CI.calc_compile(:( weighted_random(1 => 0, 3 => 1) )),
    rng = PRNG(0x5678),
    n_ones = count(_ -> (CI.calc_evaluate(program, rng) == 1), 1:4000)
#begin
    @bp_check(abs((n_ones / 4000) - 0.75) < 0.03,
              "`weighted_random(1 => 0, 3 => 1)` picked 1 with a frequency of ", n_ones / 4000)
end
for seed in 1:20
    # Checks that the precompiled version picks the same values and uses the RNG the same way.
    result = calc(:( weighted_random(area => 1:3, scale => 10.5, 1 => area) ), ENV_GRID;
                  rng = PRNG(seed), area = 4, scale = 0.5)
    @bp_check(result in (1, 2, 3, 10.5, 4), "Unexpected result from `weighted_random`: ", result)
end
check_calc(:(weighted_random(area => 7, scale => 7)), ENV_GRID, 7; area = 4, scale = 0.5) # Keeps the value's type
check_calc(:(weighted_random(0 => 1, 2 => 5)), 5)
check_calc(:(weighted_random((area > 5) => 1, true => 2)), ENV_GRID, 2; area = 4, scale = 0.5)
# Only the picked value is evaluated, and a weight of 0 is never picked.
check_calc(:(weighted_random(area => 7, scale => sqrt(-1.0 * area))), ENV_GRID, 7; area = 4, scale = 0)
check_calc_fails(:(weighted_random(-1 => 1, 2 => 2)))
check_calc_fails(:(weighted_random(area => 1, (0 - area) => 2)), ENV_GRID; area = 4, scale = 0.5)
check_calc_fails(:(weighted_random(0 => 1, false => 2)))
check_calc_fails(:(weighted_random(scale => 1, scale => 2)), ENV_GRID; area = 4, scale = 0)
check_calc_fails(:(weighted_random(Inf => 1, 1 => 2)))
check_calc_fails(:(weighted_random(area * Inf => 1, 1 => 2)), ENV_GRID; area = 4, scale = 0.5)
check_calc_fails(:(weighted_random(1, 2)))
check_calc_fails(:(weighted_random()))
check_calc(:(lerp(10, 20, 0.25)), 12.5)
check_calc(:(inv_lerp(10, 20, 12.5)), 0.25)
check_calc(:(exp(0)), 1.0)
check_calc(:(exp2(10)), 1024.0)
check_calc(:(log10(1000)), 3.0)
check_calc(:(log2(1 / 8)), -3.0)
check_calc(:(2.0 ^ 0.5), sqrt(2.0))
check_calc(:((-2.0) ^ 3), -8.0)
check_calc(:(2 ^ 10), 1024) # Int powers stay Int
check_calc(:(log(2, 8)), 3.0)
# Other trigonometry and friends aren't available (they'd need deterministic implementations).
for f in (:atan, :sinh, :cbrt, :deg2rad)
    check_calc_fails(Expr(:call, f, 1))
end
check_calc_fails(:(log(-1)))
check_calc_fails(:((-8.0) ^ 0.5))
check_calc(:(iseven(4)), true)
check_calc(:(perlin(7, 0.3, 1.7)), MJ.DeterministicMath.det_perlin(7, 0.3, 1.7))
check_calc(:(perlin(7, area / 8, 2)), ENV_GRID, MJ.DeterministicMath.det_perlin(7, 0.5, 2); area = 4)
check_calc(:(perlin(true, 1, 2, 3)), 0.5) # Integer points are the middle of the range
check_calc_fails(:(perlin(1)))
check_calc_fails(:(perlin(1.5, 0.3)))
check_calc_fails(:(perlin(1, area)), ENV_GRID; area = Inf)

# User functions, including one replacing a built-in.
env_funcs = CI.CalcEnvironment(functions = (double = CI.CalcFunction(x -> 2x, 1),
                                            clamp = CI.CalcFunction((x, a, b) -> -1, 3),
                                            anything = (args...) -> length(args)))
check_calc(:(double(4) + 1), env_funcs, 9)
check_calc(:(clamp(15, 0, 10)), env_funcs, -1)
check_calc(:(anything(1, 2, 3)), env_funcs, 3)
check_calc_fails(:(double(1, 2)), env_funcs)
check_calc_fails(:(clamp(1, 2)))
check_calc_fails(:(anything(1, 2, 3)))
# Functions can receive the context given to `calc_evaluate()`, including from user functions;
#    their calls are never folded while compiling.
let env = CI.CalcEnvironment(inputs = (:i, ),
                             functions = (at = CI.CalcFunction((c, j) -> c[j], 1; needs_context = true), )),
    defs = [ CI.calc_macro_parse("first_at() = at(1)") ]
    for (src, expected) in ((:( at(i) + at(1) ), 30), (:( first_at() * 2 ), 20), (:( switch(at(2), 20 => 1, 0) ), 1))
        program = CI.calc_compile(src, env, defs)
        @bp_check(!CI.calc_is_constant(program), src)
        @bp_check(CI.calc_evaluate(program, PRNG(1), (i = 2, ); context = (10, 20)) === expected, src)
        @bp_check(CI.calc_evaluate(CI.calc_precompile(program), PRNG(1), (i = 2, ); context = (10, 20)) === expected,
                  src)
    end
end

# Comparisons and logic.
check_calc(:(1 < 2 <= 2 < 3), true)
check_calc(:(1 < 3 < 2), false)
check_calc(:(1 ≠ 2), true)
check_calc(:(!(1 == 1) || (2 ≥ 2 && 3 ≤ 4)), true)
check_calc(:(5 > 3 ? 10 : 20), 10)
check_calc(:(if 1 > 2
                 10
             elseif 2 > 1
                 20
             else
                 30
             end), 20)

# `switch` gives the first matching key's result, or the default.
for (cell, expected) in ((5, 1.4), (0, 0), (3, 7))
    check_calc(:(switch(cell, 5 => 1.4, 'b' => 0, 7)), ENV_CHARS, expected; cell = cell)
end
check_calc(:(switch(area, 1 => 10, 1 => 20, 0)), ENV_GRID, 10; area = 1)
check_calc(:(switch(area, 5.0 => true, false)), ENV_GRID, true; area = 5) # Compared with `==`
# Keys can be any expression.
check_calc(:(switch(area, scale * 2 => 1, 0)), ENV_GRID, 1; area = 3, scale = 1.5)
# Only the keys up to the match, and the matching result, are evaluated.
check_calc(:(switch(area, 1 => 2, div(1, 0) => 3, div(1, 0))), ENV_GRID, 2; area = 1)
check_calc(:(switch(area, 1 => div(1, 0), 2 => 3, div(1, 0))), ENV_GRID, 3; area = 2)
check_calc_fails(:(switch(area, 1 => div(1, 0), 2)), ENV_GRID; area = 1)
# Constant cases are decided while compiling, until a key isn't constant.
@bp_check(CI.calc_constant_value(CI.calc_compile(:(switch(2, 1 => area, 2 => 3, area)), ENV_GRID)) === 3)
@bp_check(CI.calc_constant_value(CI.calc_compile(:(switch(2, 1 => area, 4)), ENV_GRID)) === 4)
@bp_check(!CI.calc_is_constant(CI.calc_compile(:(switch(2, area => 1, 2 => 3, 4)), ENV_GRID)))
# The default is required, and must be last.
check_calc_fails(:(switch(area, 1 => 2)), ENV_GRID; area = 1)
check_calc_fails(:(switch(area, 1, 2 => 3, 4)), ENV_GRID; area = 1)

# `snap_gradient` gives the value of the last stop reached, or the starting value.
for (t, expected) in ((-1, 0), (0, 0), (0.1, 0), (0.2, 5), (0.3, 5), (0.4, 2.5), (1, 2.5))
    check_calc(:(snap_gradient(cell, 'b', 0.2 => (8-3), 0.4 => 'r')), ENV_CHARS, expected; cell = t)
end
# Only the chosen value is evaluated.
check_calc(:(snap_gradient(area, div(1, 0), 0.5 => 1, 2 => div(1, 0))), ENV_GRID, 1; area = 1)
# Constant stops with a constant `t` are decided while compiling.
@bp_check(CI.calc_constant_value(CI.calc_compile(:(snap_gradient(0.3, area, 0.2 => 1, 0.4 => area)), ENV_GRID)) === 1)
# The starting value is required, and must come before the stops.
check_calc_fails(:(snap_gradient(area, 0.2 => 1, 0.4 => 2)), ENV_GRID; area = 1)
check_calc_fails(:(snap_gradient(area, 0, 0.2 => 1, 2)), ENV_GRID; area = 1)

# Inputs.
check_calc(:(area / 2 + scale), ENV_GRID, 51.5; area = 100, scale = 1.5)
check_calc(:(area / 2), ENV_GRID, 50.0; area = 100, grid_size = "ignored since it's unused")
check_calc_fails(:(area + scale), ENV_GRID; area = 100)
check_calc_fails(:(area), ENV_GRID; area = "big")

# Arrays and their generated functions, from tuples or B+ Vecs.
for grid_size in ((4, 9, 2, 9), Vec(4, 9, 2, 9))
    check_calc(:(grid_size(2)), ENV_GRID, 9; grid_size = grid_size)
    check_calc(:(grid_size_min()), ENV_GRID, 2; grid_size = grid_size)
    check_calc(:(grid_size_max()), ENV_GRID, 9; grid_size = grid_size)
    check_calc(:(grid_size_min_axis()), ENV_GRID, 3; grid_size = grid_size)
    check_calc(:(grid_size_max_axis()), ENV_GRID, 2; grid_size = grid_size)
    check_calc(:(grid_size_sum()), ENV_GRID, 24; grid_size = grid_size)
    check_calc(:(grid_size_prod()), ENV_GRID, 648; grid_size = grid_size)
    check_calc(:(grid_size_average()), ENV_GRID, 6.0; grid_size = grid_size)
    check_calc(:(grid_size_median()), ENV_GRID, 6.5; grid_size = grid_size)
    check_calc(:(grid_size_len()), ENV_GRID, 4; grid_size = grid_size)
    check_calc(:(grid_size(grid_size_len() - 1)), ENV_GRID, 2; grid_size = grid_size)
end
# Axes are clamped into range.
check_calc(:(grid_size(5)), ENV_GRID, 2; grid_size = (1, 2))
check_calc(:(grid_size(0)), ENV_GRID, 1; grid_size = (1, 2))
check_calc(:(grid_size(-7)), ENV_GRID, 1; grid_size = (1, 2))
# Float64 axes are floored, then clamped too.
check_calc(:(grid_size(1.0)), ENV_GRID, 1; grid_size = (1, 2))
check_calc(:(grid_size(1.9)), ENV_GRID, 1; grid_size = (1, 2))
check_calc(:(grid_size(scale * 4)), ENV_GRID, 2; grid_size = (1, 2), scale = 0.5)
check_calc(:(grid_size(0.9)), ENV_GRID, 1; grid_size = (1, 2))
check_calc(:(grid_size(3.5)), ENV_GRID, 2; grid_size = (1, 2))
check_calc(:(grid_size(Inf)), ENV_GRID, 2; grid_size = (1, 2))
check_calc(:(grid_size(-Inf)), ENV_GRID, 1; grid_size = (1, 2))
check_calc(:(grid_size(1e300)), ENV_GRID, 2; grid_size = (1, 2))
check_calc_fails(:(grid_size(0 / 0)), ENV_GRID; grid_size = (1, 2))
# A Bool axis is `b ? 2 : 1`, so arrays can be indexed by a condition (and it's clamped like any other).
check_calc(:(grid_size(false)), ENV_GRID, 10; grid_size = (10, 20, 30))
check_calc(:(grid_size(true)), ENV_GRID, 20; grid_size = (10, 20, 30))
check_calc(:(grid_size(scale > 0.25)), ENV_GRID, 20; grid_size = (10, 20, 30), scale = 0.5)
check_calc(:(grid_size(true)), ENV_GRID, 10; grid_size = (10, ))
check_calc_fails(:(grid_size(1)), ENV_GRID; grid_size = ())
check_calc_fails(:(grid_size_min()), ENV_GRID; grid_size = ())
check_calc_fails(:(grid_size_min(1)), ENV_GRID)
check_calc_fails(:(grid_size), ENV_GRID)
check_calc_fails(:(grid_size(1)), ENV_GRID; grid_size = 5)

# Random intervals.
rng = PRNG(0xabcdef)
seen_ints = Set(calc(:(3:6); rng = rng) for _ in 1:200)
@bp_check(seen_ints == Set(3:6), seen_ints)
seen_reversed = Set(calc(:(6:3); rng = rng) for _ in 1:200)
@bp_check(seen_reversed == Set(3:6), seen_reversed)
floats = [ calc(:(2.0:0.5); rng = rng) for _ in 1:200 ]
@bp_check(all(f -> f isa Float64 && 0.5 <= f <= 2.0, floats), floats)
@bp_check(maximum(floats) - minimum(floats) > 1.0, "Floats should spread across the interval")
bools = Set(calc(:(true:false); rng = rng) for _ in 1:100)
@bp_check(bools == Set([ false, true ]), bools)
@bp_check(all(_ -> calc(:(true:true); rng = rng) === true, 1:20))
check_calc(:(5:5), 5)
check_calc(:(2 * (1:1) + 1), 3)
check_calc(:(area:area), ENV_GRID, 7; area = 7)
# Same seed, same results.
@bp_check([ calc(:(1:1000); rng = PRNG(0x55)) for _ in 1:1 ] == [ calc(:(1:1000); rng = PRNG(0x55)) ])
# Mixing Int and Float64 makes a Float64 interval.
mixed = [ calc(:(1:2.5); rng = rng) for _ in 1:200 ]
@bp_check(all(f -> f isa Float64 && 1.0 <= f <= 2.5, mixed), mixed)
@bp_check(length(unique(mixed)) > 100, "Mixed intervals should be continuous")
@bp_check(calc(:(1:area), ENV_GRID; rng = rng, area = 2.5) isa Float64)
@bp_check(calc(:(area:3), ENV_GRID; rng = rng, area = 3.0) === 3.0)
@bp_check(calc(:(curve(1:2.0, 0.25)); rng = rng) isa Float64)
# Mixing Bool with numbers fails while compiling if the ends are constant, otherwise while evaluating.
check_calc_fails(:(false:1))
check_calc_fails(:(1.5:true))
check_calc_fails(:(1:area), ENV_GRID; area = true)
check_calc_fails(:(curve(area:1, 0.25)), ENV_GRID; area = false)
check_calc_fails(:(1:2:5))

# Curved random intervals have their median the given fraction of the way from the first end to the second.
mean_of(src; n = 4000, kw...) = let rng = PRNG(0x9876)
    sum(_ -> calc(src, ENV_GRID; rng = rng, kw...), 1:n) / n
end
median_of(src; n = 4000, kw...) = let rng = PRNG(0x9876)
    sort!([ calc(src, ENV_GRID; rng = rng, kw...) for _ in 1:n ])[n ÷ 2]
end
@bp_check(isapprox(median_of(:(curve(0.0:10.0, 0.2))), 2.0; atol=0.3), median_of(:(curve(0.0:10.0, 0.2))))
@bp_check(isapprox(median_of(:(curve(10.0:0.0, 0.2))), 8.0; atol=0.3), median_of(:(curve(10.0:0.0, 0.2))))
@bp_check(isapprox(median_of(:(curve(0.0:1.0, 0.8))), 0.8; atol=0.03), median_of(:(curve(0.0:1.0, 0.8))))
# A median of 0.25 squares the uniform sample.
@bp_check(isapprox(mean_of(:(curve(0.0:1.0, 0.25))), 1/3; atol=0.03), mean_of(:(curve(0.0:1.0, 0.25))))
@bp_check(isapprox(mean_of(:(curve(1.0:0.0, 0.25))), 2/3; atol=0.03), mean_of(:(curve(1.0:0.0, 0.25))))
# A median of 0.5 is exactly a uniform interval, using the RNG the same way.
@bp_check(calc(:(curve(0.0:1.0, 0.5)); rng = PRNG(0x77)) === calc(:(0.0:1.0); rng = PRNG(0x77)))
# Ints use equal bins from the first end, so a median of 0.5 is uniform.
ints = [ calc(:(curve(1:10, 0.125)); rng = rng) for _ in 1:2000 ]
@bp_check(all(i -> i isa Int && 1 <= i <= 10, ints) && Set(ints) == Set(1:10), Set(ints))
@bp_check(sum(ints) / length(ints) < 3.5, sum(ints) / length(ints))
ints = [ calc(:(curve(10:1, 0.125)); rng = rng) for _ in 1:2000 ]
@bp_check(Set(ints) == Set(1:10) && sum(ints) / length(ints) > 7.5, sum(ints) / length(ints))
@bp_check(isapprox(mean_of(:(curve(1:10, 0.5))), 5.5; atol=0.2), mean_of(:(curve(1:10, 0.5))))
check_calc(:(curve(5:5, 0.25)), 5)
check_calc(:(curve(true:true, 0.1)), true)
# Bools are the two-bin case: `t^2 >= 0.5` happens with probability 1 - sqrt(0.5).
@bp_check(isapprox(mean_of(:(curve(false:true, 0.25))), 1 - sqrt(0.5); atol=0.03),
          mean_of(:(curve(false:true, 0.25))))
# The median can come from inputs.
@bp_check(isapprox(mean_of(:(curve(0.0:1.0, scale)); scale = 0.125), 1/4; atol=0.03))
# The median is clamped to 0-1, where 0 always gives exactly `a` and 1 always gives exactly `b`.
check_calc(:(curve(3:9, 0)), 3)
check_calc(:(curve(3:9, 1)), 9)
check_calc(:(curve(3:9, -2)), 3)
check_calc(:(curve(3:9, 1.5)), 9)
check_calc(:(curve(9:3, 0)), 9)
check_calc(:(curve(0.1:0.7, 0)), 0.1)
check_calc(:(curve(0.1:0.7, 1)), 0.7)
@bp_check(calc(:(curve(0.1:0.7, 1))) === 0.7) # Exactly, without float error from `lerp`
check_calc(:(curve(1:2.5, 0)), 1.0) # Still a Float64 interval
check_calc(:(curve(false:true, 1)), true)
check_calc(:(curve(1:2, area)), ENV_GRID, 2; area = 1, scale = 0.5)
check_calc(:(curve(1:2, -scale)), ENV_GRID, 1; area = 1, scale = 0.5)
# ...but the RNG is still used, so later random values don't depend on whether the median hit an end.
let rng_end = PRNG(0x31), rng_middle = PRNG(0x31)
    calc(:(curve(3:9, 0)); rng = rng_end)
    calc(:(curve(3:9, 0.3)); rng = rng_middle)
    @bp_check(rand(rng_end, UInt64) == rand(rng_middle, UInt64))
end
# Errors.
check_calc_fails(:(curve(1, 0.5)))
check_calc_fails(:(curve(1:2)))
check_calc_fails(:(curve(1:false, 0.5)))
check_calc_fails(:(curve(1:2, true)))
check_calc_fails(:(curve(1:2, 0 / 0)))
check_calc_fails(:(curve(1:2, scale)), ENV_GRID; area = 1, scale = NaN)
@bp_check(calc(:(curve(1:area, 0.25)), ENV_GRID; area = 1.5) isa Float64)

# Constant folding.
@bp_check(CI.calc_is_constant(CI.calc_compile(:(2pi + k * 2), ENV_GRID)))
@bp_check(CI.calc_constant_value(CI.calc_compile(:(k * 2), ENV_GRID)) === 6)
@bp_check(!CI.calc_is_constant(CI.calc_compile(:(1:2))))
@bp_check(!CI.calc_is_constant(CI.calc_compile(:(area * 2), ENV_GRID)))
@bp_check(CI.calc_constant_value(CI.calc_compile(:(1 > 0 ? 3 : area), ENV_GRID)) === 3)
# Errors in constant branches that are never taken don't matter...
check_calc(:(false ? div(1, 0) : 3), 3)
check_calc(:(area > 0 ? 3 : div(1, 0)), ENV_GRID, 3; area = 1)
# ...but they do when evaluated.
check_calc_fails(:(div(1, 0)))
check_calc_fails(:(sqrt(-1)))
check_calc_fails(:(area > 0 ? div(1, 0) : 3), ENV_GRID; area = 1)

# Runtime errors can be handled with a fallback value, and name the calculation.
handled_msgs = String[ ]
log_and_fallback(e) = (push!(handled_msgs, e.msg); -1)
@bp_check(CI.calc_evaluate(CI.calc_compile(:(div(area, 0)), ENV_GRID), PRNG(1), (area = 3, );
                           on_error = log_and_fallback)
            === -1)
@bp_check(CI.calc_evaluate(CI.calc_compile(:(area + 1), ENV_GRID), PRNG(1); on_error = log_and_fallback) === -1)
@bp_check(length(handled_msgs) == 2, handled_msgs)
# Errors raised by user functions are handled too.
env_erroring = CI.CalcEnvironment(inputs = (:x, ), functions = (fussy = CI.CalcFunction(v -> error("too fussy"), 1), ))
@bp_check(CI.calc_evaluate(CI.calc_compile(:(fussy(x)), env_erroring), PRNG(1), (x = 1, ); on_error = e -> 2.5) === 2.5)
check_calc_fails(:(fussy(x)), env_erroring; x = 1)
# The handler's own result must be a number.
try
    CI.calc_evaluate(CI.calc_compile(:(div(1, area)), ENV_GRID), PRNG(1), (area = 0, ); on_error = e -> "oops")
    error("Should have failed")
catch e
    @bp_check(e isa CI.CalcError, sprint(showerror, e))
end

# Type errors.
check_calc_fails(:(1 ? 2 : 3))
check_calc_fails(:(1 && true))
check_calc_fails(:(area ? 2 : 3), ENV_GRID; area = 1)
check_calc_fails(:(bad()),
                 CI.CalcEnvironment(functions = (bad = CI.CalcFunction(() -> "hi", 0), )))

# Unsupported syntax and unknown names.
check_calc_fails(:(x + 1))
check_calc_fails(:(foo(1)))
check_calc_fails(:(x = 1))
check_calc_fails(:(a.b))
check_calc_fails(:([1, 2]))
check_calc_fails(:((1, 2)))
check_calc_fails(:(max(1; init=2)))
check_calc_fails(:(max(xs...)))
check_calc_fails(:(begin 1; 2 end))
check_calc_fails(:(if true 1 end))
check_calc_fails("hello")
check_calc_fails(:(nothing))
check_calc_fails(:(floor(Float64, 2.5)))

# Name clashes in the environment.
for kw in (
    (constants = (a = 1, ), inputs = (:a, )),
    (arrays = (:min, ), ),
    (arrays = (:grid, ), functions = (grid_sum = sum, )),
    (arrays = (:grid, :grid_min), ),
    (functions = (curve = sum, ), ),
    (arrays = (:curve, ), ),
)
    try
        CI.CalcEnvironment(; kw...)
        error("Should have failed: ", kw)
    catch e
        @bp_check(e isa CI.CalcError, sprint(showerror, e))
    end
end

# An extended environment keeps its base's definitions, and may replace its constants and functions.
let env = CI.CalcEnvironment(ENV_GRID; inputs = (:t, ), constants = (k = 4, ), functions = (clamp = max, ))
    check_calc(:( k + t + area + grid_size(1) + clamp(1, 2, 3) ), env, 18; t = 1, area = 2, grid_size = (8, ))
end
# New definitions can clash with the base's.
for kw in (
    (constants = (area = 1, ), ),
    (inputs = (:k, ), ),
    (functions = (grid_size_max = sum, ), ),
    (arrays = (:grid_size_min, ), ),
)
    try
        CI.CalcEnvironment(ENV_GRID; kw...)
        error("Should have failed: ", kw)
    catch e
        @bp_check(e isa CI.CalcError, sprint(showerror, e))
    end
end

# Equality and printing go by the source.
@bp_check(CI.calc_compile(:(1 + area), ENV_GRID) == CI.calc_compile(:(1 + area), ENV_GRID))
@bp_check(CI.calc_compile(:(1 + area), ENV_GRID) != CI.calc_compile(:(area + 1), ENV_GRID))
@bp_check(string(CI.calc_compile(:(1 + area), ENV_GRID)) == "1 + area")


#################
# User functions

ENV_DEFS = CI.CalcEnvironment(inputs = (:area, :scale), arrays = (:grid_size, ), constants = (k = 3, ))
defs_of(defs...) = Pair{Symbol, CI.CalcMacro}[ CI.calc_macro_parse.(defs)... ]
"
Compiles in `ENV_DEFS` with the given user functions, and evaluates it
  (checking that the precompiled version behaves identically).
Returns `:error` if compiling or evaluating raises a `CalcError`.
"
function eval_defs(expr, defs; rng = PRNG(0x1234), inputs...)
    program = calc_result(() -> CI.calc_compile(expr, ENV_DEFS, defs))
    if program === :error
        return :error
    end
    rng_before = copy(rng)
    result = calc_result(() -> CI.calc_evaluate(program, rng, values(inputs)))
    check_precompiled(program, result, rng_before, rng; inputs...)
    return result
end
check_defs_fail(expr, defs; inputs...) =
    @bp_check(eval_defs(expr, defs; inputs...) === :error, "Should have failed: `", expr, "`")

# Parsing a definition, from an expression or a string.
let (name, m) = CI.calc_macro_parse(:( half(a) = a / 2 ))
    @bp_check(name == :half)
    @bp_check(m.params == [ :a ])
    @bp_check(m.body == :(a / 2), m.body) # Line numbers are stripped
    @bp_check(CI.calc_macro_parse("half(a) = a / 2") == (name => m))
end
@bp_check(CI.calc_macro_parse("function two() 2 end") == (:two => CI.CalcMacro(Symbol[ ], 2)))

# Definitions only check their shape: unknown names in the body are fine until a calculation calls it.
CI.calc_macro_parse(:( later() = no_such_thing + also_missing(1) ))
@bp_check(eval_defs(:( 1 + 2 ), defs_of(:( later() = no_such_thing + also_missing(1) ))) === 3)
for def in (:( 5 ), :( f ), :( f = 3 ), :( a.b(x) = x ), :( f(1) = 2 ), :( f(a, a) = a ),
            :( clamp(a) = a ), :( curve(a) = a ))
    try
        CI.calc_macro_parse(def)
        error("Should have failed: ", def)
    catch e
        @bp_check(e isa CI.CalcError, "Expected a CalcError from `", def, "`, got: ", sprint(showerror, e))
    end
end

# Bodies are compiled into the calculation, using its environment.
DEFS = defs_of(:( half(a) = a / 2 ), :( cells() = grid_size_prod() ), :( kk() = k * k ),
               :( pick(c, a, b) = c ? a : b ), :( both(a, b) = a + b ))
@bp_check(eval_defs(:( half(10) ), DEFS) === 5.0)
@bp_check(eval_defs(:( half(area) + 1 ), DEFS; area = 4) === 3.0)
@bp_check(eval_defs(:( cells() ), DEFS; grid_size = (3, 4)) === 12) # Input only the body uses
@bp_check(eval_defs(:( kk() ), DEFS) === 9) # Environment constant
@bp_check(eval_defs(:( pick(area > 2, 10, 20) ), DEFS; area = 3) === 10)
@bp_check(eval_defs(:( half(half(8)) ), DEFS) === 2.0) # Nesting
@bp_check(eval_defs(:( both(half(2), kk()) ), DEFS) === 10.0)
@bp_check(eval_defs(:( both(both(1, 2), both(area, 4)) ), DEFS; area = 5) === 12) # Same function in its own arguments
# A function which always gives the same value is folded while compiling.
@bp_check(CI.calc_is_constant(CI.calc_compile(:( kk() + 1 ), ENV_DEFS, DEFS)))

# Each argument is evaluated once, by the caller, so a random argument is the same everywhere it's used.
let defs = defs_of(:( twice(a) = a + a ), :( twice_minus(a) = a - a ))
    results = Set(eval_defs(:( twice(1:6) ), defs; rng = PRNG(i)) for i in 1:60)
    @bp_check(results == Set(2:2:12), results)
    @bp_check(all(i -> eval_defs(:( twice_minus(1:1000) ), defs; rng = PRNG(i)) == 0, 1:20))
    # Arguments are evaluated even if the body never uses them.
    @bp_check(eval_defs(:( pick(true, 1, 1:6) ), defs_of(:( pick(c, a, b) = c ? a : b ))) === 1)
end
# Parameters hide the environment's constants and inputs with the same name.
let defs = defs_of(:( shadow_k(k) = k + 1 ), :( shadow_area(area) = area * 2 ))
    @bp_check(eval_defs(:( shadow_k(10) ), defs) === 11)
    @bp_check(eval_defs(:( shadow_area(1) + area ), defs; area = 4) === 6)
end
# A function can't see the parameters of the function calling it.
check_defs_fail(:( outer(1) ), defs_of(:( inner() = p ), :( outer(p) = inner() )))
# Parameters which share a name with something else work too.
let defs = defs_of(:( f(scale, max) = max(scale, 1) ), :( g(a) = 0 < a <= 2 ), :( h(a) = f(a, 0) ))
    @bp_check(eval_defs(:( f(5, 0) ), defs) === 5) # Call heads aren't parameters
    @bp_check(eval_defs(:( g(2) ), defs) === true)
    @bp_check(eval_defs(:( h(scale) ), defs; scale = 7) === 7) # `scale` passes through `f`'s parameter of the same name
end

# Later definitions replace earlier ones of the same name, but bodies only see the definitions before them.
let defs = defs_of("f() = 1", "g() = f() + 10", "f() = f() + 100")
    @bp_check(eval_defs(:( f() ), defs) === 101)
    @bp_check(eval_defs(:( g() ), defs) === 11)
    @bp_check(eval_defs(:( f() ), @view defs[1:2]) === 1)
end
check_defs_fail(:( early() ), defs_of("early() = late()", "late() = 1"))
check_defs_fail(:( forever(1) ), defs_of("forever(a) = forever(a + 1)"))

# Finding out which inputs a calculation uses, including in the user functions it calls.
let defs = defs_of(:( uses_area() = area + 1 ), :( shadows_area(area) = area ), :( indirect() = uses_area() ))
    mentions_area(expr) = CI.calc_mentions(CI.calc_compile(expr, ENV_DEFS, defs), (:area, ))
    @bp_check(mentions_area(:( area * 2 )))
    @bp_check(!mentions_area(:( scale * 2 )))
    @bp_check(!mentions_area(:( false ? area : 1 ))) # Folded away while compiling
    @bp_check(mentions_area(:( 1 < area <= 3 )))
    @bp_check(mentions_area(:( indirect() )))
    @bp_check(!mentions_area(:( shadows_area(3) )))  # The parameter hides the input
    @bp_check(mentions_area(:( shadows_area(area) ))) # ...but the argument is the caller's
    @bp_check(mentions_area(:( grid_size(1) > 0 ? scale : area )))
end

# Calculations compare by the user functions they call.
let defs = defs_of("f() = scale", "g() = f() + 10", "unused() = 3", "f() = f() * area"),
    program_f = CI.calc_compile(:( f() ), ENV_DEFS, defs)
    @bp_check(program_f == CI.calc_compile(:( f() ), ENV_DEFS, defs[[ 1, 4 ]]))
    @bp_check(program_f != CI.calc_compile(:( f() ), ENV_DEFS, defs[1:2]))
end

# Everything about a call is checked when compiling.
check_defs_fail(:( nope(1) ), DEFS)
check_defs_fail(:( half(1, 2) ), DEFS)
check_defs_fail(:( broken() ), defs_of("broken() = missing_name"))
check_defs_fail(:( wants_len() ), defs_of("wants_len() = len")) # Not in this environment
check_defs_fail(:( bad_axis() ), defs_of("bad_axis() = grid_size(0 / 0)"); grid_size = (1, 2)) # Fails when it runs
check_calc_fails(:( half(1) ), ENV_GRID) # No user functions
# User functions can't share a name with the environment's functions, even unused ones.
check_defs_fail(:( 1 ), defs_of("grid_size_max() = 1"))
# Character literals work in user functions' bodies, using the caller's environment.
@bp_check(CI.calc_evaluate(CI.calc_compile(:( white() ), CI.CalcEnvironment(chars = Dict('w' => 1)),
                                           defs_of("white() = 'w'")),
                           PRNG(1)) === 1)


#################
# Precompiled

# Most of `CalcPrecompiled`'s behavior is checked against the interpreter by the helpers above.
# Errors are passed to the handler, whose result must be a number.
let program = CI.calc_compile(:( div(area, 0) ), ENV_GRID)
    @bp_check(CI.calc_evaluate(CI.calc_precompile(program), PRNG(1), (area = 3, ); on_error = e -> -1) === -1)
    @bp_check(CI.calc_evaluate(CI.calc_precompile(program), PRNG(1); on_error = e -> -1) === -1) # Missing input
    @bp_check(calc_result(() -> CI.calc_evaluate(CI.calc_precompile(program), PRNG(1), (area = 3, );
                                                 on_error = e -> "oops"))
                === :error)
end
# Calculations which differ only in their numbers share compiled code.
@bp_check(typeof(CI.calc_precompile(CI.calc_compile(:( area * 2 + 1.5 ), ENV_GRID))) ==
            typeof(CI.calc_precompile(CI.calc_compile(:( area * 7 + 0.5 ), ENV_GRID))))


#########
# Batches

# A batch behaves exactly like evaluating each element in turn, including failures (first and last here)
#   and the use of the RNG.
let program = CI.calc_compile(:( div(area * 10, scale) + (1:6) ), ENV_GRID)
    batch_inputs = [ (area = i, scale = (i % 3), batch_i = i) for i in 0:9 ]
    for calculation in (program, CI.calc_precompile(program))
        rng_each = PRNG(0x1234)
        n_errors_each = Ref(0)
        expected_results = [ CI.calc_evaluate(calculation, rng_each, inputs;
                                              on_error = e -> (n_errors_each[] += 1; -1))
                             for inputs in batch_inputs ]

        rng_batch = PRNG(0x1234)
        n_errors_batch = Ref(0)
        batch_is = Int[ ]
        batch_results = Any[ ]
        CI.calc_evaluate_each(calculation, rng_batch, batch_inputs;
                              on_error = e -> (n_errors_batch[] += 1; -1)) do inputs, result
            push!(batch_is, inputs.batch_i)
            push!(batch_results, result)
        end

        @bp_check(batch_is == 0:9, calculation, ": ", batch_is)
        @bp_check(all(batch_results .=== expected_results),
                  calculation, ": ", batch_results, " vs ", expected_results)
        @bp_check(n_errors_batch[] == n_errors_each[] == 4, calculation)
        @bp_check(rand(rng_batch, UInt64) == rand(rng_each, UInt64), calculation)
    end
end
# Each element can have its own context.
let env = CI.CalcEnvironment(inputs = (:i, ),
                             functions = (at = CI.CalcFunction((c, j) -> c[j], 1; needs_context = true), ))
    program = CI.calc_compile(:( at(i) + i ), env)
    for calculation in (program, CI.calc_precompile(program))
        results = Any[ ]
        CI.calc_evaluate_each(calculation, PRNG(1), [ (i = i, ) for i in 1:3 ];
                              context_each = inputs -> ntuple(j -> (10 * inputs.i) + j, 3)) do inputs, result
            push!(results, result)
        end
        @bp_check(results == [ 12, 24, 36 ], calculation, ": ", results)
    end
end
# Errors from `on_result` are never blamed on the calculation,
#   whether or not they're the kind which a precompiled calculation's function calls could throw,
#   and whether or not they follow a failed evaluation.
let program = CI.calc_compile(:( div(area, scale) + 0.5 ), ENV_GRID)
    for calculation in (program, CI.calc_precompile(program))
        for batch_inputs in ([ (area = 1, scale = 1) ], [ (area = 1, scale = 0) ])
            n_errors = Ref(0)
            try
                CI.calc_evaluate_each(calculation, PRNG(1), batch_inputs;
                                      on_error = e -> (n_errors[] += 1; -1)) do inputs, result
                    Int8(result * 1000)
                end
                error("Should have failed: ", calculation, " with ", batch_inputs)
            catch e
                @bp_check(e isa InexactError, calculation, " with ", batch_inputs, ": ", e)
            end
            @bp_check(n_errors[] == ((batch_inputs[1].scale == 0) ? 1 : 0), calculation, " with ", batch_inputs)
        end
    end
end

println("calc_interpreter tests passed")

end)()
