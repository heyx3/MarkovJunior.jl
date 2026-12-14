"
A small calculator language: a subset of Julia expressions,
  checked and compiled once, then evaluated any number of times without invoking Julia's compiler.
It's a plain number-cruncher; everything specific to its user is injected through a `CalcEnvironment`.

*(maintained mostly by Claude because I didn't want to handle a whole calculator parser+evaluator myself)*

Values are `Bool`, `Int`, or `Float64` (see `CalcValue`), with Julia's own arithmetic rules
  (e.g. `7/2 == 3.5` while `7÷2 == 3`).

Supported syntax:
* Number and `Bool` literals
* Named constants, either built-in (like `pi`) or injected by the user
* Character literals like `'b'`, if the user gives each one a value (see `CalcEnvironment`)
* Named inputs, whose values are given each time the calculation is evaluated
* Function calls, either built-in (like `clamp` and `sqrt`) or injected by the user.
  `floor`, `ceil`, `round`, and `trunc` also accept `Int` as their first argument, like in Julia.
* Named 1D arrays given each time the calculation is evaluated.
  An array called `a` offers the functions `a(i)`, `a_min()`, `a_max()`, `a_min_axis()`, `a_max_axis()`,
    `a_sum()`, `a_prod()`, `a_average()`, `a_median()`, and `a_len()`.
* Comparisons, including chains like `0 < x <= 1`
* `!`, `&&`, `||`, `a ? b : c`, and `if`/`elseif`/`else` (which must have an `else`)
* `switch(value, key => result, ..., default)`, which gives the result of the first key equal to the value,
    or the default if none are. Keys can be any expression, not just constants,
    and are only evaluated until one matches; only that case's result is evaluated.
  `switch` is reserved for this and isn't a normal function.
* `snap_gradient(t, first_value, stop => value, ...)`, a stepped (nearest-sampled) gradient:
    the value of the last stop that `t` reaches (`t >= stop`), or `first_value` if it reaches none.
  Stops should be in increasing order. Only the chosen value is evaluated.
  `snap_gradient` is reserved for this and isn't a normal function.
* Random intervals `a:b`, which pick a random value from `a` to `b` (inclusive) every time they're evaluated.
  Two `Int`s pick an `Int`, while any other pair of numbers picks a `Float64` (so `0.5:2` is a `Float64` interval).
  `false:true` flips a coin, and `Bool`s can't be mixed with numbers. The ends may come in either order.
* Curved random intervals `curve(a:b, p)`, which lean toward `a` when `p > 1` and toward `b` when `p < 1`.
  A uniform `t` from 0 to 1 is raised to the power `p`, then mapped from `a` to `b`
    (for `Int` and `Bool` intervals, into equal-sized bins starting from `a`).
  The first argument must be written as an interval; `curve` is reserved for this and isn't a normal function.
* User functions (`CalcMacro`), from an ordered list of definitions given when compiling (see `CalcDefs`).

Compile with `calc_compile(expr, env[, defs])`,
  then evaluate with `calc_evaluate(program, rng[, inputs]; on_error, context)`,
  or evaluate it for many inputs in a row with `calc_evaluate_each()`.
For a calculation evaluated very many times (e.g. once per pixel), `calc_precompile()` turns it into
  specialized Julia code: far faster to evaluate, at the cost of up-front JIT work
  (see `CalcPrecompiled`).

Printing a `CalcProgram` gives source which behaves the same, but isn't necessarily the original text.
"
module CalcInterpreter

using Random, Statistics, PrecompileTools
using MacroTools: @capture
# Results must be identical on every machine, so math functions come from here rather than Base.
using ..DeterministicMath

export CalcValue, CalcError,
       CalcFunction, CalcEnvironment, CalcProgram,
       CalcMacro, CalcDefs, calc_macro_parse, calc_macro_expr,
       calc_compile, calc_evaluate, calc_evaluate_each, calc_throw,
       calc_is_constant, calc_constant_value, calc_mentions, calc_used_defs,
       CalcPrecompiled, calc_precompile


#########################
#  Values and errors

"The types of value that a calculation works with"
const CalcValue = Union{Bool, Int, Float64}

"An error in a calculation, either while compiling it or while evaluating it"
struct CalcError <: Exception
    msg::String
end
Base.showerror(io::IO, e::CalcError) = print(io, "CalcError: ", e.msg)

calc_error(msg...) = throw(CalcError(string(msg...)))

"Converts a Julia number into a `CalcValue`, or throws a `CalcError`"
to_calc_value(x::Bool, context = nothing)::CalcValue = x
to_calc_value(x::Integer, context = nothing)::CalcValue = if typemin(Int) <= x <= typemax(Int)
    convert(Int, x)
else
    calc_error("Integer `", x, "` is too large", context_suffix(context))
end
to_calc_value(x::Union{AbstractFloat, AbstractIrrational}, context = nothing)::CalcValue = convert(Float64, x)
to_calc_value(x, context = nothing)::CalcValue = calc_error(
    "Calculations only work with Bool, Int, and Float64 values; got a ", typeof(x), " (`", x, "`)",
    context_suffix(context)
)

context_suffix(::Nothing) = ""
context_suffix(context) = string(", from ", context)

"Converts a Julia array or tuple into a vector of `CalcValue`, or throws a `CalcError`"
to_calc_array(x::Union{AbstractVector, Tuple}, name::Symbol)::Vector{CalcValue} =
    CalcValue[ to_calc_value(element, "array `$name`") for element in x ]
to_calc_array(x, name::Symbol) = calc_error("Input `", name, "` should be a 1D array or tuple; got a ", typeof(x))


###############
#  Functions

const VARIADIC = typemax(Int)

"
A Julia function made available to calculations.
`n_args` is the allowed range for the number of arguments, checked while compiling.

The function should be pure (always giving the same output for the same inputs),
  because calls with constant arguments are evaluated once while compiling.
It should return a number (see `CalcValue`), and is allowed to throw common math errors
  like `DomainError` or `DivideError` (or call `error()`), which become a `CalcError`.

If `needs_context` is true, it's called as `f(context, args...)`,
  with the context given to `calc_evaluate()` (e.g. to read some outside state).
Such calls are never evaluated while compiling.
"
struct CalcFunction
    f::Any
    n_args::UnitRange{Int}
    needs_context::Bool
end
CalcFunction(f, n_args::UnitRange{Int}; needs_context::Bool = false) = CalcFunction(f, n_args, needs_context)
CalcFunction(f, n_args::Integer; kw...) = CalcFunction(f, n_args:n_args; kw...)
CalcFunction(f, min_args::Integer, max_args::Integer; kw...) = CalcFunction(f, min_args:max_args; kw...)
"Without an argument count, the function accepts any number of arguments (checked only when it's called)"
CalcFunction(f; kw...) = CalcFunction(f, 0:VARIADIC; kw...)

"The errors which a function called by a calculation may throw, which become a `CalcError`"
const CalcFunctionErrors = Union{DomainError, DivideError, InexactError, OverflowError,
                                 ArgumentError, BoundsError, MethodError, ErrorException}

"Calls a function from inside a calculation, turning its common errors into `CalcError`"
function call_calc_function(func::CalcFunction, name::Symbol, context, args::CalcValue...)::CalcValue
    result = try
        func.needs_context ? func.f(context, args...) : func.f(args...)
    catch e
        if e isa CalcFunctionErrors
            calc_error("`", name, "(", join(args, ", "), ")` failed: ", sprint(showerror, e))
        else
            rethrow()
        end
    end
    return to_calc_value(result, "function `$name`")
end

lerp(a, b, t) = a + ((b - a) * t)
inv_lerp(a, b, x) = (x - a) / (b - a)
"`log(x)`, or `log(b, x)` for a logarithm with base `b`, like Base"
det_log_any_base(x) = det_log(x)
det_log_any_base(b, x) = det_log(x) / det_log(b)

const BUILTIN_FUNCTIONS = Dict{Symbol, CalcFunction}(
    # Arithmetic:
    :+ => CalcFunction(+, 1, VARIADIC),
    :- => CalcFunction(-, 1, 2),
    :* => CalcFunction(*, 2, VARIADIC),
    :/ => CalcFunction(/, 2),
    :^ => CalcFunction(det_pow, 2),
    :÷ => CalcFunction(div, 2),
    :% => CalcFunction(rem, 2),
    :div => CalcFunction(div, 2),
    :rem => CalcFunction(rem, 2),
    :mod => CalcFunction(mod, 2),
    :fld => CalcFunction(fld, 2),
    :cld => CalcFunction(cld, 2),
    :abs => CalcFunction(abs, 1),
    :sign => CalcFunction(sign, 1),
    :min => CalcFunction(min, 1, VARIADIC),
    :max => CalcFunction(max, 1, VARIADIC),
    :clamp => CalcFunction(clamp, 3),
    :lerp => CalcFunction(lerp, 3),
    :inv_lerp => CalcFunction(inv_lerp, 3),

    # Rounding and conversion:
    :floor => CalcFunction(floor, 1),
    :ceil => CalcFunction(ceil, 1),
    :round => CalcFunction(round, 1),
    :trunc => CalcFunction(trunc, 1),
    :Int => CalcFunction(Int, 1),
    :Float64 => CalcFunction(Float64, 1),
    :float => CalcFunction(float, 1),
    :iseven => CalcFunction(iseven, 1),
    :isodd => CalcFunction(isodd, 1),

    # Powers, logarithms, and trigonometry.
    # These come from `DeterministicMath`, as Base's versions can differ between machines in the last bit.
    # `sqrt` is exactly rounded by IEEE 754, so Base's is already deterministic.
    :sqrt => CalcFunction(sqrt, 1),
    :√ => CalcFunction(sqrt, 1),
    :exp => CalcFunction(det_exp, 1),
    :exp2 => CalcFunction(det_exp2, 1),
    :log => CalcFunction(det_log_any_base, 1, 2),
    :log2 => CalcFunction(det_log2, 1),
    :log10 => CalcFunction(det_log10, 1),
    # Angles are in degrees, or in full turns for the `T` versions (which have a period of 1, like a `lerp` `t`).
    :sin => CalcFunction(det_sind, 1),
    :cos => CalcFunction(det_cosd, 1),
    :tan => CalcFunction(det_tand, 1),
    :sinT => CalcFunction(det_sin_turns, 1),
    :cosT => CalcFunction(det_cos_turns, 1),

    # Noise, as `perlin(seed, x, y, ...)` in any number of dimensions:
    :perlin => CalcFunction(det_perlin, 2, VARIADIC),

    # Bitwise, on Ints (or on Bools, as logic which doesn't short-circuit):
    :& => CalcFunction(&, 2),
    :| => CalcFunction(|, 2),
    :xor => CalcFunction(xor, 2),
    :⊻ => CalcFunction(xor, 2),
    :~ => CalcFunction(~, 1),
    :<< => CalcFunction(<<, 2),
    :>> => CalcFunction(>>, 2),
    :>>> => CalcFunction(>>>, 2),

    # Logic and comparison:
    :! => CalcFunction(!, 1),
    :(==) => CalcFunction(==, 2),
    :!= => CalcFunction(!=, 2),
    :≠ => CalcFunction(!=, 2),
    :< => CalcFunction(<, 2),
    :<= => CalcFunction(<=, 2),
    :≤ => CalcFunction(<=, 2),
    :> => CalcFunction(>, 2),
    :>= => CalcFunction(>=, 2),
    :≥ => CalcFunction(>=, 2)
)

"Versions of the rounding functions which take `Int` as their first argument, like `floor(Int, x)`"
const BUILTIN_ROUNDING_TO_INT = Dict{Symbol, CalcFunction}(
    :floor => CalcFunction(x -> floor(Int, x), 1),
    :ceil => CalcFunction(x -> ceil(Int, x), 1),
    :round => CalcFunction(x -> round(Int, x), 1),
    :trunc => CalcFunction(x -> trunc(Int, x), 1)
)

"Function-call syntax with special meaning, which users can't define"
const RESERVED_FUNCTION_NAMES = Set{Symbol}([ :curve, :switch, :snap_gradient ])

const BUILTIN_CONSTANTS = Dict{Symbol, CalcValue}(
    :pi => Float64(pi),
    :π => Float64(pi),
    :ℯ => Float64(ℯ),
    :Inf => Inf
)

"
The functions offered for each named array, by their suffix.
The array `a` also offers `a(i)` to get an element.
"
const ARRAY_QUERIES = Dict{String, Any}(
    "_min" => minimum,
    "_max" => maximum,
    "_min_axis" => argmin,
    "_max_axis" => argmax,
    "_sum" => sequential_sum,
    "_prod" => sequential_prod,
    "_average" => sequential_mean,
    "_median" => median,
    "_len" => length
)


############
#  Macros

"
A user-defined function, written in the calculator language like `half(a) = a / 2`
  (constants are just functions without parameters, like `k() = 3`).

Its arguments are evaluated once, by the caller, like a normal function's
  (so with `twice(a) = a + a`, `twice(1:6)` is always even).
But its body is like a macro's: defining one needs no `CalcEnvironment`, and its body isn't checked then.
It's compiled into each calculation that calls it, in that calculation's environment
  (so the body may use that environment's inputs, arrays, and functions, as well as its own parameters).

Create one from its definition with `calc_macro_parse()`, and give it to calculations in a `CalcDefs`.
"
struct CalcMacro
    params::Vector{Symbol}
    body::Any # Normalized like a calculation's expression
end
Base.:(==)(a::CalcMacro, b::CalcMacro) = (a.params == b.params) && (a.body == b.body)
Base.hash(macro_def::CalcMacro, h::UInt) = hash(macro_def.body, hash(macro_def.params, hash(CalcMacro, h)))

"
The user functions a calculation can call, as an ordered list of `name => CalcMacro`.
A call goes to the last function in the list with that name,
  except within a function's body, which only sees the functions before it in the list.
So a function can never call itself (directly or not),
  but it can call an earlier function of the same name which it replaces.
"
const CalcDefs = AbstractVector{Pair{Symbol, CalcMacro}}
const NO_CALC_DEFS = Pair{Symbol, CalcMacro}[ ] # Never modify this!

"
Parses a user function's definition, like `:( half(a) = a / 2 )` or the string `\"half(a) = a / 2\"`,
  returning `name => CalcMacro`.
Only the definition's shape is checked here; the body is checked when a calculation calling it is compiled.
Throws a `CalcError` if the definition is malformed.
"
calc_macro_parse(src::AbstractString)::Pair{Symbol, CalcMacro} = calc_macro_parse(Meta.parse(src))
function calc_macro_parse(def)::Pair{Symbol, CalcMacro}
    nameExpr = paramExprs = bodyExpr = nothing
    if !@capture(def, (nameExpr_(paramExprs__) = bodyExpr_) | (function nameExpr_(paramExprs__) bodyExpr_ end))
        calc_error("A user function is defined like `name(a, b) = a + b`; got `", def, "`")
    end

    if !isa(nameExpr, Symbol)
        calc_error("A user function's name must be a plain name; got `", nameExpr, "` in `", def, "`")
    elseif haskey(BUILTIN_FUNCTIONS, nameExpr) || (nameExpr in RESERVED_FUNCTION_NAMES) || (nameExpr == :(:))
        calc_error("`", nameExpr, "` is built into the calculator language, so it can't be a user function")
    end
    for param in paramExprs
        if !isa(param, Symbol)
            calc_error("User function `", nameExpr, "` has a parameter which isn't a plain name: `", param, "`")
        elseif count(==(param), paramExprs) > 1
            calc_error("User function `", nameExpr, "` has the parameter `", param, "` more than once")
        end
    end

    return nameExpr => CalcMacro(collect(Symbol, paramExprs), normalize_expr(bodyExpr))
end

"Gets the source of a user function's definition, which `calc_macro_parse()` turns back into the same macro"
calc_macro_expr(name::Symbol, macro_def::CalcMacro)::Expr =
    Expr(:(=), Expr(:call, name, macro_def.params...), macro_def.body)


#################
#  Environment

"
Everything a calculation can reference, on top of the language's built-ins:

* `constants`: named values which are known while compiling (e.g. `(k = 3, )`).
They may replace built-in constants like `pi`.
* `functions`: named `CalcFunction`s (or plain Julia functions with any number of arguments).
They may replace built-in functions like `clamp`.
* `inputs`: names of the values which are given each time the calculation is evaluated.
* `arrays`: names of the 1D arrays which are given each time the calculation is evaluated.
Each array also offers some generated functions (see `ARRAY_QUERIES`), whose names must not clash with anything.
* `chars`: the value of each allowed character literal (e.g. `Dict('b' => 0)`).
Other character literals are a compile error.

`constants` and `functions` can be given as a `NamedTuple`, a `Dict`, or a collection of `Pair`s;
  `chars` as a `Dict` or a collection of `Pair`s.

To extend an existing environment, pass it first (e.g. `CalcEnvironment(base; inputs = (:t, ))`):
  the new definitions are added to its own, and may replace its constants, functions, and chars.
"
struct CalcEnvironment
    constants::Dict{Symbol, CalcValue}
    functions::Dict{Symbol, CalcFunction}
    inputs::Set{Symbol}
    arrays::Set{Symbol}
    # Each generated array function, mapped to its array and query (`nothing` for element access).
    array_functions::Dict{Symbol, Tuple{Symbol, Any}}
    chars::Dict{Char, CalcValue}
end
CalcEnvironment(; kw...) = CalcEnvironment(BUILTIN_CALC_ENV; kw...)
function CalcEnvironment(base::CalcEnvironment
                         ; constants = (), functions = (), inputs = (), arrays = (), chars = ())
    all_constants = copy(base.constants)
    for (name, value) in named_pairs(constants)
        all_constants[Symbol(name)] = to_calc_value(value, "constant `$name`")
    end

    all_functions = copy(base.functions)
    for (name, f) in named_pairs(functions)
        if Symbol(name) in RESERVED_FUNCTION_NAMES
            calc_error("`", name, "` is reserved by the calculator language and can't be a user function")
        end
        all_functions[Symbol(name)] = (f isa CalcFunction) ? f : CalcFunction(f)
    end

    # Note that everything is checked again, as the new definitions may clash with the base's.
    input_set = union!(copy(base.inputs), Symbol.(inputs))
    for name in input_set
        if haskey(all_constants, name)
            calc_error("`", name, "` can't be both a constant and an input")
        end
    end

    array_set = union!(copy(base.arrays), Symbol.(arrays))
    array_functions = Dict{Symbol, Tuple{Symbol, Any}}()
    for array_name in array_set
        # The array's element access has no query, and comes first.
        for (fn_name, query) in Iterators.flatten((
            ((array_name, nothing), ),
            ((Symbol(array_name, suffix), suffix_query) for (suffix, suffix_query) in ARRAY_QUERIES)
        ))
            if haskey(all_functions, fn_name) || (fn_name in RESERVED_FUNCTION_NAMES)
                calc_error("Array `", array_name, "` offers a function `", fn_name, "`, ",
                             "which clashes with an existing function")
            elseif haskey(array_functions, fn_name)
                calc_error("Array `", array_name, "` offers a function `", fn_name, "`, ",
                             "which clashes with one from array `", array_functions[fn_name][1], "`")
            end
            array_functions[fn_name] = (array_name, query)
        end
    end

    char_values = copy(base.chars)
    for (char, value) in chars
        char_values[char] = to_calc_value(value, "character `$(repr(char))`")
    end

    return CalcEnvironment(all_constants, all_functions, input_set, array_set, array_functions, char_values)
end

"The environment with nothing but the language's built-ins, which every other environment extends"
const BUILTIN_CALC_ENV = CalcEnvironment(
    BUILTIN_CONSTANTS, BUILTIN_FUNCTIONS,
    Set{Symbol}(), Set{Symbol}(), Dict{Symbol, Tuple{Symbol, Any}}(),
    Dict{Char, CalcValue}()
)

"Iterates over `name => value` pairs, from a `NamedTuple`, a `Dict`, or a collection of `Pair`s"
named_pairs(x::Union{NamedTuple, AbstractDict}) = pairs(x)
named_pairs(x) = x


###########
#  Nodes

abstract type CalcNode end

struct CalcNodeConst <: CalcNode
    value::CalcValue
end
struct CalcNodeInput <: CalcNode
    slot::Int
end
struct CalcNodeArrayElement <: CalcNode
    name::Symbol
    slot::Int
    axis::CalcNode
end
struct CalcNodeArrayQuery <: CalcNode
    name::Symbol # The generated function's name
    slot::Int
    query::Any
end
struct CalcNodeCall <: CalcNode
    name::Symbol
    f::CalcFunction
    args::Vector{CalcNode}
end
"A chain of comparisons like `a < b <= c`, which stops at the first `false`"
struct CalcNodeComparison <: CalcNode
    args::Vector{CalcNode}
    op_names::Vector{Symbol}
    ops::Vector{CalcFunction}
end
struct CalcNodeAnd <: CalcNode
    lhs::CalcNode
    rhs::CalcNode
end
struct CalcNodeOr <: CalcNode
    lhs::CalcNode
    rhs::CalcNode
end
struct CalcNodeIf <: CalcNode
    condition::CalcNode
    if_true::CalcNode
    if_false::CalcNode
end
"
Compares a value to each key in order, as `matches(value, key)`,
  then evaluates only the first matching key's result (or the default if none match).
Implements `switch()` (with `==`) and `snap_gradient()` (with `>=`, and its stops reversed).
"
struct CalcNodeSwitch <: CalcNode
    value::CalcNode
    keys::Vector{CalcNode}
    results::Vector{CalcNode}
    default::CalcNode
    match_name::Symbol
    matches::CalcFunction # From the environment
end
struct CalcNodeInterval <: CalcNode
    end_a::CalcNode
    end_b::CalcNode
end
"A random interval whose uniform sample is raised to some power, leaning toward one end"
struct CalcNodeCurvedInterval <: CalcNode
    end_a::CalcNode
    end_b::CalcNode
    power::CalcNode
end
"A parameter of a user function, read from its slot (see `CalcNodeUserCall`)"
struct CalcNodeParam <: CalcNode
    slot::Int
end
"
A call to a user function (see `CalcMacro`):
  the arguments are evaluated into the parameters' slots, then the body is evaluated.
Every call to the same user function within a calculation shares its slots and compiled body,
  which is safe because a user function can never be inside a call to itself.
"
struct CalcNodeUserCall <: CalcNode
    name::Symbol
    args::Vector{CalcNode}
    first_param_slot::Int
    body::CalcNode
end


#############
#  Program

"A compiled calculation, ready to evaluate with `calc_evaluate()`"
struct CalcProgram
    # The original expression, minus line numbers.
    expr::Any
    root::CalcNode
    # The inputs and arrays which the calculation actually uses, in the order of their slots.
    input_names::Vector{Symbol}
    array_names::Vector{Symbol}
    n_param_slots::Int

    # The user functions it calls (directly or not), in the order they were defined,
    #   along with their indices in the definitions it was compiled with.
    used_defs::Vector{Pair{Symbol, CalcMacro}}
    used_def_indices::Vector{Int}
end

# Programs are compared by their source and the user functions they call;
#   note that the same source compiled in different environments compares equal.
Base.:(==)(a::CalcProgram, b::CalcProgram) = (a.expr == b.expr) && (a.used_defs == b.used_defs)
Base.hash(program::CalcProgram, h::UInt) = hash(program.used_defs, hash(program.expr, hash(CalcProgram, h)))
# `show_unquoted()` prints source code, even for a bare literal (e.g. a `Char` keeps its quotes).
# Note that the user functions it calls aren't printed (see `calc_used_defs()`).
Base.print(io::IO, program::CalcProgram) = Base.show_unquoted(io, program.expr)
Base.show(io::IO, program::CalcProgram) = print(io, "CalcProgram(`", program, "`)")

"Whether the calculation always gives the same value (which is then available from `calc_constant_value()`)"
calc_is_constant(program::CalcProgram)::Bool = program.root isa CalcNodeConst
calc_constant_value(program::CalcProgram)::CalcValue = if calc_is_constant(program)
    program.root.value
else
    error("Calculation `", program, "` isn't constant")
end

"
Whether the calculation uses any of the given input (or array) names,
  either directly or in the body of a user function it calls.
Note that branches which were folded away while compiling don't count.
"
calc_mentions(program::CalcProgram, names)::Bool =
    any(in(names), program.input_names) || any(in(names), program.array_names)

"
Gets the user functions which the given calculations call (directly or not), in the order they were defined,
  e.g. to print them alongside the calculations.
The calculations must have been compiled with the same definitions, or with prefixes of the same definitions.
They may be `CalcProgram`s or `CalcPrecompiled`s.
"
function calc_used_defs(calculations)::Vector{Pair{Symbol, CalcMacro}}
    defs_by_index = Dict{Int, Pair{Symbol, CalcMacro}}()
    for calculation in calculations
        program = calc_program(calculation)
        for (def_index, def) in zip(program.used_def_indices, program.used_defs)
            defs_by_index[def_index] = def
        end
    end
    return Pair{Symbol, CalcMacro}[ defs_by_index[def_index] for def_index in sort!(collect(keys(defs_by_index))) ]
end


###############
#  Compiling

mutable struct CalcCompiler
    env::CalcEnvironment
    defs::CalcDefs
    input_names::Vector{Symbol}
    array_names::Vector{Symbol}

    # Within a user function's body, only the functions defined before it are visible,
    #   and its own parameters are the only ones (not its caller's).
    n_visible_defs::Int
    param_slots::Dict{Symbol, Int}

    # Each user function's first parameter slot and compiled body, by its index in `defs`.
    compiled_defs::Dict{Int, Tuple{Int, CalcNode}}
    n_param_slots::Int
end

"Gets the slot of the given input or array name, adding it if it's new"
function get_slot!(names::Vector{Symbol}, name::Symbol)::Int
    slot = findfirst(==(name), names)
    if isnothing(slot)
        push!(names, name)
        return length(names)
    else
        return slot
    end
end

"
Checks and compiles the given Julia expression (or literal) into a calculation.
Calls to user functions are resolved from `defs` (see `CalcDefs`),
  and the bodies of the ones it calls are compiled into it.
Throws a `CalcError` if it's not valid.
"
function calc_compile(expr, env::CalcEnvironment = CalcEnvironment(), defs::CalcDefs = NO_CALC_DEFS)::CalcProgram
    # A user function can't share a name with the environment's functions, which would always win.
    for (name, _) in defs
        if haskey(env.functions, name) || haskey(env.array_functions, name)
            calc_error("User function `", name, "` has the same name as a function this calculation provides")
        end
    end

    expr = normalize_expr(expr)
    compiler = CalcCompiler(env, defs, Symbol[ ], Symbol[ ],
                            length(defs), Dict{Symbol, Int}(),
                            Dict{Int, Tuple{Int, CalcNode}}(), 0)
    root = compile_node(compiler, expr)

    used_def_indices = sort!(collect(keys(compiler.compiled_defs)))
    return CalcProgram(expr, root, compiler.input_names, compiler.array_names, compiler.n_param_slots,
                       Pair{Symbol, CalcMacro}[ defs[def_index] for def_index in used_def_indices ], used_def_indices)
end

"
Copies the expression without any `LineNumberNode`s, and with single-expression blocks unwrapped,
  so that equivalent sources compare equal (e.g. `a ? b : c` and the `if` block Julia prints it as).
"
normalize_expr(x) = x
function normalize_expr(e::Expr)
    args = Any[ normalize_expr(arg) for arg in e.args if !isa(arg, LineNumberNode) ]
    return ((e.head == :block) && (length(args) == 1)) ? args[1] : Expr(e.head, args...)
end

compile_node(::CalcCompiler, x::Union{Bool, Integer, AbstractFloat}) = CalcNodeConst(to_calc_value(x))
function compile_node(compiler::CalcCompiler, name::Symbol)
    # Parameters hide the environment's constants and inputs.
    if haskey(compiler.param_slots, name)
        return CalcNodeParam(compiler.param_slots[name])
    elseif haskey(compiler.env.constants, name)
        return CalcNodeConst(compiler.env.constants[name])
    elseif name in compiler.env.inputs
        return CalcNodeInput(get_slot!(compiler.input_names, name))
    elseif haskey(compiler.env.functions, name) || haskey(compiler.env.array_functions, name)
        calc_error("`", name, "` is a function; call it like `", name, "(...)`")
    else
        calc_error("Unknown name `", name, "`")
    end
end
compile_node(compiler::CalcCompiler, c::Char) = if haskey(compiler.env.chars, c)
    CalcNodeConst(compiler.env.chars[c])
else
    calc_error("Unknown character literal ", repr(c))
end
compile_node(::CalcCompiler, x) = calc_error("Unsupported value in a calculation: `", x, "` (a ", typeof(x), ")")

function compile_node(compiler::CalcCompiler, expr::Expr)
    if expr.head == :call
        return compile_call(compiler, expr)
    elseif expr.head == :comparison
        # Args alternate between values and operators: a < b <= c.
        value_nodes = CalcNode[ compile_node(compiler, value) for value in expr.args[1:2:end] ]
        op_names = Symbol[ ]
        ops = CalcFunction[ ]
        for op_name in expr.args[2:2:end]
            if !isa(op_name, Symbol) || !haskey(compiler.env.functions, op_name) ||
               !in(2, compiler.env.functions[op_name].n_args)
            #begin
                calc_error("Unsupported comparison `", op_name, "` in `", expr, "`")
            end
            push!(op_names, op_name)
            push!(ops, compiler.env.functions[op_name])
        end
        return try_fold(CalcNodeComparison(value_nodes, op_names, ops), expr)
    elseif expr.head in (Symbol("&&"), Symbol("||"))
        @assert length(expr.args) == 2
        (lhs, rhs) = compile_node.(Ref(compiler), expr.args)
        node = (expr.head == Symbol("&&")) ? CalcNodeAnd(lhs, rhs) : CalcNodeOr(lhs, rhs)
        return try_fold(node, expr)
    elseif expr.head in (:if, :elseif)
        if length(expr.args) < 3
            calc_error("`if` needs an `else` branch, in `", expr, "`")
        end
        (condition_expr, true_expr, false_expr) = expr.args
        condition = compile_node(compiler, condition_expr)
        if condition isa CalcNodeConst
            # Only compile the branch that will be taken.
            return compile_node(compiler, expect_bool(condition.value, expr) ? true_expr : false_expr)
        else
            return CalcNodeIf(condition, compile_node(compiler, true_expr), compile_node(compiler, false_expr))
        end
    elseif expr.head == :block
        if length(expr.args) != 1
            calc_error("A block in a calculation must contain exactly one expression; got `", expr, "`")
        end
        return compile_node(compiler, expr.args[1])
    else
        calc_error("Unsupported syntax in a calculation (`", expr.head, "`): `", expr, "`")
    end
end

function compile_call(compiler::CalcCompiler, expr::Expr)
    (fn_name, raw_args...) = expr.args
    if !isa(fn_name, Symbol)
        calc_error("Unsupported function call in a calculation: `", expr, "`")
    elseif any(arg -> Base.isexpr(arg, (:parameters, :kw)), raw_args)
        calc_error("Keyword arguments aren't supported in a calculation: `", expr, "`")
    elseif any(arg -> Base.isexpr(arg, Symbol("...")), raw_args)
        calc_error("Splatting isn't supported in a calculation: `", expr, "`")
    end

    # Random interval:
    if fn_name == :(:)
        if length(raw_args) != 2
            calc_error("Random intervals must be `a:b` (no step size), got `", expr, "`")
        end
        (end_a, end_b) = compile_node.(Ref(compiler), raw_args)
        if (end_a isa CalcNodeConst) && (end_b isa CalcNodeConst)
            check_interval_types(end_a.value, end_b.value)
        end
        return CalcNodeInterval(end_a, end_b)
    end

    # Curved random interval:
    if fn_name == :curve
        intervalExpr = nothing
        powerExpr = nothing
        if !@capture(expr, curve(intervalExpr_, powerExpr_)) || !@capture(intervalExpr, _:_)
            calc_error("Expected `curve(a:b, power)`, got `", expr, "`")
        end
        interval = compile_node(compiler, intervalExpr)::CalcNodeInterval
        power = compile_node(compiler, powerExpr)
        if power isa CalcNodeConst
            check_curve_power(power.value)
        end
        return CalcNodeCurvedInterval(interval.end_a, interval.end_b, power)
    end

    # `switch()` and `snap_gradient()`, which both compare a value to each key in order
    #   and only evaluate the result of the first key that matches (or else the default):
    if fn_name in (:switch, :snap_gradient)
        is_case(arg) = @capture(arg, _ => _)
        # Note that the patterns match any function name (`_`),
        #   because the underscore in `snap_gradient` means something to `@capture`.
        valueExpr = defaultExpr = caseExprs = stopExprs = nothing
        if fn_name == :switch
            if !@capture(expr, _(valueExpr_, caseExprs__, defaultExpr_))
                calc_error("Expected `switch(value, key => result, ..., default)`, got `", expr, "`")
            elseif !all(is_case, caseExprs)
                calc_error("Each `switch` argument between the value and the default must be `key => result`, ",
                           "in `", expr, "`")
            elseif is_case(defaultExpr)
                calc_error("`switch` needs a default value as its last argument, in `", expr, "`")
            end
            match_name = :(==)
            case_exprs = caseExprs
        else
            # The starting value is the default, used when `t` reaches no stop.
            if !@capture(expr, _(valueExpr_, defaultExpr_, stopExprs__))
                calc_error("Expected `snap_gradient(t, first_value, stop => value, ...)`, got `", expr, "`")
            elseif is_case(defaultExpr)
                calc_error("`snap_gradient` needs a starting value before its stops, in `", expr, "`")
            elseif !all(is_case, stopExprs)
                calc_error("Each `snap_gradient` argument after the starting value must be `stop => value`, ",
                           "in `", expr, "`")
            end
            match_name = :(>=)
            # The last stop that `t` reaches wins, so check them from the end.
            case_exprs = reverse(stopExprs)
        end

        matches = compiler.env.functions[match_name]
        value_node = compile_node(compiler, valueExpr)
        key_nodes = CalcNode[ ]
        result_nodes = CalcNode[ ]
        for case_expr in case_exprs
            keyExpr = resultExpr = nothing
            @capture(case_expr, keyExpr_ => resultExpr_)
            key_node = compile_node(compiler, keyExpr)
            # While every earlier case was decided, a constant key with a constant value is decided now,
            #   like a constant `if` condition: only the taken result is compiled.
            if isempty(key_nodes) && (value_node isa CalcNodeConst) && (key_node isa CalcNodeConst) &&
               !matches.needs_context
            #begin
                if expect_bool(call_calc_function(matches, match_name, nothing, value_node.value, key_node.value),
                               expr)
                #begin
                    return compile_node(compiler, resultExpr)
                else
                    continue
                end
            end
            push!(key_nodes, key_node)
            push!(result_nodes, compile_node(compiler, resultExpr))
        end
        default_node = compile_node(compiler, defaultExpr)

        if isempty(key_nodes)
            return default_node
        else
            return CalcNodeSwitch(value_node, key_nodes, result_nodes, default_node, match_name, matches)
        end
    end

    # Rounding to Int, e.g. `floor(Int, x)`:
    if haskey(BUILTIN_ROUNDING_TO_INT, fn_name) && (length(raw_args) == 2) && (raw_args[1] == :Int) &&
       (compiler.env.functions[fn_name] === BUILTIN_FUNCTIONS[fn_name])
    #begin
        value_node = compile_node(compiler, raw_args[2])
        return try_fold(CalcNodeCall(fn_name, BUILTIN_ROUNDING_TO_INT[fn_name], [ value_node ]), expr)
    end

    # Array functions:
    if haskey(compiler.env.array_functions, fn_name)
        (array_name, query) = compiler.env.array_functions[fn_name]
        slot = get_slot!(compiler.array_names, array_name)
        if isnothing(query)
            if length(raw_args) != 1
                calc_error("`", fn_name, "(axis)` takes 1 argument; got `", expr, "`")
            end
            return CalcNodeArrayElement(fn_name, slot, compile_node(compiler, raw_args[1]))
        else
            if !isempty(raw_args)
                calc_error("`", fn_name, "()` takes no arguments; got `", expr, "`")
            end
            return CalcNodeArrayQuery(fn_name, slot, query)
        end
    end

    # Normal functions:
    if haskey(compiler.env.functions, fn_name)
        func = compiler.env.functions[fn_name]
        if !in(length(raw_args), func.n_args)
            n_args_description = if first(func.n_args) == last(func.n_args)
                string(first(func.n_args))
            elseif last(func.n_args) == VARIADIC
                string(first(func.n_args), " or more")
            else
                string(first(func.n_args), " to ", last(func.n_args))
            end
            calc_error("`", fn_name, "` takes ", n_args_description, " arguments; got `", expr, "`")
        end
        return try_fold(CalcNodeCall(fn_name, func, CalcNode[ compile_node(compiler, arg) for arg in raw_args ]),
                        expr)
    end

    # User functions:
    def_index = findlast(def -> (def.first == fn_name), @view compiler.defs[1:compiler.n_visible_defs])
    if isnothing(def_index)
        calc_error("Unknown function `", fn_name, "`")
    end
    macro_def = compiler.defs[def_index].second
    if length(raw_args) != length(macro_def.params)
        calc_error("User function `", fn_name, "` takes ", length(macro_def.params), " arguments; ",
                   "got `", expr, "`")
    end
    # The arguments belong to the caller, so they're compiled with the caller's parameters.
    arg_nodes = CalcNode[ compile_node(compiler, arg) for arg in raw_args ]
    # Compile the body, if this calculation hasn't already.
    if !haskey(compiler.compiled_defs, def_index)
        first_param_slot = compiler.n_param_slots + 1
        compiler.n_param_slots += length(macro_def.params)

        caller_n_visible_defs = compiler.n_visible_defs
        caller_param_slots = compiler.param_slots
        compiler.n_visible_defs = def_index - 1
        compiler.param_slots = Dict{Symbol, Int}(
            param => (first_param_slot + param_i - 1) for (param_i, param) in enumerate(macro_def.params)
        )
        body = try
            compile_node(compiler, macro_def.body)
        catch e
            if e isa CalcError
                calc_error("In user function `", fn_name, "`: ", e.msg)
            else
                rethrow()
            end
        finally
            compiler.n_visible_defs = caller_n_visible_defs
            compiler.param_slots = caller_param_slots
        end

        compiler.compiled_defs[def_index] = (first_param_slot, body)
    end
    (first_param_slot, body) = compiler.compiled_defs[def_index]

    # A body which always gives the same value can replace the call,
    #   unless the arguments still need to be evaluated (for their randomness or errors).
    if (body isa CalcNodeConst) && all(arg -> arg isa CalcNodeConst, arg_nodes)
        return body
    else
        return CalcNodeUserCall(fn_name, arg_nodes, first_param_slot, body)
    end
end

children(node::CalcNodeCall) = node.args
children(node::CalcNodeComparison) = node.args
children(node::Union{CalcNodeAnd, CalcNodeOr}) = (node.lhs, node.rhs)

"Whether the node itself calls a function which needs the evaluation's context, so it can't be folded"
needs_context(node::CalcNodeCall) = node.f.needs_context
needs_context(node::CalcNodeComparison) = any(op -> op.needs_context, node.ops)
needs_context(::CalcNode) = false

"
If all the node's children are constant, evaluates it now and returns a constant node.
If the evaluation fails, the node is kept as-is, so the error only happens if it's actually evaluated
  (e.g. in an `if` branch that's never taken).
"
function try_fold(node::CalcNode, expr)::CalcNode
    if all(child -> child isa CalcNodeConst, children(node)) && !needs_context(node)
        try
            return CalcNodeConst(eval_node(node, nothing))
        catch e
            if !isa(e, CalcError)
                rethrow()
            end
        end
    end
    return node
end


##################
#  Interpreting

# Deliberately not specialized on the RNG type, so that the precompiled evaluator works for any RNG.
struct CalcEvalState
    rng::AbstractRNG
    context::Any # Given to functions which need it (see `CalcFunction`)
    input_values_by_slot::Vector{CalcValue}
    array_values_by_slot::Vector{Vector{CalcValue}}
    param_values_by_slot::Vector{CalcValue}
end

"Evaluates the calculation without handling its errors (see `calc_evaluate()`)"
function evaluate_unchecked(program::CalcProgram, rng::AbstractRNG, inputs::NamedTuple, context)::CalcValue
    if program.root isa CalcNodeConst
        return program.root.value
    end

    function get_given(name)
        if !haskey(inputs, name)
            calc_error("Missing input `", name, "`")
        end
        return inputs[name]
    end
    state = CalcEvalState(
        rng, context,
        CalcValue[ to_calc_value(get_given(name), "input `$name`") for name in program.input_names ],
        Vector{CalcValue}[ to_calc_array(get_given(name), name) for name in program.array_names ],
        Vector{CalcValue}(undef, program.n_param_slots)
    )
    return eval_node(program.root, state)
end
"The message of an error thrown by `evaluate_unchecked()`, or `nothing` if the calculation isn't to blame"
calc_failure_message(::CalcProgram, e)::Union{String, Nothing} = (e isa CalcError) ? e.msg : nothing

function expect_bool(value::CalcValue, context)::Bool
    if !isa(value, Bool)
        calc_error("Expected true or false, got `", value, "`, in `", context, "`")
    end
    return value
end

eval_node(node::CalcNodeConst, state)::CalcValue = node.value
eval_node(node::CalcNodeInput, state::CalcEvalState)::CalcValue = state.input_values_by_slot[node.slot]
eval_node(node::CalcNodeArrayElement, state::CalcEvalState)::CalcValue =
    array_element(state.array_values_by_slot[node.slot], eval_node(node.axis, state), node.name)
eval_node(node::CalcNodeArrayQuery, state::CalcEvalState)::CalcValue =
    array_query(state.array_values_by_slot[node.slot], node.query, node.name)

# Array access, shared with `CalcPrecompiled`:
function array_element(array, axis::CalcValue, fn_name::Symbol)::CalcValue
    if !isa(axis, Int)
        calc_error("`", fn_name, "(axis)` needs an Int axis; got `", axis, "`")
    elseif !in(axis, 1:length(array))
        calc_error("`", fn_name, "(", axis, ")` is out of range; the array has ", length(array), " elements")
    end
    return array[axis]
end
function array_query(array, query, fn_name::Symbol)::CalcValue
    if isempty(array)
        calc_error("`", fn_name, "()` can't be used on an empty array")
    end
    return to_calc_value(query(array), "function `$fn_name`")
end
# While folding constants there's no state, and so no context.
eval_context(::Nothing) = nothing
eval_context(state::CalcEvalState) = state.context

function eval_node(node::CalcNodeCall, state)::CalcValue
    # Avoid allocating for the common argument counts.
    args = node.args
    context = eval_context(state)
    if length(args) == 1
        return call_calc_function(node.f, node.name, context, eval_node(args[1], state))
    elseif length(args) == 2
        return call_calc_function(node.f, node.name, context, eval_node(args[1], state), eval_node(args[2], state))
    elseif length(args) == 3
        return call_calc_function(node.f, node.name, context, eval_node(args[1], state), eval_node(args[2], state),
                                                              eval_node(args[3], state))
    else
        return call_calc_function(node.f, node.name, context, (eval_node(arg, state) for arg in args)...)
    end
end
function eval_node(node::CalcNodeComparison, state)::CalcValue
    value_lhs = eval_node(node.args[1], state)
    for op_i in 1:length(node.ops)
        value_rhs = eval_node(node.args[op_i + 1], state)
        result = call_calc_function(node.ops[op_i], node.op_names[op_i], eval_context(state), value_lhs, value_rhs)
        if !expect_bool(result, node.op_names[op_i])
            return false
        end
        value_lhs = value_rhs
    end
    return true
end
eval_node(node::CalcNodeAnd, state)::CalcValue = expect_bool(eval_node(node.lhs, state), "&&") &&
                                                 expect_bool(eval_node(node.rhs, state), "&&")
eval_node(node::CalcNodeOr, state)::CalcValue = expect_bool(eval_node(node.lhs, state), "||") ||
                                                expect_bool(eval_node(node.rhs, state), "||")
eval_node(node::CalcNodeIf, state)::CalcValue = if expect_bool(eval_node(node.condition, state), "if")
    eval_node(node.if_true, state)
else
    eval_node(node.if_false, state)
end
function eval_node(node::CalcNodeSwitch, state)::CalcValue
    value = eval_node(node.value, state)
    for (key, result) in zip(node.keys, node.results)
        if expect_bool(call_calc_function(node.matches, node.match_name, eval_context(state),
                                          value, eval_node(key, state)),
                       node.match_name)
            return eval_node(result, state)
        end
    end
    return eval_node(node.default, state)
end
eval_node(node::CalcNodeInterval, state::CalcEvalState)::CalcValue =
    sample_interval(eval_node(node.end_a, state), eval_node(node.end_b, state), state.rng)

"Numbers which aren't `Bool`; an interval mixing `Int` and `Float64` is a `Float64` interval"
const CalcNumber = Union{Int, Float64}

check_interval_types(a::CalcNumber, b::CalcNumber) = nothing
check_interval_types(a::Bool, b::Bool) = nothing
check_interval_types(a, b) = calc_error(
    "A random interval can't mix `Bool` with numbers; ",
    "got `", a, "` (", typeof(a), ") and `", b, "` (", typeof(b), ")"
)

"Picks a random value between `a` and `b` inclusive, in either order"
sample_interval(a::Int, b::Int, rng::AbstractRNG)::Int = rand(rng, min(a, b):max(a, b))
function sample_interval(a::Float64, b::Float64, rng::AbstractRNG)::Float64
    (lowest, highest) = minmax(a, b)
    return lowest + ((highest - lowest) * rand(rng, Float64))
end
sample_interval(a::CalcNumber, b::CalcNumber, rng::AbstractRNG)::Float64 =
    sample_interval(convert(Float64, a), convert(Float64, b), rng)
sample_interval(a::Bool, b::Bool, rng::AbstractRNG)::Bool = (a == b) ? a : rand(rng, Bool)
function sample_interval(a, b, rng)
    check_interval_types(a, b)
    error("Unhandled: ", typeof(a))
end

function eval_node(node::CalcNodeCurvedInterval, state::CalcEvalState)::CalcValue
    end_a = eval_node(node.end_a, state)
    end_b = eval_node(node.end_b, state)
    return sample_curved_interval(end_a, end_b, eval_node(node.power, state), state.rng)
end
"Picks a random value from `a` to `b` which leans toward one end (see `curve()` in the calculator language)"
function sample_curved_interval(end_a::CalcValue, end_b::CalcValue, power::CalcValue, rng::AbstractRNG)::CalcValue
    check_interval_types(end_a, end_b)
    power_f = check_curve_power(power)
    return sample_curved(end_a, end_b, det_pow(rand(rng, Float64), power_f))
end

eval_node(node::CalcNodeParam, state::CalcEvalState)::CalcValue = state.param_values_by_slot[node.slot]
function eval_node(node::CalcNodeUserCall, state::CalcEvalState)::CalcValue
    # Every argument is evaluated before any parameter is set,
    #   because an argument may call the same function (which shares these slots).
    args = node.args
    if length(args) == 1
        state.param_values_by_slot[node.first_param_slot] = eval_node(args[1], state)
    elseif length(args) > 1
        arg_values = CalcValue[ eval_node(arg, state) for arg in args ]
        copyto!(state.param_values_by_slot, node.first_param_slot, arg_values, 1, length(arg_values))
    end

    try
        return eval_node(node.body, state)
    catch e
        if !isa(e, CalcError)
            rethrow()
        end
        calc_error("In user function `", node.name, "`: ", e.msg)
    end
end

function check_curve_power(power::CalcValue)::Float64
    if (power isa Bool) || !(power > 0)
        calc_error("The power of a curved interval must be a number above 0; got `", power, "`")
    end
    return convert(Float64, power)
end

"Maps `t` (from 0 to 1) onto the interval, going from `a` toward `b`"
sample_curved(a::Float64, b::Float64, t::Float64)::Float64 = lerp(a, b, t)
sample_curved(a::CalcNumber, b::CalcNumber, t::Float64)::Float64 =
    sample_curved(convert(Float64, a), convert(Float64, b), t)
function sample_curved(a::Int, b::Int, t::Float64)::Int
    # Split into equal bins, one per value, starting from `a`.
    n_values = abs(b - a) + 1
    bin_i = min(floor(Int, t * n_values), n_values - 1)
    return a + (bin_i * sign(b - a))
end
sample_curved(a::Bool, b::Bool, t::Float64)::Bool = Bool(sample_curved(Int(a), Int(b), t))


#################
#  Precompiled

"
A calculation turned into specialized Julia code, for when it's evaluated very many times (e.g. once per pixel).
Make one with `calc_precompile()`, then evaluate it like a `CalcProgram`.
Its results, including its use of the RNG, are identical to evaluating the original `CalcProgram`.

The calculation's structure is encoded as the type parameter `TTree`, a nested tuple of `Symbol`s and `Int`s,
  which a `@generated` function turns into code; so each distinct structure costs one run of Julia's compiler
  (on the order of 10-100 ms), the first time it's evaluated with a given set of input types.
Its literal values live in the `consts` field rather than the type,
  so calculations differing only in their numbers share compiled code.

Differences from evaluating the `CalcProgram`:
* Error messages are less detailed (`calc_evaluate()` still passes them to `on_error`).
* Array inputs which aren't a tuple or a `Vector` of `Bool`, `Int`, or `Float64`
    (e.g. a `Vector{Float32}` or a B+ `Vec`) are copied every evaluation, so prefer those types.

Note that the tree is only ever read with `getfield()`/`nfields()` inside `@nospecialize` functions:
  dispatching on (or iterating) the tree's tuples would make Julia compile code for every subtree's type,
  which gets extremely slow even for modest calculations.
"
struct CalcPrecompiled{TTree, TConsts<:Tuple, TFuncs<:Tuple}
    program::CalcProgram
    consts::TConsts
    funcs::TFuncs # User-injected Julia functions, which can't be type parameters
end
Base.print(io::IO, precompiled::CalcPrecompiled) = print(io, precompiled.program)
Base.show(io::IO, precompiled::CalcPrecompiled) = print(io, "CalcPrecompiled(`", precompiled.program, "`)")

# Queries about the calculation are answered by its `CalcProgram`.
calc_program(program::CalcProgram) = program
calc_program(precompiled::CalcPrecompiled) = precompiled.program
calc_is_constant(precompiled::CalcPrecompiled)::Bool = calc_is_constant(precompiled.program)
calc_constant_value(precompiled::CalcPrecompiled)::CalcValue = calc_constant_value(precompiled.program)
calc_mentions(precompiled::CalcPrecompiled, names)::Bool = calc_mentions(precompiled.program, names)

struct PrecompiledEncoder
    consts::Vector{Any}
    funcs::Vector{Any}
end

"Turns a compiled calculation into specialized Julia code (see `CalcPrecompiled`)"
function calc_precompile(program::CalcProgram)::CalcPrecompiled
    encoder = PrecompiledEncoder(Any[ ], Any[ ])
    tree = (:root, (program.input_names..., ), (program.array_names..., ),
            encode_node(encoder, program, program.root))
    consts = (encoder.consts..., )
    funcs = (encoder.funcs..., )
    return CalcPrecompiled{tree, typeof(consts), typeof(funcs)}(program, consts, funcs)
end

# The tree's nodes:
#   (:root, input_names, array_names, body), where the names are those the top level uses.
#   (:const, consts_index)
#   (:input, name)
#   (:array_element, array_name, fn_name, axis)
#   (:array_query, array_name, fn_name, query_suffix)
#   (:call, fn, args...), where `fn` is one of the below.
#       (:builtin, name), (:builtin_int, name) for `BUILTIN_ROUNDING_TO_INT`, or (:injected, funcs_index, name)
#       (or `:injected_with_context` instead of `:injected`, for a function which needs the context).
#   (:comparison, (args...), (fns...))
#   (:and, lhs, rhs), (:or, lhs, rhs), (:if, condition, if_true, if_false)
#   (:switch, value, (keys...), (results...), default, match_fn)
#   (:interval, a, b), (:curve, a, b, power)
#   (:param, slot)
#   (:user_call, (args...), (param_slots...), body), with the body inlined at every call.

function encode_fn(encoder::PrecompiledEncoder, name::Symbol, func::CalcFunction)::Tuple
    if haskey(BUILTIN_FUNCTIONS, name) && (BUILTIN_FUNCTIONS[name] === func)
        return (:builtin, name)
    elseif haskey(BUILTIN_ROUNDING_TO_INT, name) && (BUILTIN_ROUNDING_TO_INT[name] === func)
        return (:builtin_int, name)
    else
        func_i = findfirst(other_f -> (other_f === func.f), encoder.funcs)
        if isnothing(func_i)
            push!(encoder.funcs, func.f)
            func_i = length(encoder.funcs)
        end
        return (func.needs_context ? :injected_with_context : :injected, func_i, name)
    end
end
encode_args(encoder::PrecompiledEncoder, program::CalcProgram, nodes)::Tuple =
    (Any[ encode_node(encoder, program, node) for node in nodes ]..., )

function encode_node(encoder::PrecompiledEncoder, ::CalcProgram, node::CalcNodeConst)::Tuple
    push!(encoder.consts, node.value)
    return (:const, length(encoder.consts))
end
encode_node(::PrecompiledEncoder, program::CalcProgram, node::CalcNodeInput)::Tuple =
    (:input, program.input_names[node.slot])
encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeArrayElement)::Tuple =
    (:array_element, program.array_names[node.slot], node.name, encode_node(encoder, program, node.axis))
encode_node(::PrecompiledEncoder, program::CalcProgram, node::CalcNodeArrayQuery)::Tuple = (
    :array_query, program.array_names[node.slot], node.name,
    Symbol(only(suffix for (suffix, query) in ARRAY_QUERIES if query === node.query))
)
encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeCall)::Tuple =
    (:call, encode_fn(encoder, node.name, node.f), encode_args(encoder, program, node.args)...)
encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeComparison)::Tuple = (
    :comparison,
    encode_args(encoder, program, node.args),
    (Any[ encode_fn(encoder, name, func) for (name, func) in zip(node.op_names, node.ops) ]..., )
)
encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeAnd)::Tuple =
    (:and, encode_args(encoder, program, (node.lhs, node.rhs))...)
encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeOr)::Tuple =
    (:or, encode_args(encoder, program, (node.lhs, node.rhs))...)
encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeIf)::Tuple =
    (:if, encode_args(encoder, program, (node.condition, node.if_true, node.if_false))...)
encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeSwitch)::Tuple = (
    :switch,
    encode_node(encoder, program, node.value),
    encode_args(encoder, program, node.keys),
    encode_args(encoder, program, node.results),
    encode_node(encoder, program, node.default),
    encode_fn(encoder, node.match_name, node.matches)
)
encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeInterval)::Tuple =
    (:interval, encode_args(encoder, program, (node.end_a, node.end_b))...)
encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeCurvedInterval)::Tuple =
    (:curve, encode_args(encoder, program, (node.end_a, node.end_b, node.power))...)
encode_node(::PrecompiledEncoder, ::CalcProgram, node::CalcNodeParam)::Tuple = (:param, node.slot)
encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeUserCall)::Tuple = (
    :user_call,
    encode_args(encoder, program, node.args),
    ((node.first_param_slot - 1 .+ (1:length(node.args)))..., ),
    encode_node(encoder, program, node.body)
)

"Converts an array input for a `CalcPrecompiled`, avoiding a copy where possible"
precompiled_array(x::Tuple, context::String) = map(element -> to_calc_value(element, context), x)
# Other vector types (e.g. B+ `Vec`) may implement the array queries differently, so only plain `Vector`s are kept.
precompiled_array(x::Vector{<:CalcValue}, ::String) = x
precompiled_array(x::AbstractVector, context::String) = CalcValue[ to_calc_value(element, context) for element in x ]
precompiled_array(x, context::String) = calc_error(context, " should be a 1D array or tuple; got a ", typeof(x))

# Generating code from the tree.
# As explained in `CalcPrecompiled`'s doc, these functions must not specialize on the tree's types!

"Where each value the generated code refers to comes from"
struct PrecompiledScope
    # Inputs and arrays converted at the start, by name:
    inputs::Dict{Symbol, Symbol}
    arrays::Dict{Symbol, Symbol}
    # The current user function's parameters, by slot:
    params::Dict{Int, Symbol}
end

tree_field(@nospecialize(tree), i::Int) = getfield(tree, i)
tree_fields(@nospecialize(tree), first_i::Int = 1)::Vector{Any} =
    Any[ getfield(tree, i) for i in first_i:nfields(tree) ]

function emit_fn_call(@nospecialize(fn_tree), arg_exprs::Vector{Any})::Expr
    kind = tree_field(fn_tree, 1)::Symbol
    (f_expr, name) = if kind === :builtin
        name = tree_field(fn_tree, 2)::Symbol
        (BUILTIN_FUNCTIONS[name].f, name)
    elseif kind === :builtin_int
        name = tree_field(fn_tree, 2)::Symbol
        (BUILTIN_ROUNDING_TO_INT[name].f, name)
    elseif kind in (:injected, :injected_with_context)
        (:( precompiled.funcs[$(tree_field(fn_tree, 2)::Int)] ), tree_field(fn_tree, 3)::Symbol)
    else
        error("Unhandled function kind: ", kind)
    end
    if kind === :injected_with_context
        arg_exprs = Any[ :context, arg_exprs... ]
    end
    return :( $to_calc_value($f_expr($(arg_exprs...)), $(string("function `", name, "`"))) )
end

emit_missing(name::Symbol)::Expr = :( $calc_error($(string("Missing input `", name, "`"))) )

function emit_node(@nospecialize(tree), scope::PrecompiledScope)::Any
    kind = tree_field(tree, 1)::Symbol
    child(i) = emit_node(tree_field(tree, i), scope)
    # Missing inputs already threw at the start, so they're never reached here.
    emit_name(name::Symbol, locals::Dict{Symbol, Symbol}) = get(() -> emit_missing(name), locals, name)
    if kind === :const
        return :( precompiled.consts[$(tree_field(tree, 2)::Int)] )
    elseif kind === :input
        return emit_name(tree_field(tree, 2)::Symbol, scope.inputs)
    elseif kind === :array_element
        array = emit_name(tree_field(tree, 2)::Symbol, scope.arrays)
        return :( $array_element($array, $(child(4)), $(QuoteNode(tree_field(tree, 3)::Symbol))) )
    elseif kind === :array_query
        array = emit_name(tree_field(tree, 2)::Symbol, scope.arrays)
        query = ARRAY_QUERIES[String(tree_field(tree, 4)::Symbol)]
        return :( $array_query($array, $query, $(QuoteNode(tree_field(tree, 3)::Symbol))) )
    elseif kind === :call
        return emit_fn_call(tree_field(tree, 2), Any[ child(arg_i) for arg_i in 3:nfields(tree) ])
    elseif kind === :comparison
        # Like the interpreter, each value is only evaluated if the comparisons before it passed.
        value_exprs = Any[ emit_node(value_tree, scope) for value_tree in tree_fields(tree_field(tree, 2)) ]
        fn_trees = tree_fields(tree_field(tree, 3))
        function emit_chain(op_i::Int, lhs::Symbol)::Expr
            rhs = gensym("rhs")
            passed = emit_fn_call(fn_trees[op_i], Any[ lhs, rhs ])
            name = string(tree_field(fn_trees[op_i], nfields(fn_trees[op_i])))
            return :(
                let $rhs = $(value_exprs[op_i + 1])
                    if $expect_bool($passed, $name)
                        $((op_i == length(fn_trees)) ? true : emit_chain(op_i + 1, rhs))
                    else
                        false
                    end
                end
            )
        end
        first_lhs = gensym("lhs")
        return :( let $first_lhs = $(value_exprs[1])
                      $(emit_chain(1, first_lhs))
                  end )
    elseif kind === :and
        return :( $expect_bool($(child(2)), "&&") && $expect_bool($(child(3)), "&&") )
    elseif kind === :or
        return :( $expect_bool($(child(2)), "||") || $expect_bool($(child(3)), "||") )
    elseif kind === :if
        return :( $expect_bool($(child(2)), "if") ? $(child(3)) : $(child(4)) )
    elseif kind === :switch
        # Like the interpreter, keys are evaluated until one matches, and only its result is evaluated.
        key_exprs = Any[ emit_node(key_tree, scope) for key_tree in tree_fields(tree_field(tree, 3)) ]
        result_exprs = Any[ emit_node(result_tree, scope) for result_tree in tree_fields(tree_field(tree, 4)) ]
        match_fn_tree = tree_field(tree, 6)
        match_name = string(tree_field(match_fn_tree, nfields(match_fn_tree)))
        value = gensym("value")
        chain = child(5)
        for case_i in length(key_exprs):-1:1
            matched = emit_fn_call(match_fn_tree, Any[ value, key_exprs[case_i] ])
            chain = :( $expect_bool($matched, $match_name) ? $(result_exprs[case_i]) : $chain )
        end
        return :( let $value = $(child(2))
                      $chain
                  end )
    elseif kind === :interval
        return :( $sample_interval($(child(2)), $(child(3)), rng) )
    elseif kind === :curve
        return :( $sample_curved_interval($(child(2)), $(child(3)), $(child(4)), rng) )
    elseif kind === :param
        return scope.params[tree_field(tree, 2)::Int]
    elseif kind === :user_call
        # Each argument is evaluated once, in order, before the body.
        # The body only sees its own parameters and the inputs.
        arg_exprs = Any[ emit_node(arg_tree, scope) for arg_tree in tree_fields(tree_field(tree, 2)) ]
        param_slots = Int[ slot for slot in tree_fields(tree_field(tree, 3)) ]
        param_locals = Symbol[ gensym("param") for _ in param_slots ]
        body_scope = PrecompiledScope(scope.inputs, scope.arrays, Dict(zip(param_slots, param_locals)))
        return Expr(:let,
            Expr(:block, (:( $local_name = $arg ) for (local_name, arg) in zip(param_locals, arg_exprs))...),
            emit_node(tree_field(tree, 4), body_scope)
        )
    else
        error("Unhandled precompiled node: ", kind)
    end
end

"Generates the code for a `CalcPrecompiled`, given the names of the inputs it's evaluated with"
function emit_precompiled(@nospecialize(tree), input_names::Vector{Symbol})::Expr
    scope = PrecompiledScope(Dict{Symbol, Symbol}(), Dict{Symbol, Symbol}(), Dict{Int, Symbol}())

    # Like the interpreter, the inputs and arrays are all converted up-front.
    prelude = Any[ ]
    for (field_i, is_array) in ((2, false), (3, true))
        for name in tree_fields(tree_field(tree, field_i))
            name::Symbol
            if name in input_names
                local_name = gensym(name)
                (is_array ? scope.arrays : scope.inputs)[name] = local_name
                conversion = if is_array
                    :( $precompiled_array(inputs.$name, $(string("Input `", name, "`"))) )
                else
                    :( $to_calc_value(inputs.$name, $(string("input `", name, "`"))) )
                end
                push!(prelude, :( $local_name = $conversion ))
            else
                push!(prelude, emit_missing(name))
            end
        end
    end

    return quote
        $(Expr(:meta, :inline))
        $(prelude...)
        $(emit_node(tree_field(tree, 4), scope))
    end
end

@generated function evaluate_unchecked(precompiled::CalcPrecompiled{TTree}, rng::AbstractRNG,
                                       inputs::NamedTuple{TNames}, context
                                      ) where {TTree, TNames}
    return emit_precompiled(TTree, Symbol[ name for name in TNames ])
end
# The generated code calls functions directly, so their errors haven't become `CalcError`s yet.
calc_failure_message(::CalcPrecompiled, e)::Union{String, Nothing} = if e isa CalcError
    e.msg
elseif e isa CalcFunctionErrors
    sprint(showerror, e)
else
    nothing
end


################
#  Evaluating

"The default error handler for `calc_evaluate()`, which simply throws the error"
calc_throw(e::CalcError) = throw(e)

"
Evaluates the calculation (a `CalcProgram` or `CalcPrecompiled`), using the given RNG for random intervals.
`inputs` is a `NamedTuple` of the values of the environment's inputs and arrays (e.g. `(t = 0.5, size = (4, 4))`);
  only the ones the calculation actually uses are required, and any others are ignored.

If something goes wrong, a `CalcError` (whose message names the calculation) is passed to `on_error`,
  whose return value becomes the result of the calculation.
By default it throws the error; you could instead log it and return a sane fallback value.

`context` is passed to any functions which need it (see `CalcFunction`).

To evaluate a calculation many times in a row, `calc_evaluate_each()` is faster.
"
function calc_evaluate(calculation::Union{CalcProgram, CalcPrecompiled}, rng::AbstractRNG = Random.default_rng(),
                       inputs::NamedTuple = NamedTuple()
                       ; on_error = calc_throw, context = nothing)::CalcValue
    try
        return evaluate_unchecked(calculation, rng, inputs, context)
    catch e
        msg = calc_failure_message(calculation, e)
        if isnothing(msg)
            rethrow()
        end
        return call_error_handler(on_error, calculation, msg)
    end
end

"
Evaluates the calculation once for each element of `inputs_each` (an iterable of `NamedTuple`s, like `inputs` in
  `calc_evaluate()`), in order, passing each element and its result to `on_result(inputs, result)`.
Everything else behaves exactly like calling `calc_evaluate()` on each element, including the use of the RNG
  and of `on_error`; but it's faster, as the cost of catching errors is paid once rather than every time.

Note that the elements may contain extra fields which the calculation ignores,
  e.g. to tell `on_result` where the result goes.
Errors thrown by `on_result` are never caught.
"
function calc_evaluate_each(on_result, calculation::Union{CalcProgram, CalcPrecompiled}, rng::AbstractRNG,
                            inputs_each
                            ; on_error = calc_throw, context = nothing)::Nothing
    next = iterate(inputs_each)
    while !isnothing(next)
        (inputs, iteration_state) = next

        # Evaluate under one `try` until something fails, then handle it and start a new `try` after it.
        # Note that `on_result()` runs within the `try` too, and its errors mustn't be blamed on the calculation.
        # Also note that the `catch` doesn't read `next`: a `Union` (non-isbits here) which is assigned in the `try`
        #   gets heap-allocated on every assignment.
        is_evaluating = false
        try
            while true
                is_evaluating = true
                result = evaluate_unchecked(calculation, rng, inputs, context)
                is_evaluating = false
                on_result(inputs, result)

                next = iterate(inputs_each, iteration_state)
                if isnothing(next)
                    break
                end
                (inputs, iteration_state) = next
            end
        catch e
            msg = is_evaluating ? calc_failure_message(calculation, e) : nothing
            if isnothing(msg)
                rethrow()
            end
            on_result(inputs, call_error_handler(on_error, calculation, msg))
            next = iterate(inputs_each, iteration_state)
        end
    end
    return nothing
end

"Passes a failed evaluation's error to `on_error`, whose result becomes the calculation's"
call_error_handler(on_error, calculation, msg::String)::CalcValue = to_calc_value(
    on_error(CalcError(string("In `", calc_program(calculation), "`: ", msg))),
    "the error handler"
)


#################
#  Precompiling

# Exercise every kind of node, so the first real calculation doesn't wait on the JIT.
@compile_workload begin
    env = CalcEnvironment(inputs = (:x, ), arrays = (:a, ), constants = (k = 2, ),
                          functions = (twice = CalcFunction(v -> 2v, 1), ))
    for src in (
        :( clamp(x * k + a(1), 0, 10) / twice(a_max()) ),
        :( 0 < x <= a_sum() && !(x == a_min_axis()) || a_median() > a_average() ),
        :( x > 2 ? (1:6) + (0.5:1.5) + curve(9:1, x) : floor(Int, sqrt(x)) ),
        :( curve(false:true, 2) ? curve(0.0:float(x), 0.5) : x ),
        :( switch(x, 1 => a(1), a_len() => 0.5:1.5, x + 1) ),
        :( snap_gradient(x / a_max(), 0, 0.25 => 1, 0.5 => x) ),
        :( if false:true
               lerp(0.0, a_prod(), inv_lerp(1, a_len(), x))
           else
               max(a_min(), x, a_max_axis(), exp(-x) ^ 1.5, log(2, x + 1), log10(x) + exp2(-x))
           end )
    )
        program = calc_compile(src, env)
        calc_evaluate(program, Random.Xoshiro(1), (x = 3, a = (1, 2, 3)))
        calc_evaluate(program, Random.Xoshiro(1), (x = 3.5, a = [ 1.5, 2.5 ]); on_error = e -> 0)
        string(program)
        # Precompiling exercises the encoder and code generator;
        #   each calculation's own code is still compiled when it's first evaluated.
        precompiled = calc_precompile(program)
        emit_precompiled(typeof(precompiled).parameters[1], Symbol[ :x, :a ])
    end

    defs_env = CalcEnvironment(inputs = (:x, ), arrays = (:a, ), chars = Dict('b' => 0))
    defs = [ calc_macro_parse(:( half(v) = v / 2 )),
             calc_macro_parse("k() = half(a_sum()) + 'b'"),
             calc_macro_parse("half(v) = half(v) + half(1:2)") ]
    program = calc_compile(:( half(x) * k() ), defs_env, defs)
    calc_evaluate(program, Random.Xoshiro(1), (x = 3, a = (1, 2, 3)))
    string(calc_macro_expr(defs[1]...))
    calc_used_defs((program, ))
    precompiled = calc_precompile(program)
    emit_precompiled(typeof(precompiled).parameters[1], Symbol[ :x, :a ])
    calc_evaluate(calc_precompile(calc_compile(:( x * 2 ), env)), Random.Xoshiro(1), (x = 3.0, ))

    context_env = CalcEnvironment(inputs = (:x, ),
                                  functions = (at = CalcFunction((c, i) -> c[i], 1; needs_context = true), ))
    program = calc_compile(:( at(x) + at(1) ), context_env)
    calc_evaluate(program, Random.Xoshiro(1), (x = 2, ); context = (5, 6))
    emit_precompiled(typeof(calc_precompile(program)).parameters[1], Symbol[ :x ])
end

end # module
