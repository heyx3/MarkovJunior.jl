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
* User functions (`CalcMacro`), if the environment allows them: calls to unknown functions are looked up
    by name each time they're evaluated, in a table given to `calc_evaluate()`.

Compile with `calc_compile(expr, env)`, then evaluate with `calc_evaluate(program, rng[, on_error[, macros]]; inputs...)`.
For a calculation evaluated very many times (e.g. once per pixel), `calc_precompile()` turns it into
  specialized Julia code: far faster to evaluate, at the cost of invoking Julia's compiler once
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
       CalcMacro, CalcMacros, calc_macro_parse, calc_macro_expr,
       calc_compile, calc_evaluate, calc_throw,
       calc_is_constant, calc_constant_value, calc_mentions,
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
    CalcValue[ to_calc_value(e, "array `$name`") for e in x ]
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

format_arg_count(n_args::UnitRange{Int}) = if first(n_args) == last(n_args)
    string(first(n_args))
elseif last(n_args) == VARIADIC
    string(first(n_args), " or more")
else
    string(first(n_args), " to ", last(n_args))
end

"The errors which a function called by a calculation may throw, which become a `CalcError`"
const CalcFunctionErrors = Union{DomainError, DivideError, InexactError, OverflowError,
                                 ArgumentError, BoundsError, MethodError, ErrorException}

"Calls a function from inside a calculation, turning its common errors into `CalcError`"
function call_calc_function(f::CalcFunction, name::Symbol, context, args::CalcValue...)::CalcValue
    result = try
        f.needs_context ? f.f(context, args...) : f.f(args...)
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
But its body is like a macro's:
* Defining one needs no `CalcEnvironment`, and its body isn't checked when it's defined.
  It's compiled when a call to it is first evaluated, in the environment of the calculation making that call
    (so the body may use that environment's inputs, arrays, and functions, as well as its own parameters).
* Calls look it up by name every time they're evaluated, in the table passed to `calc_evaluate()`,
    so macros may be added or replaced between evaluations without recompiling their callers.

Create one from its definition with `calc_macro_parse()`.
"
struct CalcMacro
    params::Vector{Symbol}
    body::Any # Normalized like a calculation's expression
end
Base.:(==)(a::CalcMacro, b::CalcMacro) = (a.params == b.params) && (a.body == b.body)
Base.hash(macro_def::CalcMacro, h::UInt) = hash(macro_def.body, hash(macro_def.params, hash(CalcMacro, h)))

"A table of user functions, by name"
const CalcMacros = AbstractDict{Symbol, CalcMacro}
const NO_CALC_MACROS = Dict{Symbol, CalcMacro}()

"Calls to user functions can't nest deeper than this, so infinite recursion becomes a `CalcError`"
const MAX_MACRO_DEPTH = 64

"
Parses a user function's definition, like `:( half(a) = a / 2 )` or the string `\"half(a) = a / 2\"`,
  returning `name => CalcMacro`.
Only the definition's shape is checked here; the body is checked when a call to it runs.
Throws a `CalcError` if the definition is malformed.
"
calc_macro_parse(src::AbstractString)::Pair{Symbol, CalcMacro} = calc_macro_parse(Meta.parse(src))
function calc_macro_parse(def)::Pair{Symbol, CalcMacro}
    if !Base.isexpr(def, (:(=), :function), 2) || !Base.isexpr(def.args[1], :call)
        calc_error("A user function is defined like `name(a, b) = a + b`; got `", def, "`")
    end
    (name, params...) = def.args[1].args
    if !isa(name, Symbol)
        calc_error("A user function's name must be a plain name; got `", name, "` in `", def, "`")
    elseif haskey(BUILTIN_FUNCTIONS, name) || (name in RESERVED_FUNCTION_NAMES) || (name == :(:))
        calc_error("`", name, "` is built into the calculator language, so it can't be a user function")
    end
    for param in params
        if !isa(param, Symbol)
            calc_error("User function `", name, "` has a parameter which isn't a plain name: `", param, "`")
        elseif count(==(param), params) > 1
            calc_error("User function `", name, "` has the parameter `", param, "` more than once")
        end
    end
    return name => CalcMacro(collect(Symbol, params), normalize_expr(def.args[2]))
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

If `macros` is true, calling an unknown function isn't an error while compiling:
  it's assumed to be a user function (see `CalcMacro`), looked up when the call is evaluated.
Otherwise it's a compile error, as the environment's user doesn't offer any user functions.
"
struct CalcEnvironment
    constants::Dict{Symbol, CalcValue}
    functions::Dict{Symbol, CalcFunction}
    inputs::Set{Symbol}
    arrays::Set{Symbol}
    # Each generated array function, mapped to its array and query (`nothing` for element access).
    array_functions::Dict{Symbol, Tuple{Symbol, Any}}
    chars::Dict{Char, CalcValue}
    macros::Bool
end
"
The environment a user function's body is compiled in: the caller's environment,
  plus the function's parameters as inputs (which hide any constants or inputs with the same names)
"
calc_macro_body_env(env::CalcEnvironment, params::Vector{Symbol}) = CalcEnvironment(
    filter(((name, _), ) -> !in(name, params), env.constants),
    env.functions,
    union(env.inputs, params),
    env.arrays,
    env.array_functions,
    env.chars,
    env.macros
)
function CalcEnvironment(; constants = (), functions = (), inputs = (), arrays = (), chars = (),
                           macros::Bool = false)
    all_constants = copy(BUILTIN_CONSTANTS)
    for (name, value) in named_pairs(constants)
        all_constants[Symbol(name)] = to_calc_value(value, "constant `$name`")
    end

    all_functions = copy(BUILTIN_FUNCTIONS)
    for (name, f) in named_pairs(functions)
        if Symbol(name) in RESERVED_FUNCTION_NAMES
            calc_error("`", name, "` is reserved by the calculator language and can't be a user function")
        end
        all_functions[Symbol(name)] = (f isa CalcFunction) ? f : CalcFunction(f)
    end

    input_set = Set{Symbol}(Symbol.(inputs))
    for name in input_set
        if haskey(all_constants, name)
            calc_error("`", name, "` can't be both a constant and an input")
        end
    end

    array_set = Set{Symbol}(Symbol.(arrays))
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

    char_values = Dict{Char, CalcValue}()
    for (c, value) in chars
        char_values[c] = to_calc_value(value, "character `$(repr(c))`")
    end

    return CalcEnvironment(all_constants, all_functions, input_set, array_set, array_functions,
                           char_values, macros)
end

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
    a::CalcNode
    b::CalcNode
end
"A random interval whose uniform sample is raised to some power, leaning toward one end"
struct CalcNodeCurvedInterval <: CalcNode
    a::CalcNode
    b::CalcNode
    power::CalcNode
end
"
A call to a user function (see `CalcMacro`), which is looked up by name every time it's evaluated.
Its body is compiled in the caller's environment plus its parameters, and cached until the macro is replaced.
"
struct CalcNodeMacroCall <: CalcNode
    name::Symbol
    args::Vector{CalcNode} # Evaluated by the caller, then given to the body as its parameters
    arg_exprs_for_errors::Vector{Any}
    # Note that this excludes any user functions' parameters,
    #   so a user function never sees the parameters of the one calling it.
    outermost_env::CalcEnvironment
    # Kept as one immutable tuple so concurrent evaluations never see a mismatched pair.
    cached_macro_and_program::Base.RefValue{Any}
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
end

# Programs are compared and printed by their source;
#    note that the same source compiled in different environments compares equal.
Base.:(==)(a::CalcProgram, b::CalcProgram) = (a.expr == b.expr)
Base.hash(p::CalcProgram, h::UInt) = hash(p.expr, hash(CalcProgram, h))
# `show_unquoted()` prints source code, even for a bare literal (e.g. a `Char` keeps its quotes).
Base.print(io::IO, p::CalcProgram) = Base.show_unquoted(io, p.expr)
Base.show(io::IO, p::CalcProgram) = print(io, "CalcProgram(`", p, "`)")

"Whether the calculation always gives the same value (which is then available from `calc_constant_value()`)"
calc_is_constant(p::CalcProgram)::Bool = p.root isa CalcNodeConst
calc_constant_value(p::CalcProgram)::CalcValue = if calc_is_constant(p)
    p.root.value
else
    error("Calculation `", p, "` isn't constant")
end

"
Finds whether the calculation mentions any of the given input (or array) names,
  either directly or in the body of any nested user function calls.

Works by examining the source, so it intentionally includes dead code
  which is normally optimized away.
"
function calc_mentions(program::CalcProgram, names, macros::CalcMacros = NO_CALC_MACROS)::Bool
    checked_macros = Set{Symbol}()
    mentions(x, hidden_names::Vector{Symbol}) = false
    mentions(name::Symbol, hidden_names::Vector{Symbol}) = (name in names) && !(name in hidden_names)
    function mentions(expr::Expr, hidden_names::Vector{Symbol})
        if expr.head == :call
            if any(arg -> mentions(arg, hidden_names), @view expr.args[2:end])
                return true
            end

            # A user function's body only sees its own parameters, not its caller's.
            fn_name = expr.args[1]
            if (fn_name isa Symbol) && haskey(macros, fn_name) && !(fn_name in checked_macros)
                push!(checked_macros, fn_name)
                macro_def = macros[fn_name]
                return mentions(macro_def.body, macro_def.params)
            else
                return false
            end
        elseif expr.head == :comparison
            # Operators are between the values.
            return any(i -> mentions(expr.args[i], hidden_names), 1:2:length(expr.args))
        else
            return any(arg -> mentions(arg, hidden_names), expr.args)
        end
    end
    return mentions(program.expr, Symbol[ ])
end


###############
#  Compiling

mutable struct CalcCompiler
    env::CalcEnvironment
    input_names::Vector{Symbol}
    array_names::Vector{Symbol}
    # The environment which user functions' bodies are compiled in (plus their own parameters).
    # It's `env` itself, except within a user function's body, where `env` also has that function's parameters.
    macro_env::CalcEnvironment
end

"Gets the slot of the given input or array name, adding it if it's new"
function get_slot!(names::Vector{Symbol}, name::Symbol)::Int
    i = findfirst(==(name), names)
    if isnothing(i)
        push!(names, name)
        return length(names)
    else
        return i
    end
end

"
Checks and compiles the given Julia expression (or literal) into a calculation.
Throws a `CalcError` if it's not valid.
"
function calc_compile(expr, env::CalcEnvironment = CalcEnvironment())::CalcProgram
    return calc_compile(expr, env, env)
end
function calc_compile(expr, env::CalcEnvironment, macro_env::CalcEnvironment)::CalcProgram
    expr = normalize_expr(expr)
    compiler = CalcCompiler(env, Symbol[ ], Symbol[ ], macro_env)
    root = compile_node(compiler, expr)
    return CalcProgram(expr, root, compiler.input_names, compiler.array_names)
end

"
Copies the expression without any `LineNumberNode`s, and with single-expression blocks unwrapped,
  so that equivalent sources compare equal (e.g. `a ? b : c` and the `if` block Julia prints it as).
"
normalize_expr(x) = x
function normalize_expr(e::Expr)
    args = Any[ normalize_expr(a) for a in e.args if !isa(a, LineNumberNode) ]
    return ((e.head == :block) && (length(args) == 1)) ? args[1] : Expr(e.head, args...)
end

compile_node(::CalcCompiler, x::Union{Bool, Integer, AbstractFloat}) = CalcNodeConst(to_calc_value(x))
function compile_node(compiler::CalcCompiler, name::Symbol)
    if haskey(compiler.env.constants, name)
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
        return compile_comparison(compiler, expr)
    elseif expr.head in (Symbol("&&"), Symbol("||"))
        @assert length(expr.args) == 2
        (lhs, rhs) = compile_node.(Ref(compiler), expr.args)
        node = (expr.head == Symbol("&&")) ? CalcNodeAnd(lhs, rhs) : CalcNodeOr(lhs, rhs)
        return try_fold(node, expr)
    elseif expr.head in (:if, :elseif)
        if length(expr.args) < 3
            calc_error("`if` needs an `else` branch, in `", expr, "`")
        end
        condition = compile_node(compiler, expr.args[1])
        if condition isa CalcNodeConst
            # Only compile the branch that will be taken.
            return compile_node(compiler, expr.args[expect_bool(condition.value, expr) ? 2 : 3])
        end
        return CalcNodeIf(condition, compile_node(compiler, expr.args[2]), compile_node(compiler, expr.args[3]))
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
        return CalcNodeCurvedInterval(interval.a, interval.b, power)
    end

    if fn_name == :switch
        return compile_switch(compiler, expr)
    elseif fn_name == :snap_gradient
        return compile_snap_gradient(compiler, expr)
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

    # User functions, if allowed, are anything else; they're looked up when the call runs.
    # The arguments belong to this calculation, so they're compiled now.
    if !haskey(compiler.env.functions, fn_name) && compiler.env.macros
        return CalcNodeMacroCall(fn_name, CalcNode[ compile_node(compiler, arg) for arg in raw_args ],
                                 collect(Any, raw_args), compiler.macro_env, Ref{Any}(nothing))
    end

    # Normal functions:
    if !haskey(compiler.env.functions, fn_name)
        calc_error("Unknown function `", fn_name, "`")
    end
    func = compiler.env.functions[fn_name]
    if !in(length(raw_args), func.n_args)
        calc_error("`", fn_name, "` takes ", format_arg_count(func.n_args), " arguments; got `", expr, "`")
    end
    return try_fold(CalcNodeCall(fn_name, func, CalcNode[ compile_node(compiler, arg) for arg in raw_args ]), expr)
end

function compile_comparison(compiler::CalcCompiler, expr::Expr)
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
end

"Whether the expression is a case of a `switch()` or `snap_gradient()`, `key => result`"
is_calc_case(e)::Bool = Base.isexpr(e, :call, 3) && (e.args[1] == :(=>))

function compile_switch(compiler::CalcCompiler, expr::Expr)
    if length(expr.args) < 3
        calc_error("Expected `switch(value, key => result, ..., default)`, got `", expr, "`")
    end
    case_exprs = expr.args[3:(end-1)]
    default_expr = expr.args[end]
    if !all(is_calc_case, case_exprs)
        calc_error("Each `switch` argument between the value and the default must be `key => result`, ",
                   "in `", expr, "`")
    elseif is_calc_case(default_expr)
        calc_error("`switch` needs a default value as its last argument, in `", expr, "`")
    end
    return compile_cases(compiler, expr, :(==), expr.args[2], case_exprs, default_expr)
end

function compile_snap_gradient(compiler::CalcCompiler, expr::Expr)
    if length(expr.args) < 3
        calc_error("Expected `snap_gradient(t, first_value, stop => value, ...)`, got `", expr, "`")
    end
    first_expr = expr.args[3]
    stop_exprs = expr.args[4:end]
    if is_calc_case(first_expr)
        calc_error("`snap_gradient` needs a starting value before its stops, in `", expr, "`")
    elseif !all(is_calc_case, stop_exprs)
        calc_error("Each `snap_gradient` argument after the starting value must be `stop => value`, ",
                   "in `", expr, "`")
    end
    # The last stop that `t` reaches wins, so check them from the end.
    return compile_cases(compiler, expr, :(>=), expr.args[2], reverse(stop_exprs), first_expr)
end

"Compiles a `CalcNodeSwitch`, using the environment's function `match_name` to compare the value to each key"
function compile_cases(compiler::CalcCompiler, expr::Expr, match_name::Symbol,
                       value_expr, case_exprs::Vector, default_expr)::CalcNode
    matches = compiler.env.functions[match_name]
    value = compile_node(compiler, value_expr)
    keys = CalcNode[ ]
    results = CalcNode[ ]
    for case_expr in case_exprs
        key = compile_node(compiler, case_expr.args[2])
        # While every earlier case was decided, a constant key with a constant value is decided now,
        #   like a constant `if` condition: only the taken result is compiled.
        if isempty(keys) && (value isa CalcNodeConst) && (key isa CalcNodeConst) && !matches.needs_context
            if expect_bool(call_calc_function(matches, match_name, nothing, value.value, key.value), expr)
                return compile_node(compiler, case_expr.args[3])
            else
                continue
            end
        end
        push!(keys, key)
        push!(results, compile_node(compiler, case_expr.args[3]))
    end
    default = compile_node(compiler, default_expr)

    return isempty(keys) ? default : CalcNodeSwitch(value, keys, results, default, match_name, matches)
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


################
#  Evaluating

# Deliberately not specialized on the RNG type, so that the precompiled evaluator works for any RNG.
struct CalcEvalState
    rng::AbstractRNG
    context::Any # Given to functions which need it (see `CalcFunction`)
    input_values_by_slot::Vector{CalcValue}
    array_values_by_slot::Vector{Vector{CalcValue}}

    # For user functions, which compile into their own programs that need their own inputs:
    macros::CalcMacros
    all_given_inputs_and_arrays::Any
    macro_depth::Int
end

"The default error handler for `calc_evaluate()`, which simply throws the error"
calc_throw(e::CalcError) = throw(e)

"
Evaluates the calculation, using the given RNG for random intervals.
Pass the values of the environment's inputs and arrays as keyword arguments;
  only the ones the calculation actually uses are required, and any others are ignored.

If something goes wrong, a `CalcError` (whose message names the calculation) is passed to `on_error`,
  whose return value becomes the result of the calculation.
By default it throws the error; you could instead log it and return a sane fallback value.

`macros` holds the user functions (see `CalcMacro`) which calls are looked up in,
  if the calculation was compiled in an environment that allows them.

`context` is passed to any functions which need it (see `CalcFunction`).
"
function calc_evaluate(program::CalcProgram, rng::AbstractRNG = Random.default_rng(), on_error = calc_throw,
                       macros::CalcMacros = NO_CALC_MACROS, context = nothing
                       ; inputs...)::CalcValue
    if program.root isa CalcNodeConst
        return program.root.value
    end

    try
        return evaluate_program(program, rng, context, macros, values(inputs), 0)
    catch e
        if !isa(e, CalcError)
            rethrow()
        end
        return to_calc_value(on_error(CalcError(string("In `", program, "`: ", e.msg))),
                             "the error handler")
    end
end

"Evaluates a program, throwing any `CalcError` as-is"
function evaluate_program(program::CalcProgram, rng::AbstractRNG, context, macros::CalcMacros,
                          all_given_inputs_and_arrays, macro_depth::Int)::CalcValue
    function get_given(name)
        if !haskey(all_given_inputs_and_arrays, name)
            calc_error("Missing input `", name, "`")
        end
        return all_given_inputs_and_arrays[name]
    end
    state = CalcEvalState(
        rng, context,
        CalcValue[ to_calc_value(get_given(name), "input `$name`") for name in program.input_names ],
        Vector{CalcValue}[ to_calc_array(get_given(name), name) for name in program.array_names ],
        macros, all_given_inputs_and_arrays, macro_depth
    )
    return eval_node(program.root, state)
end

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
    sample_interval(eval_node(node.a, state), eval_node(node.b, state), state.rng)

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
    end_a = eval_node(node.a, state)
    end_b = eval_node(node.b, state)
    return sample_curved_interval(end_a, end_b, eval_node(node.power, state), state.rng)
end
"Picks a random value from `a` to `b` which leans toward one end (see `curve()` in the calculator language)"
function sample_curved_interval(end_a::CalcValue, end_b::CalcValue, power::CalcValue, rng::AbstractRNG)::CalcValue
    check_interval_types(end_a, end_b)
    power_f = check_curve_power(power)
    return sample_curved(end_a, end_b, det_pow(rand(rng, Float64), power_f))
end

function eval_node(node::CalcNodeMacroCall, state::CalcEvalState)::CalcValue
    # Find the user function.
    macro_def = get(state.macros, node.name, nothing)
    if isnothing(macro_def)
        calc_error("Unknown function `", node.name, "`")
    elseif length(macro_def.params) != length(node.args)
        calc_error("User function `", node.name, "` takes ", length(macro_def.params), " arguments; ",
                     "got ", length(node.args))
    elseif state.macro_depth >= MAX_MACRO_DEPTH
        calc_error("User function calls are nested more than ", MAX_MACRO_DEPTH, " deep, ",
                   "at `", node.name, "`; is it infinitely recursive?")
    end

    # Evaluate the arguments once each, before the body sees them.
    arg_values = ntuple(i -> eval_node(node.args[i], state), length(node.args))

    try
        # Compile the body if the macro is new or was replaced since last time.
        (cached_macro, program) = something(node.cached_macro_and_program[], (nothing, nothing))
        if cached_macro !== macro_def
            program = calc_compile(macro_def.body,
                                   calc_macro_body_env(node.outermost_env, macro_def.params),
                                   node.outermost_env)
            node.cached_macro_and_program[] = (macro_def, program)
        end

        # The body sees the caller's inputs, with the parameters on top.
        body_inputs = merge(state.all_given_inputs_and_arrays, NamedTuple{Tuple(macro_def.params)}(arg_values))
        return evaluate_program(program, state.rng, state.context, state.macros, body_inputs, state.macro_depth + 1)
    catch e
        if !isa(e, CalcError)
            rethrow()
        end
        calc_error("In user function `", node.name, "(", join(node.arg_exprs_for_errors, ", "), ")`: ", e.msg)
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
    bin = min(floor(Int, t * n_values), n_values - 1)
    return a + (bin * sign(b - a))
end
sample_curved(a::Bool, b::Bool, t::Float64)::Bool = Bool(sample_curved(Int(a), Int(b), t))


#################
#  Precompiled

"
A calculation turned into specialized Julia code, for when it's evaluated very many times (e.g. once per pixel).
Make one with `calc_precompile()`, then evaluate it with `calc_evaluate()` like a `CalcProgram`.
Its results, including its use of the RNG, are identical to evaluating the original `CalcProgram`.

The calculation's structure is encoded as the type parameter `TTree`, a nested tuple of `Symbol`s and `Int`s,
  which a `@generated` function turns into code; so each distinct structure costs one run of Julia's compiler
  (on the order of 10-100 ms), the first time it's evaluated with a given set of input types.
Its literal values live in the `consts` field rather than the type,
  so calculations differing only in their numbers share compiled code.

Differences from evaluating the `CalcProgram`:
* User functions (see `CalcMacro`) are inlined from the table given to `calc_precompile()`;
    changing that table afterwards has no effect, so precompile again if it changes.
  A recursive user function can't be inlined, so `calc_precompile()` throws a `CalcError`;
    evaluate the `CalcProgram` instead.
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
Base.print(io::IO, p::CalcPrecompiled) = print(io, p.program)
Base.show(io::IO, p::CalcPrecompiled) = print(io, "CalcPrecompiled(`", p.program, "`)")

mutable struct PrecompiledEncoder
    consts::Vector{Any}
    funcs::Vector{Any}
    macros::CalcMacros
    macro_stack::Vector{Symbol}
end

"
Turns a compiled calculation into specialized Julia code (see `CalcPrecompiled`).
User functions are inlined from `macros`.
Throws a `CalcError` if the calculation can't be precompiled (i.e. it uses a recursive user function).
"
function calc_precompile(program::CalcProgram, macros::CalcMacros = NO_CALC_MACROS)::CalcPrecompiled
    encoder = PrecompiledEncoder(Any[ ], Any[ ], macros, Symbol[ ])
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
#   (:macro, (args...), (params...), body), where the body sees only the parameters and top-level inputs/arrays.
#   (:error, message), which raises a `CalcError` if it's evaluated.

function encode_fn(encoder::PrecompiledEncoder, name::Symbol, f::CalcFunction)::Tuple
    if haskey(BUILTIN_FUNCTIONS, name) && (BUILTIN_FUNCTIONS[name] === f)
        return (:builtin, name)
    elseif haskey(BUILTIN_ROUNDING_TO_INT, name) && (BUILTIN_ROUNDING_TO_INT[name] === f)
        return (:builtin_int, name)
    else
        i = findfirst(g -> g === f.f, encoder.funcs)
        if isnothing(i)
            push!(encoder.funcs, f.f)
            i = length(encoder.funcs)
        end
        return (f.needs_context ? :injected_with_context : :injected, i, name)
    end
end
encode_args(encoder::PrecompiledEncoder, program::CalcProgram, nodes)::Tuple =
    (Any[ encode_node(encoder, program, n) for n in nodes ]..., )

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
    (Any[ encode_fn(encoder, name, f) for (name, f) in zip(node.op_names, node.ops) ]..., )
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
    (:interval, encode_args(encoder, program, (node.a, node.b))...)
encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeCurvedInterval)::Tuple =
    (:curve, encode_args(encoder, program, (node.a, node.b, node.power))...)
function encode_node(encoder::PrecompiledEncoder, program::CalcProgram, node::CalcNodeMacroCall)::Tuple
    # Problems which the interpreter would only find when the call runs become errors at that point in the code.
    error_node(msg...) = (:error, Symbol(msg...))

    macro_def = get(encoder.macros, node.name, nothing)
    if isnothing(macro_def)
        return error_node("Unknown function `", node.name, "`")
    elseif length(macro_def.params) != length(node.args)
        return error_node("User function `", node.name, "` takes ", length(macro_def.params), " arguments; ",
                          "got ", length(node.args))
    elseif node.name in encoder.macro_stack
        calc_error("User function `", node.name, "` is recursive, so it can't be precompiled")
    elseif length(encoder.macro_stack) >= MAX_MACRO_DEPTH
        return error_node("User function calls are nested more than ", MAX_MACRO_DEPTH, " deep, ",
                          "at `", node.name, "`")
    end

    args = encode_args(encoder, program, node.args)
    body_program = try
        calc_compile(macro_def.body, calc_macro_body_env(node.outermost_env, macro_def.params),
                     node.outermost_env)
    catch e
        if !isa(e, CalcError)
            rethrow()
        end
        return error_node("In user function `", node.name, "`: ", e.msg)
    end

    push!(encoder.macro_stack, node.name)
    body = try
        encode_node(encoder, body_program, body_program.root)
    finally
        pop!(encoder.macro_stack)
    end
    return (:macro, args, (macro_def.params..., ), body)
end

"Converts an array input for a `CalcPrecompiled`, avoiding a copy where possible"
precompiled_array(x::Tuple, context::String) = map(e -> to_calc_value(e, context), x)
# Other vector types (e.g. B+ `Vec`) may implement the array queries differently, so only plain `Vector`s are kept.
precompiled_array(x::Vector{<:CalcValue}, ::String) = x
precompiled_array(x::AbstractVector, context::String) = CalcValue[ to_calc_value(e, context) for e in x ]
precompiled_array(x, context::String) = calc_error(context, " should be a 1D array or tuple; got a ", typeof(x))

# Generating code from the tree.
# As explained in `CalcPrecompiled`'s doc, these functions must not specialize on the tree's types!

"Where each name the generated code refers to comes from"
struct PrecompiledScope
    available_names::Vector{Symbol} # The fields of the `inputs` NamedTuple
    # Inputs and arrays converted at the start, by name:
    top_level_inputs::Dict{Symbol, Symbol}
    top_level_arrays::Dict{Symbol, Symbol}
    params::Dict{Symbol, Symbol} # The current user function's parameters, by name
end

top_level_locals(scope::PrecompiledScope, is_array::Bool) = is_array ? scope.top_level_arrays : scope.top_level_inputs

tree_field(@nospecialize(t), i::Int) = getfield(t, i)
tree_fields(@nospecialize(t), first_i::Int = 1)::Vector{Any} = Any[ getfield(t, i) for i in first_i:nfields(t) ]

function emit_fn_call(@nospecialize(fn), arg_exprs::Vector{Any})::Expr
    kind = tree_field(fn, 1)::Symbol
    (f_expr, name) = if kind === :builtin
        name = tree_field(fn, 2)::Symbol
        (BUILTIN_FUNCTIONS[name].f, name)
    elseif kind === :builtin_int
        name = tree_field(fn, 2)::Symbol
        (BUILTIN_ROUNDING_TO_INT[name].f, name)
    elseif kind in (:injected, :injected_with_context)
        (:( p.funcs[$(tree_field(fn, 2)::Int)] ), tree_field(fn, 3)::Symbol)
    else
        error("Unhandled function kind: ", kind)
    end
    if kind === :injected_with_context
        arg_exprs = Any[ :context, arg_exprs... ]
    end
    return :( $to_calc_value($f_expr($(arg_exprs...)), $(string("function `", name, "`"))) )
end

"Reads and converts an input (`is_array = false`) or array (`is_array = true`) from the `inputs` NamedTuple"
emit_conversion(name::Symbol, is_array::Bool)::Expr = if is_array
    :( $precompiled_array(inputs.$name, $(string("Input `", name, "`"))) )
else
    :( $to_calc_value(inputs.$name, $(string("input `", name, "`"))) )
end
emit_missing(name::Symbol)::Expr = :( $calc_error($(string("Missing input `", name, "`"))) )

"Gets an input (`is_array = false`) or array (`is_array = true`) by name"
function emit_name(scope::PrecompiledScope, name::Symbol, is_array::Bool)::Any
    if !is_array && haskey(scope.params, name)
        return scope.params[name]
    elseif haskey(top_level_locals(scope, is_array), name)
        return top_level_locals(scope, is_array)[name]
    elseif name in scope.available_names
        # Only a user function's body uses this name, so it's converted where it's used.
        return emit_conversion(name, is_array)
    else
        return emit_missing(name)
    end
end

function emit_node(@nospecialize(t), scope::PrecompiledScope)::Any
    kind = tree_field(t, 1)::Symbol
    child(i) = emit_node(tree_field(t, i), scope)
    if kind === :const
        return :( p.consts[$(tree_field(t, 2)::Int)] )
    elseif kind === :input
        return emit_name(scope, tree_field(t, 2)::Symbol, false)
    elseif kind === :array_element
        array = emit_name(scope, tree_field(t, 2)::Symbol, true)
        return :( $array_element($array, $(child(4)), $(QuoteNode(tree_field(t, 3)::Symbol))) )
    elseif kind === :array_query
        array = emit_name(scope, tree_field(t, 2)::Symbol, true)
        query = ARRAY_QUERIES[String(tree_field(t, 4)::Symbol)]
        return :( $array_query($array, $query, $(QuoteNode(tree_field(t, 3)::Symbol))) )
    elseif kind === :call
        return emit_fn_call(tree_field(t, 2), Any[ child(i) for i in 3:nfields(t) ])
    elseif kind === :comparison
        # Like the interpreter, each value is only evaluated if the comparisons before it passed.
        value_exprs = Any[ emit_node(v, scope) for v in tree_fields(tree_field(t, 2)) ]
        fns = tree_fields(tree_field(t, 3))
        function emit_chain(i::Int, lhs::Symbol)::Expr
            rhs = gensym("rhs")
            passed = emit_fn_call(fns[i], Any[ lhs, rhs ])
            name = string(tree_field(fns[i], nfields(fns[i])))
            return :(
                let $rhs = $(value_exprs[i + 1])
                    if $expect_bool($passed, $name)
                        $((i == length(fns)) ? true : emit_chain(i + 1, rhs))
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
        key_exprs = Any[ emit_node(k, scope) for k in tree_fields(tree_field(t, 3)) ]
        result_exprs = Any[ emit_node(r, scope) for r in tree_fields(tree_field(t, 4)) ]
        match_fn = tree_field(t, 6)
        match_name = string(tree_field(match_fn, nfields(match_fn)))
        value = gensym("value")
        chain = child(5)
        for i in length(key_exprs):-1:1
            matched = emit_fn_call(match_fn, Any[ value, key_exprs[i] ])
            chain = :( $expect_bool($matched, $match_name) ? $(result_exprs[i]) : $chain )
        end
        return :( let $value = $(child(2))
                      $chain
                  end )
    elseif kind === :interval
        return :( $sample_interval($(child(2)), $(child(3)), rng) )
    elseif kind === :curve
        return :( $sample_curved_interval($(child(2)), $(child(3)), $(child(4)), rng) )
    elseif kind === :macro
        # Each argument is evaluated once, in order, before the body.
        # The body only sees its own parameters and the top-level inputs.
        arg_exprs = Any[ emit_node(a, scope) for a in tree_fields(tree_field(t, 2)) ]
        params = Symbol[ p for p in tree_fields(tree_field(t, 3)) ]
        param_locals = Symbol[ gensym(p) for p in params ]
        body_scope = PrecompiledScope(scope.available_names, scope.top_level_inputs, scope.top_level_arrays,
                                      Dict(zip(params, param_locals)))
        return Expr(:let,
            Expr(:block, (:( $local_name = $arg ) for (local_name, arg) in zip(param_locals, arg_exprs))...),
            emit_node(tree_field(t, 4), body_scope)
        )
    elseif kind === :error
        return :( $calc_error($(String(tree_field(t, 2)::Symbol))) )
    else
        error("Unhandled precompiled node: ", kind)
    end
end

"Generates the code for a `CalcPrecompiled`, given the names of the inputs it's evaluated with"
function emit_precompiled(@nospecialize(tree), input_names::Vector{Symbol})::Expr
    scope = PrecompiledScope(input_names, Dict{Symbol, Symbol}(), Dict{Symbol, Symbol}(), Dict{Symbol, Symbol}())

    # Like the interpreter, the top level's inputs and arrays are all converted up-front.
    prelude = Any[ ]
    for (field_i, is_array) in ((2, false), (3, true))
        for name in tree_fields(tree_field(tree, field_i))
            name::Symbol
            if name in input_names
                local_name = gensym(name)
                top_level_locals(scope, is_array)[name] = local_name
                push!(prelude, :( $local_name = $(emit_conversion(name, is_array)) ))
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

@generated function evaluate_precompiled(p::CalcPrecompiled{TTree}, rng::AbstractRNG, context,
                                         inputs::NamedTuple{TNames}
                                        ) where {TTree, TNames}
    return emit_precompiled(TTree, Symbol[ n for n in TNames ])
end

"
Evaluates a precompiled calculation, exactly like evaluating its `CalcProgram`
  (except that its user functions were fixed when it was precompiled, so there's no `macros` parameter).
"
function calc_evaluate(p::CalcPrecompiled, rng::AbstractRNG = Random.default_rng(), on_error = calc_throw,
                       context = nothing
                       ; inputs...)::CalcValue
    try
        return evaluate_precompiled(p, rng, context, values(inputs))
    catch e
        msg = if e isa CalcError
            e.msg
        elseif e isa CalcFunctionErrors
            sprint(showerror, e)
        else
            rethrow()
        end
        return to_calc_value(on_error(CalcError(string("In `", p.program, "`: ", msg))),
                             "the error handler")
    end
end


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
        calc_evaluate(program, Random.Xoshiro(1); x = 3, a = (1, 2, 3))
        calc_evaluate(program, Random.Xoshiro(1), e -> 0; x = 3.5, a = [ 1.5, 2.5 ])
        string(program)
        # Precompiling exercises the encoder and code generator;
        #    each calculation's own code is still compiled when it's first evaluated.
        precompiled = calc_precompile(program)
        emit_precompiled(typeof(precompiled).parameters[1], Symbol[ :x, :a ])
    end

    macro_env = CalcEnvironment(inputs = (:x, ), arrays = (:a, ), chars = Dict('b' => 0), macros = true)
    macros = Dict(calc_macro_parse(:( half(v) = v / 2 )),
                  calc_macro_parse("k() = half(a_sum()) + 'b'"))
    program = calc_compile(:( half(x) * k() ), macro_env)
    calc_evaluate(program, Random.Xoshiro(1), calc_throw, macros; x = 3, a = (1, 2, 3))
    string(calc_macro_expr(:half, macros[:half]))
    precompiled = calc_precompile(program, macros)
    emit_precompiled(typeof(precompiled).parameters[1], Symbol[ :x, :a ])
    calc_evaluate(calc_precompile(calc_compile(:( x * 2 ), env)), Random.Xoshiro(1); x = 3.0)

    context_env = CalcEnvironment(inputs = (:x, ),
                                  functions = (at = CalcFunction((c, i) -> c[i], 1; needs_context = true), ))
    program = calc_compile(:( at(x) + at(1) ), context_env)
    calc_evaluate(program, Random.Xoshiro(1), calc_throw, NO_CALC_MACROS, (5, 6); x = 2)
    emit_precompiled(typeof(calc_precompile(program)).parameters[1], Symbol[ :x ])
end

end # module
