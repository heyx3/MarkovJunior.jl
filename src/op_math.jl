struct MarkovOpMath <: AbstractMarkovOp
    expr::CalcPrecompiled
end


# We have a custom calculator context to aid in `cell_perlin()`.
struct MathCalcContext{N, TAlgoContext<:AlgoCalcContext{N}}
    base::TAlgoContext
    cell_pos::CellIdx{N}
end
algo_calc_context(c::MathCalcContext) = c.base

"The `@math` Op's simplified perlin noise function"
function math_perlin_impl(ctx::MathCalcContext{N},
                          scale::CalcValue,
                          seed::Optional{CalcValue} = nothing
                         )::Float64 where {N}
    actual_seed::Int = if isnothing(seed)
        ctx.base.seed
    elseif seed isa Int64
        seed
    elseif seed isa Float64
        reinterpret(Int, seed)
    elseif seed isa Bool
        reinterpret(Int, hash(seed))
    else
        error("Unhandled: ", typeof(seed))
    end

    cell_pos::Vec{N, Float64} = ctx.cell_pos + 0.5
    noise_pos = cell_pos * convert(Float64, scale)

    return det_perlin(actual_seed, noise_pos.data)
end

const MATH_OP_ENV = CalcEnvironment(ALGO_CALC_ENV,
    inputs = tuple(:value),
    arrays = tuple(:pos),
    functions = (
        cell_perlin = CalcFunction(math_perlin_impl, 1:2, true),
    )
)

math_log_error(msg...) = begin; @logic_err("Math error: ", msg...); NaN; end
math_log_error(e::CalcInterpreter.CalcError) = math_log_error(e.msg)


function markov_algo_run(op::MarkovOpMath,
                         algo::MarkovAlgorithm, algo_state::AlgoState,
                         inherited_bias_tuple::Tuple{Vararg{AbstractMarkovBias}},
                         inherited_bias_state_tuple::Tuple,
                         # Force specialization on some data:
                         grid::CellGrid{NGrid} = algo_state.grid
                        )::Bool where {NGrid}
    markov_allocator_with_array(algo_state.allocator, size(grid), eltype(grid)) do old_values::CellGrid{NGrid}
        # Set up the calculator environment.
        copyto!(old_values, grid)
        global_calc_context = AlgoCalcContext(algo, algo_state, old_values)

        # Generate the new values.
        V = CellIdx{NGrid}
        calc_inputs = Iterators.map(one(V):vsize(grid)) do p
            return (
                pos = p.data,
                value = old_values[p]
            )
        end
        algo_calc_evaluate_each(math_log_error, calc_inputs, op.expr,
                                global_calc_context,
                                context_each = (inputs -> MathCalcContext(
                                    global_calc_context,
                                    CellIdx{NGrid}(inputs.pos)
                                ))
                               ) do inputs, result::CalcValue
            pos = inputs.pos
            color_f = convert(Float64, result)
            if !isnan(result)
                color_f = clamp(color_f, 0, N_CELL_TYPES-1)
                grid[pos...] = round(UInt8, color_f)
            end

            markov_opalgo_tick(algo_state, STANDARD_MIN_COMPILE_TIME_TICK_PRIORITY - 2)
            return nothing
        end

        # Update biases with the result.
        markov_opbias_update_all!(
            inherited_bias_tuple, inherited_bias_state_tuple,
            algo, algo_state,
            Box(min=one(V), size=vsize(grid)),
            old_values
        )
    end

    markov_opalgo_tick(algo_state, STANDARD_END_OF_OP_TICK_PRIORITY)
    return true
end

markov_op_reallocates_grid(::MarkovOpMath) = false

function parse_markovjunior_op(::Val{Symbol("@math")},
                               inputs::MacroParserInputs,
                               loc, expr_args, original_expr)
    if length(expr_args) != 1
        raise_parse_error(loc, inputs,
            "Expected `@math expr`, a.k.a. 1 argument! Got ",
            length(expr_args)
        )
    end

    semi_compiled = parse_markovjunior_calc(inputs, loc, expr_args[1],
                                            MATH_OP_ENV, "@math")
    fully_compiled = calc_precompile(semi_compiled)
    return MarkovOpMath(fully_compiled)
end