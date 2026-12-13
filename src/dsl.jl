##################
#  dsl_format()

dsl_format(c::Char) = c
dsl_format(u::UInt8) = (u == CELL_CODE_INVALID) ? CELL_CHAR_INVALID : CELL_TYPES[u+1].char
dsl_format(s::CellTypeSet) = string(dsl_format.(s)...)

dsl_format(i::Int) = i

dsl_format(ma::MarkovAlgorithm) = string(
    "@markovjunior '", dsl_format(ma.initial_fill), "' ",
    exists(ma.fixed_dimension) ? "$(ma.fixed_dimension) " : "",
    "begin
    ",
    iter_join(
        (:( @pragma $name $(ma.pragmas_map[name][idx]...) )
                for (name, idx) in ma.pragmas_chronological),
        "\n    "
    )...,
    "
    ",
    iter_join(
        (Expr(:macrocall, Symbol("@calc"), nothing, CalcInterpreter.calc_macro_expr(name, m))
           for (name, m) in ma.calc_macros),
        "\n    "
    )...,
    "
    ",
    iter_join(dsl_format.(ma.sequence), "\n    ")...,
    "
    end"
)


####################
#  DSL interface

mutable struct MacroParserInputs
    # Data given by the macro at the top level:
    initial_fill::Char
    fixed_dims::Optional{Int}

    # Data that operations can write into during parsing:
    min_dims::Int
    op_stack_trace::Stack{Any}
    bias_stack::Stack{Vector{AbstractMarkovBias}}
    calc_macros::OrderedDict{Symbol, CalcInterpreter.CalcMacro}
    # Every function the Ops' calculations can call, mapped to the first place one was used.
    # User functions can't take these names, because the Op's function would always win;
    #   this is checked at the end since user functions may be written after the Ops.
    op_calc_functions::Dict{Symbol, Any}
end

"
Parses a specific op (phrased in the DSL as a Julia macro expression),
  dispatching based on the op's name.
"
function parse_markovjunior_op(name_symbol_val,
                               macro_parser_inputs,
                               code_location,
                               expr_args,
                               original_expr
                              )::AbstractMarkovOp
    raise_parse_error(code_location, macro_parser_inputs,
        "Op is unknown or failed to write its parser correctly!"
    )
end

"
Parses a specific bias (phrased in the DSL as a function call),
  dispatching based on its name.
"
function parse_markovjunior_bias(name_symbol_val,
                                 macro_parser_inputs,
                                 code_location,
                                 expr_args
                                )::AbstractMarkovBias
    raise_parse_error(code_location, macro_parser_inputs,
        "Bias is unknown or failed to write its parser correctly!"
    )
end

"
Called once for every group of biases, for every type of bias in that group.
The intent is to allow new biases to add constraints on how they are used
  (e.g. throw error if more than one of themselves).

This new group is implicitly stored as `flatten(reverse(inputs.bias_stack))`,
  with each layer of `bias_stack` being an inherited set of biases (from nested sequences that each have a bias section).
Note that you must not modify the bias groups; only validate their contents!
"
markov_bias_validate(type::Type, inputs::MacroParserInputs) = nothing


#####################
#  Main Logic

"Generates a markov algorithm using our DSL"
macro markovjunior(args...)
    return markov_algo_parse(args)
end

"Parses the arguments of a `@markovjunior` macro"
function markov_algo_parse(_macro_args)::MarkovAlgorithm
    macro_args = collect(Any, _macro_args) # Will delete them as they're processed

    # Decide on the initial fill value.
    initial_fill_char::Char = 'b'
    for (i, a) in enumerate(macro_args)
        if a isa Char
            initial_fill_char = a
            deleteat!(macro_args, i)
            break
        end
    end
    initial_fill = CELL_CODE_BY_CHAR[initial_fill_char]

    # Decide on the fixed-dimension.
    dims::Optional{Int} = nothing
    for (i, a) in enumerate(macro_args)
        if a isa Int
            @bp_check a > 0 "A Markov algorithm must be at least 1D; got $a"
            dims = a

            deleteat!(macro_args, i)
            break
        end
    end

    # Grab the main sequence.
    inputs = MacroParserInputs(initial_fill, dims, get_something(dims, 1), Stack{Any}(16), Stack{Vector{AbstractMarkovBias}}(16),
                               OrderedDict{Symbol, CalcInterpreter.CalcMacro}(), Dict{Symbol, Any}())
    push!(inputs.op_stack_trace, "Main Sequence")
    main_sequence = Vector{AbstractMarkovOp}()
    pragmas_chronological = Vector{Pair{Symbol, Int}}()
    pragmas_map = Dict{Symbol, Vector{Vector{Any}}}()
    for (i, a) in enumerate(macro_args)
        if a isa Expr && a.head == :block
            main_sequence = parse_markovjunior_sequence(inputs, a.args) do location, line
                if @capture(line, @pragma prg__)
                    if (length(prg) < 1) || !isa(prg[1], Symbol)
                        raise_parse_error(line, inputs,
                                          "@pragma statement must have a name, e.g. @pragma Viz")
                    else
                        pm = get!(() -> Vector{Vector{Any}}(), pragmas_map, prg[1])
                        push!(pm, collect(Any, prg[2:end]))
                        push!(pragmas_chronological, prg[1] => length(pm))
                    end
                    return true
                else
                    return false
                end
            end
            deleteat!(macro_args, i)
            break
        end
    end

    # Finish up.
    @bp_check isempty(macro_args) "Unexpected arguments: $macro_args"
    for name in keys(inputs.calc_macros)
        if haskey(inputs.op_calc_functions, name)
            raise_parse_error(inputs.op_calc_functions[name], inputs,
                              "User function `@calc ", name, "` has the same name as a function this Op provides")
        end
    end
    if exists(inputs.fixed_dims)
        if inputs.fixed_dims < inputs.min_dims
            error("The dimensionality is fixed at ", inputs.fixed_dims, "D, ",
                    "but the operations require at least ", inputs.min_dims, "D")
        else
            inputs.min_dims = inputs.fixed_dims
        end
    end
    return MarkovAlgorithm(initial_fill, inputs.fixed_dims, inputs.min_dims,
                           main_sequence,
                           pragmas_chronological, pragmas_map,
                           inputs.calc_macros,
                           Dict{Symbol, Any}())
end
"Tries to evaluate a `@markovjunior` macro, throwing an error if that's not what was parsed"
function markov_algo_parse(syntax::Union{String, Expr})::MarkovAlgorithm
    if syntax isa String
        return markov_algo_parse(Meta.parse(syntax))
    elseif !Base.isexpr(syntax, :macrocall) || (syntax.args[1] != Symbol("@markovjunior"))
        error("Expression wasn't a `@markovjunior` macro")
    else
        return markov_algo_parse(Tuple(syntax.args[3:end]))
    end
end

#


####################################
##   Parser Utilities

"
Compiles a calculator expression (see `CalcInterpreter`) for the algorithm.

As a side effect, records your given environment into the `inputs` for later validation.
"
function parse_markovjunior_calc(inputs::MacroParserInputs, loc, expr,
                                 env::CalcInterpreter.CalcEnvironment,
                                 error_description
                                )::CalcInterpreter.CalcProgram
    # Record the current environment for later validation of all @calc statements.
    for name in Iterators.flatten((keys(env.functions), keys(env.array_functions)))
        get!(inputs.op_calc_functions, name, loc)
    end

    try
        return CalcInterpreter.calc_compile(expr, env)
    catch e
        if e isa CalcInterpreter.CalcError
            raise_parse_error(loc, inputs, error_description, " `", expr, "`: ", e.msg)
        else
            rethrow()
        end
    end
end

"Raises an error using the given LineNumberNode to point to user source"
function raise_parse_error(src::Optional{LineNumberNode}, state::MacroParserInputs, msg...)
    stringify_ast(x) = if x isa Union{Symbol, Expr}
        string(x)
    else
        x
    end
    error_args = Any[
        "ERROR at ",
        stringify_ast.(iter_join(
            reverse!(collect(state.op_stack_trace)),
            " \\\\ "
        ))...,
        ":\n\t",
        stringify_ast.(msg)...
    ]

    if isnothing(src)
        error(error_args...)
    else
        eval(Expr(:block, src, :( error($(error_args...)) )))
    end
end

function with_parser_stacktrace(to_do, inputs::MacroParserInputs, new_stack_entry)
    push!(inputs.op_stack_trace, new_stack_entry)
    try
        return to_do()
    finally
        pop!(inputs.op_stack_trace)
    end
end

"
Raises a parse error if any of the given Ops might reallocate the grid (see `markov_op_reallocates_grid()`).
Scoped Ops (like `@within_box`) should call this on their inner Ops,
  because they run them on a view of the grid.
"
function check_markovjunior_scoped_ops(inputs::MacroParserInputs, loc, op_name::String,
                                       ops::Vector{AbstractMarkovOp})
    i = findfirst(markov_op_reallocates_grid, ops)
    if exists(i)
        raise_parse_error(loc, inputs,
                          "`", op_name, "` runs its Ops on a view of the grid, so they can't reallocate it; ",
                            "but inner Op ", i, " might (e.g. through `@upscale` or `@downscale`)")
    end
    return nothing
end

"
Processes each of the given lines, tracking the most recent LineNumberNode.

First it lets your lambda handle the line, if you gave one.
You should return whether or not you handled that line.

If not, then this function looks for a macro call and assumes it's an op.

Any other unhandled lines turn into an error.
"
function parse_markovjunior_sequence(try_handle_line, inputs::MacroParserInputs, block_args)::Vector{AbstractMarkovOp}
    output = Vector{AbstractMarkovOp}()
    i = Ref(0)
    parse_markovjunior_block(block_args) do location, line
        i[] += 1
        if try_handle_line(location, line) || try_parse_markovjunior_calc!(inputs, location, line)
            # Do nothing; the line was handled.
        elseif (line isa Expr) && (line.head == :macrocall)
            with_parser_stacktrace(inputs, "Item $(i[]) `$(line.args[1])`") do
                push!(output, parse_markovjunior_op(
                    Val(line.args[1]::Symbol), inputs,
                    line.args[2]::LineNumberNode,
                    line.args[3:end], line
                ))
            end
        else
            raise_parse_error(location, inputs,
                           "Unexpected sequence expression: '", line, "'")
        end
    end
    return output
end
function parse_markovjunior_sequence(inputs::MacroParserInputs, block_args)::Vector{AbstractMarkovOp}
    return parse_markovjunior_sequence((loc, line) -> false, inputs, block_args)
end

"
If the line is a `@calc` statement, adds its user function to the algorithm and returns true.
Otherwise returns false.

These may be written anywhere an Op can, but they're global and unscoped:
  when it's written anywhere it's callable from everywhere.
"
function try_parse_markovjunior_calc!(inputs::MacroParserInputs, location, line)::Bool
    if !@capture(line, @calc calc_args__)
        return false
    elseif length(calc_args) != 1
        raise_parse_error(location, inputs,
                          "Expected a function def like `@calc name(a, b) = a+b`; got `",
                            line, "`")
    end

    (name, m) = try
        CalcInterpreter.calc_macro_parse(calc_args[1])
    catch e
        if e isa CalcInterpreter.CalcError
            raise_parse_error(location, inputs, "In `", line, "`: ", e.msg)
        else
            rethrow()
        end
    end
    if haskey(inputs.calc_macros, name)
        raise_parse_error(location, inputs,
                          "User function `@calc ", name, "` is defined more than once")
    end

    inputs.calc_macros[name] = m
    return true
end

"
Processes a bias statement/block-of-statements,
  pushing them onto the top of `inputs.bias_stack` and validating the result
  before returning it.

Make sure to pop this off the stack once you're done parsing your op!

It's recommended to use `with_parsed_markovjunior_bias_statement` instead.
"
function push_parsed_markovjunior_bias_statement(inputs::MacroParserInputs, location, biases)
    # Define how to process each statement.
    output = Vector{AbstractMarkovBias}()
    function process_line(location, line)
        with_parser_stacktrace(inputs, "Bias \"$line\"") do
            if @capture line f_Symbol(args__)
                push!(output, parse_markovjunior_bias(Val(f), inputs, location, args))
            else
                raise_parse_error(location, inputs,
                               "Invalid bias syntax! Expected a function call, got:", line)
            end
        end
    end

    # Process each statement.
    if @capture biases f_Symbol(args__)
        process_line(location, biases)
    elseif Base.isexpr(biases, :block)
        parse_markovjunior_block(process_line, biases.args)
    else
        raise_parse_error(location, inputs,
                       "Unexpected expression where bias was expected: ", biases)
    end

    # Validate the result.
    if !isempty(output)
        push!(inputs.bias_stack, output)
        for T in unique(typeof.(Iterators.flatten(inputs.bias_stack)))
            markov_bias_validate(T, inputs)
        end
    end

    return output
end

"
Parses the given group of biases, pushes them onto the stack,
  passes the new group into your lambda, then pops them off the stack again.

You should use this when parsing ops that define a `bias` section.
"
function with_parsed_markovjunior_bias_statement(to_do, inputs::MacroParserInputs,
                                                 location, expr)
    biases = push_parsed_markovjunior_bias_statement(inputs, location, expr)
    try
        return to_do(biases)
    finally
        if !isempty(biases)
            pop!(inputs.bias_stack)
        end
    end
end

"
Runs your lambda on every top-level expression that isn't a LineNumberNode,
  and includes the last LineNumberNode in each call.

Before the first LineNumberNode is hit, `nothing` is passed in place of it.
"
function parse_markovjunior_block(to_do, block_lines)
    last_src_line::Optional{LineNumberNode} = nothing
    for block_line in block_lines
        if block_line isa LineNumberNode
            last_src_line = block_line
        else
            to_do(last_src_line, block_line)
        end
    end
end

"Grabs, returns (or `nothing` if not found), and deletes the assignment expession with the given lhs"
function peel_markovjunior_block_assignment(inout_block_args, name::Symbol)::Optional
    for (i, a) in enumerate(inout_block_args)
        if Base.isexpr(a, :(=)) && a.args[1] == name
            value = a.args[2]
            deleteat!(inout_block_args, i)
            return value
        end
    end
    return nothing
end