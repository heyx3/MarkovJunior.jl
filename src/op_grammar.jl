#NOTE: this file takes some things from op_rewrite.jl, op_scale.jl, and op_sequence.jl,
#   and should be included after them.


##################
#  Calculations

"
What a `@grammar` calculation can reference.

* `size`: the current region's resolution, as an array (so `size(y)`, `size_max()`, `size_max_axis()`, etc).
* `ndims`: the number of dimensions, i.e. `size_len()`.
* `grid_size`: the whole grid's size, as an array (so `grid_size(y)`, `grid_size_max()`, `grid_size_min_axis()`, etc).
* `depth`: how many expansions led to the current region (0 for the start symbol).
* The axis names `x`, `y`, `z`, and `w` (see `CALC_AXIS_CONSTANTS`).
* The algorithm's user functions (from `@calc`), looked up whenever they're called.
"
const GRAMMAR_CALC_ENV = CalcEnvironment(
    constants = CALC_AXIS_CONSTANTS,
    inputs = (:depth, :ndims),
    arrays = (:size, :grid_size),
    macros = true
)
"The calculations for a child's size also get `len`, the length of the parent region along the axis"
const GRAMMAR_CALC_SIZE_ENV = CalcEnvironment(
    constants = CALC_AXIS_CONSTANTS,
    inputs = (:depth, :ndims, :len),
    arrays = (:size, :grid_size),
    macros = true
)

"`place()` boxes get the same inputs as other `@grammar` calculations, plus the box inputs for each axis"
const GRAMMAR_CALC_BOX_ENV = CalcEnvironment(
    constants = CALC_AXIS_CONSTANTS,
    inputs = (:depth, :ndims, CALC_BOX_AXIS_INPUTS...),
    arrays = (:size, :grid_size),
    macros = true
)

"
Regions nested deeper than this become errors, painted with `GRAMMAR_ERROR_COLOR`,
  so rules that recurse forever (e.g. `A => B`, `B => A`) can't hang the run.
Regions at the same depth never overlap, so the expansion does at most `grid area * max depth` steps.
"
const GRAMMAR_MAX_DEPTH = 1000
const GRAMMAR_ERROR_COLOR = CELL_CODE_BY_CHAR['M']
"A leaf's rule index meaning the region went past `GRAMMAR_MAX_DEPTH`"
const GRAMMAR_ERROR_RULE_INDEX = 0

"
The most dimensions a grid can have under `@grammar`,
  as sets of axes are stored with one bit per axis in a `UInt32`.
"
const GRAMMAR_MAX_DIMENSIONS = 8 * sizeof(UInt32)

"Logs a problem with a `@grammar` during a run, without stopping the algorithm"
grammar_log_error(msg...) = println(stderr, "@grammar error: ", msg...)


##################
#  Rules

"
Indices into `MarkovOpGrammar.symbols` will sometimes use this sentinel
  to represent a special underscore `_` symbol for leaf nodes which leave the grid unchanged.
"
const GRAMMAR_UNTOUCHED_SYMBOL_INDEX = 0

"
A child region of a `split()`, `repeat()`, or `inset()`:
  the symbol it expands into, and (except for `inset()`) its size along the axis.
"
struct GrammarChild
    symbol_index::Int # Underscore symbol represented by `GRAMMAR_UNTOUCHED_SYMBOL_INDEX`
    size::CalcProgram
    is_weight::Bool # If true, the 'size' is actually a relative weight for how much parent space we occupy
                    # If false, the 'size' is a literal size in pixels
end

"Splits the region along an axis into a sequence of children"
struct GrammarSplit
    axis::CalcProgram # Negative to lay the children out in reverse
    children::Vector{GrammarChild}
end
"""
How a `repeat()` uses the space left over by its copies.

* `stretch`: the copies grow.
* `spread`: the separators grow.
* `before`, `after`, `around`: an extra child is added at the start, the end, or both.
"""
@bp_enum(GrammarLeftoverMode,
    stretch,
    spread,
    before,
    after,
    around
)
const GRAMMAR_LEFTOVER_CHILD_MODES = (GrammarLeftoverMode.before, GrammarLeftoverMode.after,
                                      GrammarLeftoverMode.around)

"Where the space left over by a `repeat()` goes"
struct GrammarLeftover
    mode::E_GrammarLeftoverMode
    # The extra child's symbol index (or `GRAMMAR_UNTOUCHED_SYMBOL_INDEX`), for the modes that add one.
    symbol_index::Int
end

"Fills the region along an axis with as many copies of a child as will fit, optionally with separators"
struct GrammarRepeat
    axis::CalcProgram
    child::GrammarChild
    child_per_copy::Bool # If true, the size is evaluated again for every copy
    separator::Optional{GrammarChild} # Goes between each pair of copies
    separator_per_copy::Bool
    leftover::GrammarLeftover
end

"
One face of a box (an axis, negated for the face at the low end of it),
  and the symbol that should cover it instead of the default
"
struct GrammarFace
    face::CalcProgram
    symbol_index::Int
end

"An `inset()` amount along one axis, which may be different on the low and high sides"
struct GrammarInsetAmount
    min::CalcProgram
    max::Optional{CalcProgram} # If `nothing`, the `min` amount is used for both sides
end
"Splits the region into a shell (one box per face) and a core"
struct GrammarInset
    # Either one amount for every axis, or one amount per axis (missing axes use 0).
    amounts::Vector{GrammarInsetAmount}
    per_axis::Bool
    shell_symbol_index::Int
    core_symbol_index::Int
    faces::Vector{GrammarFace} # Faces covered by something other than the shell symbol
end

"Places a box inside the region; the rest is split into one box per face, like `inset()`"
struct GrammarPlace
    box::CalcBox # Relative to the region, in `GRAMMAR_CALC_BOX_ENV`
    inner_symbol_index::Int
    outer_symbol_index::Int
    faces::Vector{GrammarFace}
end

"
Expands one part of the region (the low half along each axis, or the high half for negative axes),
  then mirrors it onto the rest of the region.
"
struct GrammarMirror
    axes::Vector{CalcProgram}
    axes_is_list::Bool
    symbol_index::Int
    # If true, only the layout is mirrored, and the mirrored leaves run (and pick colors) independently.
    # Otherwise the source's final pixels are copied.
    layout::Bool
end
"Expands into a different symbol, covering the same region"
struct GrammarRename
    symbol_index::Int
end
"Fills the region with one color"
struct GrammarColor
    color::UInt8
end
"Leaves the region untouched"
struct GrammarKeep end
"Stretches a block of colors over the region (using nearest-neighbor sampling)"
struct GrammarBlock
    block::Array{UpscaleCellDest}
end
"Runs Ops within the region, like `@within_box`"
struct GrammarOps
    ops::Vector{AbstractMarkovOp}
end

const GrammarProduction = Union{GrammarSplit, GrammarRepeat, GrammarInset, GrammarPlace, GrammarMirror,
                                GrammarRename, GrammarColor, GrammarKeep, GrammarBlock, GrammarOps}

"One alternative for expanding a symbol"
struct GrammarRule
    guard::Optional{CalcProgram}
    weight::CalcProgram
    production::GrammarProduction
end

const GrammarStruct = Union{GrammarChild, GrammarLeftover, GrammarFace, GrammarInsetAmount,
                            GrammarProduction, GrammarRule}
Base.:(==)(a::GrammarStruct, b::GrammarStruct) =
    (typeof(a) == typeof(b)) && all(
        f -> getfield(a, f) == getfield(b, f),
        fieldnames(typeof(a))
    )


"
A split grammar: starting from the whole grid, recursively divides it into labeled boxes,
  then paints the leaf boxes and runs Ops within them.
"
struct MarkovOpGrammar <: AbstractMarkovOp
    inherit_biases::Bool
    symbols::Vector{Symbol} # The first one is always `GRAMMAR_ROOT_SYMBOL`
    rules::Vector{Vector{GrammarRule}} # The alternatives for each symbol
end
"The symbol whose box covers the whole grid"
const GRAMMAR_ROOT_SYMBOL = :ROOT


##################
#  Running

"
A region of the grid waiting to be expanded, labeled with the index of its symbol.

A negative symbol index is a marker for the end of a `mirror()`'s source.
  `-symbol_index` is that mirror's index in `GrammarScratch.mirrors`.

Since pending regions are a stack, everything pushed after the marker (the source and its descendants)
  is fully expanded before the marker is popped, and that's when the mirror gets finished.
"
struct GrammarRegion{N}
    symbol_index::Int
    min::CellIdx{N}
    max::CellIdx{N}
    depth::Int
end
grammar_region_size(r::GrammarRegion) = r.max - r.min + one(Int32)

"A region which finished expanding, and the rule which turned it into a leaf"
struct GrammarLeafRegion{N}
    symbol_index::Int
    # Index into the symbol's rules.
    # Two values aren't real rules: `GRAMMAR_ERROR_RULE_INDEX` if the region went too deep,
    #   and `GRAMMAR_MIRROR_RULE_INDEX` if this is a pixel mirror's copy step rather than a region to paint.
    rule_index::Int
    min::CellIdx{N}
    max::CellIdx{N}
    # A bit per axis the leaf was mirrored along, by layout mirrors.
    # For a pixel mirror, it's instead the axes whose source is the high half.
    mirror_parity_axes::UInt32
    mirror_axes::UInt32 # For a pixel mirror, a bit per axis it mirrors along
end
GrammarLeafRegion{N}(symbol_index, rule_index, min, max) where {N} = GrammarLeafRegion{N}(
    symbol_index, rule_index, min, max,
    zero(UInt32), zero(UInt32)
)
"A leaf's rule index meaning it copies one part of the region onto the rest, for a `mirror()`"
const GRAMMAR_MIRROR_RULE_INDEX = -1

"A `mirror()` whose source part is being expanded"
struct GrammarMirrorState{N}
    symbol_index::Int
    min::CellIdx{N}
    max::CellIdx{N}
    axes::UInt32 # A bit per axis
    source_high::UInt32 # A bit per axis whose source is the high half
    layout::Bool
    first_leaf_index::Int # Into `GrammarScratch.leaves`; the source part starts here
end

"Temporary buffers for expanding a grammar"
struct GrammarScratch{N}
    pending::Vector{GrammarRegion{N}} # A stack, so the tree gets expanded depth-first
    leaves::Vector{GrammarLeafRegion{N}}
    weights::Vector{Float64}
    sizes::Vector{Float64}
    lengths::Vector{Int}
    symbol_indices::Vector{Int} # The symbol index of each child in `sizes`, for `repeat()`
    face_symbol_indices::Vector{Int} # The symbol index of each face (low then high side, for each axis)
    mirrors::Vector{GrammarMirrorState{N}}
end

"Everything needed to expand one region"
struct GrammarContext{N}
    op::MarkovOpGrammar
    rng::PRNG
    region::GrammarRegion{N}
    grid_size::CellIdx{N}
    scratch::GrammarScratch{N}
    calc_macros::OrderedDict{Symbol, CalcMacro}
end

"Evaluates a calculation for the current region; errors are logged and replaced with `fallback`"
eval_grammar_calc(p::CalcProgram, ctx::GrammarContext, fallback::CalcValue; extra_inputs...) = calc_evaluate(
    p, ctx.rng,
    e -> begin
        grammar_log_error(e.msg, "; using ", fallback)
        fallback
    end,
    ctx.calc_macros
    ;
    size = grammar_region_size(ctx.region).data,
    grid_size = ctx.grid_size.data,
    ndims = length(ctx.grid_size),
    depth = ctx.region.depth,
    extra_inputs...
)
"Evaluates a size or weight, treating negative or non-finite values as 0"
function eval_grammar_amount(p::CalcProgram, ctx::GrammarContext; len::Int = 0)::Float64
    v = convert(Float64, eval_grammar_calc(p, ctx, 0; len=len))
    return isfinite(v) ? max(0.0, v) : 0.0
end
"Evaluates an axis, returning it and whether it's reversed, or `nothing` if it's invalid"
function eval_grammar_axis(p::CalcProgram, ctx::GrammarContext{N})::Optional{Tuple{Int, Bool}} where {N}
    v = eval_grammar_calc(p, ctx, 0)
    if !isa(v, Int) || !in(abs(v), 1:N)
        grammar_log_error("Axis `", p, "` should be an Int from 1 to ", N, " (or negated); got `", v,
                            "`. Leaving the `", ctx.op.symbols[ctx.region.symbol_index], "` region untouched")
        return nothing
    end
    return (abs(v), v < 0)
end

function markov_algo_run(op::MarkovOpGrammar,
                         algo::MarkovAlgorithm, algo_state::AlgoState,
                         inherited_biases::Tuple{Vararg{AbstractMarkovBias}},
                         inherited_bias_states::Tuple,
                         grid::CellGrid{N} = algo_state.grid
                        )::OpChangedGrid where {N}
    # Note that `N` is static, so this check compiles away.
    if N > GRAMMAR_MAX_DIMENSIONS
        error("@grammar supports at most ", GRAMMAR_MAX_DIMENSIONS, " dimensions; the grid has ", N)
    end

    # Dispatch on the allocator type before making allocations.
    (alloc -> begin

    scratch = GrammarScratch{N}(
        markov_allocator_acquire_array(alloc, (), GrammarRegion{N}),
        markov_allocator_acquire_array(alloc, (), GrammarLeafRegion{N}),
        markov_allocator_acquire_array(alloc, (), Float64),
        markov_allocator_acquire_array(alloc, (), Float64),
        markov_allocator_acquire_array(alloc, (), Int),
        markov_allocator_acquire_array(alloc, (), Int),
        markov_allocator_acquire_array(alloc, (), Int),
        markov_allocator_acquire_array(alloc, (), GrammarMirrorState{N})
    )
    try
        # Work out the whole layout, expanding depth-first from the root.
        grid_size = convert(CellIdx{N}, vsize(grid))
        push!(scratch.pending, GrammarRegion{N}(1, one(CellIdx{N}), grid_size, 0))
        n_too_deep = 0
        too_deep_symbol_index = 0
        while !isempty(scratch.pending)
            region = pop!(scratch.pending)
            if region.symbol_index < 0
                # Note that this isn't a region, but the end-marker of a mirror's source (see `GrammarRegion`).
                finish_grammar_mirror!(scratch, scratch.mirrors[-region.symbol_index])
            elseif region.depth > GRAMMAR_MAX_DEPTH
                push!(scratch.leaves, GrammarLeafRegion{N}(region.symbol_index, GRAMMAR_ERROR_RULE_INDEX,
                                                           region.min, region.max))
                n_too_deep += 1
                too_deep_symbol_index = region.symbol_index
            else
                expand_grammar_region!(GrammarContext{N}(op, algo_state.rng, region, grid_size,
                                                         scratch, algo.calc_macros))
            end
        end
        @logic_logln("Grammar expanded into ", length(scratch.leaves), " leaves")

        # Log once per run, as a runaway rule usually produces many regions.
        if n_too_deep > 0
            grammar_log_error(n_too_deep, " region(s) went past the maximum depth of ", GRAMMAR_MAX_DEPTH,
                              " (e.g. a `", op.symbols[too_deep_symbol_index], "`); do some rules recurse forever? ",
                              "They're painted '", CELL_TYPES[GRAMMAR_ERROR_COLOR + 1].char, "'")
        end

        # Paint the colors and blocks.
        total_result::OpChangedGrid = paint_grammar_leaves!(op, algo, algo_state, grid, scratch.leaves,
                                                            inherited_biases, inherited_bias_states)
        if total_result
            markov_opalgo_tick(algo_state, STANDARD_END_OF_OP_TICK_PRIORITY)
        end

        # Run the Op leaves.
        # Pixel mirrors are in here too, in tree order, so they copy their source after its Ops ran.
        for leaf in scratch.leaves
            if leaf.rule_index == GRAMMAR_ERROR_RULE_INDEX
                continue
            elseif leaf.rule_index == GRAMMAR_MIRROR_RULE_INDEX
                if copy_grammar_mirror!(algo, algo_state, grid, leaf, inherited_biases, inherited_bias_states)
                    total_result = combine_op_results(total_result, true)
                    markov_opalgo_tick(algo_state, STANDARD_END_OF_OP_TICK_PRIORITY)
                end
                continue
            end

            production = op.rules[leaf.symbol_index][leaf.rule_index].production
            if !isa(production, GrammarOps)
                continue
            end
            @logic_logln("Running ", length(production.ops), " ops for `", op.symbols[leaf.symbol_index],
                         "` within ", leaf.min, " to ", leaf.max)
            sub_grid = view(grid, ntuple(i -> leaf.min[i]:leaf.max[i], Val(N))...)
            leaf_result::OpChangedGrid = markov_opalgo_on_subgrid(
                algo, algo_state,
                sub_grid, BoxI{N}(min=leaf.min, max=leaf.max),
                op.inherit_biases, inherited_biases, inherited_bias_states
            ) do inner_biases, inner_bias_states
                # Note that since the grid can't be reallocated in here,
                #   the bias states never get replaced and are therefore type-stable.
                inner_result::OpChangedGrid = nothing
                for inner_op in production.ops
                    inner_result = combine_op_results(inner_result, markov_algo_run(
                        inner_op, algo, algo_state,
                        inner_biases, inner_bias_states
                    ))
                end
                return inner_result
            end

            total_result = combine_op_results(total_result, leaf_result)
            markov_opalgo_tick(algo_state, STANDARD_END_OF_OP_TICK_PRIORITY)
        end

        markov_opalgo_tick(algo_state, STANDARD_END_OF_OP_TICK_PRIORITY + 1)
        return total_result
    finally
        # Release allocations.
        markov_allocator_release_array(alloc, scratch.pending)
        markov_allocator_release_array(alloc, scratch.leaves)
        markov_allocator_release_array(alloc, scratch.weights)
        markov_allocator_release_array(alloc, scratch.sizes)
        markov_allocator_release_array(alloc, scratch.lengths)
        markov_allocator_release_array(alloc, scratch.symbol_indices)
        markov_allocator_release_array(alloc, scratch.face_symbol_indices)
        markov_allocator_release_array(alloc, scratch.mirrors)
    end

    end)(algo_state.allocator) # (dispatch for type-stability)
end

"
Picks one of the region's alternatives and applies it.
Alternatives whose guard fails are skipped, and so are alternatives which don't fit, without backtracking.
If none are left, the region is untouched.
"
function expand_grammar_region!(ctx::GrammarContext)
    rules = ctx.op.rules[ctx.region.symbol_index]

    # Weigh each alternative, giving 0 to the ones whose guard fails.
    weights = ctx.scratch.weights
    resize!(weights, length(rules))
    for (rule_i, rule) in enumerate(rules)
        guard_passed::Bool = if isnothing(rule.guard)
            true
        else
            guard_value = eval_grammar_calc(rule.guard, ctx, false)
            if !isa(guard_value, Bool)
                grammar_log_error("Guard `", rule.guard, "` should give true or false; got `", guard_value,
                                    "`. Treating it as false")
                false
            else
                guard_value
            end
        end
        weights[rule_i] = guard_passed ? eval_grammar_amount(rule.weight, ctx) : 0.0
    end

    # Try alternatives until one fits.
    while true
        total_weight = foldl(+, weights; init=0.0) # Unlike `sum`, always adds in the same order
        if !(total_weight > 0)
            @logic_logln("No alternative fits a `", ctx.op.symbols[ctx.region.symbol_index], "` region of size ",
                           grammar_region_size(ctx.region), "; leaving it untouched")
            return nothing
        end

        # Pick an alternative.
        remaining_weight = rand(ctx.rng) * total_weight
        rule_i = findlast(>(0), weights)
        for (i, weight) in enumerate(weights)
            remaining_weight -= weight
            if (weight > 0) && (remaining_weight < 0)
                rule_i = i
                break
            end
        end

        # Apply it, or rule it out.
        if try_expand_grammar!(rules[rule_i].production, rule_i, ctx)
            return nothing
        else
            weights[rule_i] = 0.0
        end
    end
end

"
Applies a production to the context's region, by pushing new regions and/or leaves.
Returns whether it fit the region.
"
function try_expand_grammar! end

function try_expand_grammar!(p::Union{GrammarColor, GrammarBlock, GrammarOps}, rule_i::Int,
                             ctx::GrammarContext{N})::Bool where {N}
    region = ctx.region
    push!(ctx.scratch.leaves, GrammarLeafRegion{N}(region.symbol_index, rule_i, region.min, region.max))
    return true
end
try_expand_grammar!(::GrammarKeep, rule_i::Int, ctx::GrammarContext)::Bool = true

function try_expand_grammar!(p::GrammarRename, rule_i::Int, ctx::GrammarContext{N})::Bool where {N}
    region = ctx.region
    push!(ctx.scratch.pending, GrammarRegion{N}(p.symbol_index, region.min, region.max, region.depth + 1))
    return true
end

function try_expand_grammar!(p::GrammarSplit, rule_i::Int, ctx::GrammarContext)::Bool
    axis_data = eval_grammar_axis(p.axis, ctx)
    if isnothing(axis_data)
        return false
    end
    (axis, reversed) = axis_data
    len = convert(Int, grammar_region_size(ctx.region)[axis])

    # Lay out the children.
    sizes = ctx.scratch.sizes
    resize!(sizes, length(p.children))
    for (i, child) in enumerate(p.children)
        sizes[i] = eval_grammar_amount(child.size, ctx; len=len)
    end
    if !layout_grammar_split!(sizes, p.children, len)
        return false
    end

    # Push them.
    round_grammar_sizes!(ctx.scratch.lengths, sizes, len, ctx.rng)
    push_grammar_children!(ctx, axis, reversed, i -> p.children[i].symbol_index)
    return true
end

function try_expand_grammar!(p::GrammarRepeat, rule_i::Int, ctx::GrammarContext)::Bool
    axis_data = eval_grammar_axis(p.axis, ctx)
    if isnothing(axis_data)
        return false
    end
    (axis, reversed) = axis_data
    len = convert(Int, grammar_region_size(ctx.region)[axis])

    # Evaluates a copy's (or separator's) size, or returns `nothing` if it's invalid.
    function eval_size(child::GrammarChild, min_size::Float64)::Optional{Float64}
        evaluated_size = eval_grammar_amount(child.size, ctx; len=len)
        if evaluated_size < min_size
            grammar_log_error("`repeat()` size `", child.size, "` should be ",
                                iszero(min_size) ? "at least 0" : "positive", "; got ", evaluated_size,
                                ". Leaving the `", ctx.op.symbols[ctx.region.symbol_index], "` region untouched")
            return nothing
        else
            return evaluated_size
        end
    end

    # Sizes which aren't evaluated per-copy are evaluated once, up front.
    fixed_child_size = p.child_per_copy ? 0.0 : eval_size(p.child, eps(Float64))
    if isnothing(fixed_child_size)
        return false
    end
    fixed_separator_size = (isnothing(p.separator) || p.separator_per_copy) ?
        0.0 :
        eval_size(p.separator, 0.0)
    if isnothing(fixed_separator_size)
        return false
    end

    # Add copies (and separators between them) until the next one doesn't fit.
    # Every copy should get at least one pixel, so there are never more copies than that.
    sizes = empty!(ctx.scratch.sizes)
    symbol_indices = empty!(ctx.scratch.symbol_indices)
    used = 0.0
    n_copies = 0
    while n_copies < len
        separator_size = 0.0
        if (n_copies > 0) && exists(p.separator)
            separator_size = p.separator_per_copy ? eval_size(p.separator, 0.0) : fixed_separator_size
            if isnothing(separator_size)
                return false
            end
        end
        child_size = p.child_per_copy ? eval_size(p.child, eps(Float64)) : fixed_child_size
        if isnothing(child_size)
            return false
        end

        # Allow for a little floating-point error, e.g. a size of `len/3`.
        if (used + separator_size + child_size) > (len + 1e-6)
            break
        end

        if (n_copies > 0) && exists(p.separator)
            push!(sizes, separator_size)
            push!(symbol_indices, p.separator.symbol_index)
        end
        push!(sizes, child_size)
        push!(symbol_indices, p.child.symbol_index)
        used += separator_size + child_size
        n_copies += 1
    end
    if n_copies < 1
        return false
    end

    # Hand out the leftover space.
    leftover = max(0.0, len - used)
    mode = p.leftover.mode
    if (mode == GrammarLeftoverMode.spread) && (n_copies < 2)
        mode = GrammarLeftoverMode.stretch # Nothing to spread
    end
    if mode in (GrammarLeftoverMode.stretch, GrammarLeftoverMode.spread)
        # Copies are at the odd indices, separators at the even ones.
        indices = (mode == GrammarLeftoverMode.stretch) ? (1:2:length(sizes)) : (2:2:length(sizes))
        if isnothing(p.separator)
            indices = 1:length(sizes)
        end
        total = foldl((subtotal, i) -> subtotal + sizes[i], indices; init=0.0) # Not `sum()`, which may use SIMD
        for i in indices
            sizes[i] += leftover * ((total > 0) ? (sizes[i] / total) : (1 / length(indices)))
        end
    elseif mode == GrammarLeftoverMode.before
        pushfirst!(sizes, leftover)
        pushfirst!(symbol_indices, p.leftover.symbol_index)
    elseif mode == GrammarLeftoverMode.after
        push!(sizes, leftover)
        push!(symbol_indices, p.leftover.symbol_index)
    elseif mode == GrammarLeftoverMode.around
        pushfirst!(sizes, leftover / 2)
        pushfirst!(symbol_indices, p.leftover.symbol_index)
        push!(sizes, leftover / 2)
        push!(symbol_indices, p.leftover.symbol_index)
    else
        error("Unhandled: ", mode)
    end

    # Push the children.
    round_grammar_sizes!(ctx.scratch.lengths, sizes, len, ctx.rng)
    push_grammar_children!(ctx, axis, reversed, i -> symbol_indices[i])
    return true
end

function try_expand_grammar!(p::GrammarInset, rule_i::Int, ctx::GrammarContext{N})::Bool where {N}
    region = ctx.region
    region_size = grammar_region_size(region)

    # Get the inset along each axis, on each side.
    eval_amount(c::CalcProgram) = convert(Int32, round(Int, eval_grammar_amount(c, ctx)))
    single_amount = p.per_axis ? zero(Int32) : eval_amount(p.amounts[1].min)
    min_amounts = CellIdx{N}() do axis
        if !p.per_axis
            single_amount
        elseif axis <= length(p.amounts)
            eval_amount(p.amounts[axis].min)
        else
            zero(Int32)
        end
    end
    max_amounts = CellIdx{N}() do axis
        if !p.per_axis
            single_amount
        elseif axis <= length(p.amounts)
            # Note that a single amount applies to both sides,
            #    and is only evaluated once in case it's random.
            amount = p.amounts[axis]
            isnothing(amount.max) ? min_amounts[axis] : eval_amount(amount.max)
        else
            zero(Int32)
        end
    end

    # The core can't be empty.
    if any(axis -> (min_amounts[axis] + max_amounts[axis]) >= region_size[axis], 1:N)
        return false
    end

    push_grammar_shell!(ctx, region.min + min_amounts, region.max - max_amounts,
                        p.shell_symbol_index, p.faces, p.core_symbol_index)
    return true
end

function try_expand_grammar!(p::GrammarPlace, rule_i::Int, ctx::GrammarContext{N})::Bool where {N}
    region = ctx.region
    region_size = grammar_region_size(region)

    # Calculate the box, relative to this region.
    local_box = eval_calc_box(grammar_log_error, p.box, region_size, ctx.calc_macros) do calc, axis_inputs
        eval_grammar_calc(calc, ctx, 0; axis_inputs...)
    end
    if isnothing(local_box)
        return false
    end

    # Push the inner box and the faces around it.
    inner_offset = region.min - one(Int32)
    push_grammar_shell!(ctx,
                        inner_offset + min_inclusive(local_box), inner_offset + max_inclusive(local_box),
                        p.outer_symbol_index, p.faces, p.inner_symbol_index)
    return true
end

grammar_has_axis(mask::UInt32, axis::Integer) = !iszero(mask & (one(UInt32) << (axis - 1)))

"
Gets the source part of a mirrored region: along each mirrored axis, the low half
  (or the high half if that axis is in `source_high`), rounded up so it includes any middle slice.
"
function grammar_mirror_source(min::CellIdx{N}, max::CellIdx{N}, axes::UInt32, source_high::UInt32
                              )::Tuple{CellIdx{N}, CellIdx{N}} where {N}
    half(a) = convert(Int32, cld(max[a] - min[a] + 1, 2))
    return (
        CellIdx{N}(a -> (grammar_has_axis(axes, a) && grammar_has_axis(source_high, a)) ?
                          (max[a] - half(a) + one(Int32)) :
                          min[a]),
        CellIdx{N}(a -> (grammar_has_axis(axes, a) && !grammar_has_axis(source_high, a)) ?
                          (min[a] + half(a) - one(Int32)) :
                          max[a])
    )
end

function try_expand_grammar!(p::GrammarMirror, rule_i::Int, ctx::GrammarContext{N})::Bool where {N}
    region = ctx.region

    # Gather the axes as bit-masks.
    axes = zero(UInt32)
    source_high = zero(UInt32)
    for axis_calc in p.axes
        axis_data = eval_grammar_axis(axis_calc, ctx)
        if isnothing(axis_data)
            return false
        end
        (axis, reversed) = axis_data

        bit = one(UInt32) << (axis - 1)
        axes |= bit
        source_high = reversed ? (source_high | bit) : (source_high & ~bit)
    end

    # Expand the source, followed by a marker which finishes the mirror once the source is fully expanded.
    scratch = ctx.scratch
    push!(scratch.mirrors, GrammarMirrorState{N}(region.symbol_index, region.min, region.max,
                                                 axes, source_high, p.layout,
                                                 length(scratch.leaves) + 1))
    push!(scratch.pending, GrammarRegion{N}(-length(scratch.mirrors), region.min, region.max, region.depth))
    if p.symbol_index != GRAMMAR_UNTOUCHED_SYMBOL_INDEX
        (source_min, source_max) = grammar_mirror_source(region.min, region.max, axes, source_high)
        push!(scratch.pending, GrammarRegion{N}(p.symbol_index, source_min, source_max, region.depth + 1))
    end
    return true
end

"Called once a mirror's source is fully expanded, to mirror it onto the rest of the region"
function finish_grammar_mirror!(scratch::GrammarScratch{N}, mirror::GrammarMirrorState{N}) where {N}
    # Pixel mirrors copy the source once its Ops have run, so they're a leaf after the source's leaves.
    if !mirror.layout
        push!(scratch.leaves, GrammarLeafRegion{N}(mirror.symbol_index, GRAMMAR_MIRROR_RULE_INDEX,
                                                   mirror.min, mirror.max,
                                                   mirror.source_high, mirror.axes))
        return nothing
    end

    # Layout mirrors copy the source's leaves onto each other part of the region,
    #   where each part is the reflection along a different subset of the axes.
    (source_min, source_max) = grammar_mirror_source(mirror.min, mirror.max, mirror.axes, mirror.source_high)
    reflect(axis, pos) = mirror.min[axis] + mirror.max[axis] - pos
    last_source_leaf_index = length(scratch.leaves)
    reflected_axes = mirror.axes
    while !iszero(reflected_axes)
        for leaf_i in mirror.first_leaf_index:last_source_leaf_index
            leaf = scratch.leaves[leaf_i]

            # Reflect the leaf, then cut off any part that overlaps the source (e.g. a middle slice).
            new_min = CellIdx{N}() do axis
                if !grammar_has_axis(reflected_axes, axis)
                    leaf.min[axis]
                elseif grammar_has_axis(mirror.source_high, axis)
                    reflect(axis, leaf.max[axis])
                else
                    max(reflect(axis, leaf.max[axis]), source_max[axis] + one(Int32))
                end
            end
            new_max = CellIdx{N}() do axis
                if !grammar_has_axis(reflected_axes, axis)
                    leaf.max[axis]
                elseif grammar_has_axis(mirror.source_high, axis)
                    min(reflect(axis, leaf.min[axis]), source_min[axis] - one(Int32))
                else
                    reflect(axis, leaf.min[axis])
                end
            end

            if all(axis -> new_min[axis] <= new_max[axis], 1:N)
                push!(scratch.leaves, GrammarLeafRegion{N}(leaf.symbol_index, leaf.rule_index, new_min, new_max,
                                                           leaf.mirror_parity_axes ⊻ reflected_axes, leaf.mirror_axes))
            end
        end

        # Move on to the next subset of the axes.
        reflected_axes = (reflected_axes - one(UInt32)) & mirror.axes
    end

    return nothing
end

"Copies a pixel mirror's source onto the rest of its region, returning whether any pixels changed"
function copy_grammar_mirror!(algo::MarkovAlgorithm, algo_state::AlgoState,
                              grid::CellGrid{N}, leaf::GrammarLeafRegion{N},
                              biases::Tuple, bias_states::Tuple)::Bool where {N}
    (source_min, source_max) = grammar_mirror_source(leaf.min, leaf.max, leaf.mirror_axes, leaf.mirror_parity_axes)

    # The biases need to know what changed, so remember the pixels from before.
    box_ranges = ntuple(axis -> leaf.min[axis]:leaf.max[axis], Val(N))
    previous_pixels::Optional{Array{UInt8, N}} = if isempty(biases)
        nothing
    else
        markov_allocator_acquire_array(algo_state.allocator, length.(box_ranges), UInt8)
    end
    try
        if exists(previous_pixels)
            previous_pixels .= @view grid[box_ranges...]
        end

        # Pixels outside the source get reflected into it.
        changed = false
        for pos::CellIdx{N} in leaf.min:leaf.max
            source_pos = CellIdx{N}() do axis
                if (pos[axis] < source_min[axis]) || (pos[axis] > source_max[axis])
                    leaf.min[axis] + leaf.max[axis] - pos[axis]
                else
                    pos[axis]
                end
            end
            if grid[pos] != grid[source_pos]
                grid[pos] = grid[source_pos]
                changed = true
            end
        end

        if changed && exists(previous_pixels)
            markov_opbias_update_all!(biases, bias_states, algo, algo_state,
                                      BoxI{N}(min=leaf.min, max=leaf.max), previous_pixels)
        end
        return changed
    finally
        if exists(previous_pixels)
            markov_allocator_release_array(algo_state.allocator, previous_pixels)
        end
    end
end

"
Pushes a core box, and a shell around it split into one box per face.
The edges and corners of the shell go to the faces along the lowest axis.
Faces which are empty get skipped.
"
function push_grammar_shell!(ctx::GrammarContext{N}, core_min::CellIdx{N}, core_max::CellIdx{N},
                             shell_symbol_index::Int, faces::Vector{GrammarFace}, core_symbol_index::Int) where {N}
    region = ctx.region

    # Get each face's symbol: for axis `a`, the low face is at `2a - 1` and the high face at `2a`.
    face_symbol_indices = ctx.scratch.face_symbol_indices
    resize!(face_symbol_indices, 2 * N)
    fill!(face_symbol_indices, shell_symbol_index)
    for face in faces
        axis_data = eval_grammar_axis(face.face, ctx)
        if isnothing(axis_data)
            continue
        end
        (axis, is_min_side) = axis_data
        face_symbol_indices[(2 * axis) - (is_min_side ? 1 : 0)] = face.symbol_index
    end

    # Push in reverse order, so that the faces get expanded before the core.
    if core_symbol_index != GRAMMAR_UNTOUCHED_SYMBOL_INDEX
        push!(ctx.scratch.pending, GrammarRegion{N}(core_symbol_index, core_min, core_max, region.depth + 1))
    end
    # Along axes before the face's own axis, the face is cut down to the core,
    #    so the edges and corners go to the earlier faces.
    face_range(axis, face_axis) = if axis < face_axis
        (core_min[axis], core_max[axis])
    else
        (region.min[axis], region.max[axis])
    end
    for face_axis in N:-1:1
        for is_max_side in (true, false)
            symbol_index = face_symbol_indices[(2 * face_axis) - (is_max_side ? 0 : 1)]
            if symbol_index == GRAMMAR_UNTOUCHED_SYMBOL_INDEX
                continue
            end

            face_min = CellIdx{N}() do axis
                if axis == face_axis
                    is_max_side ? (core_max[axis] + one(Int32)) : region.min[axis]
                else
                    face_range(axis, face_axis)[1]
                end
            end
            face_max = CellIdx{N}() do axis
                if axis == face_axis
                    is_max_side ? region.max[axis] : (core_min[axis] - one(Int32))
                else
                    face_range(axis, face_axis)[2]
                end
            end
            if face_min[face_axis] <= face_max[face_axis]
                push!(ctx.scratch.pending, GrammarRegion{N}(symbol_index, face_min, face_max, region.depth + 1))
            end
        end
    end

    return nothing
end

"
Turns the evaluated sizes of a split's children (pixels or weights)
  into pixel sizes which add up to `total`, in place.
Weighted children share the space left over by the pixel-sized ones;
  if there are no weighted children, the pixel sizes are stretched to fill the space.
Returns false if the pixel sizes are too big to fit.
"
function layout_grammar_split!(sizes::Vector{Float64}, children::Vector{GrammarChild}, total::Int)::Bool
    total_pixels = 0.0
    total_weight = 0.0
    n_weighted = 0
    for (size, child) in zip(sizes, children)
        if child.is_weight
            total_weight += size
            n_weighted += 1
        else
            total_pixels += size
        end
    end

    leftover = total - total_pixels
    if leftover < -1e-6
        return false
    end
    leftover = max(0.0, leftover)

    if n_weighted > 0
        for (i, child) in enumerate(children)
            if child.is_weight
                sizes[i] = leftover * ((total_weight > 0) ? (sizes[i] / total_weight) : (1 / n_weighted))
            end
        end
    elseif total_pixels > 0
        sizes .*= total / total_pixels
    else
        return false
    end
    return true
end

"
Rounds the sizes into integers which add up to `total`,
  using the largest-remainder method with random tie-breaks.
The sizes are modified in the process.
"
function round_grammar_sizes!(out::Vector{Int}, sizes::Vector{Float64}, total::Int, rng::PRNG)
    resize!(out, length(sizes))
    for i in 1:length(sizes)
        out[i] = floor(Int, sizes[i])
        sizes[i] -= out[i]
    end

    for _ in 1:(total - sum(out))
        best_i = 0
        best_remainder = -Inf
        n_tied = 0
        for (i, remainder) in enumerate(sizes)
            if remainder > best_remainder
                (best_i, best_remainder, n_tied) = (i, remainder, 1)
            elseif remainder == best_remainder
                # Reservoir sampling, so every tied size is equally likely.
                n_tied += 1
                if rand(rng, 1:n_tied) == 1
                    best_i = i
                end
            end
        end
        out[best_i] += 1
        sizes[best_i] = -Inf
    end
    return nothing
end

"
Pushes children laid out along an axis, using the lengths in `ctx.scratch.lengths`.
They're pushed in reverse, so they get expanded in order.
Empty children, and children which are `_`, are skipped.
"
function push_grammar_children!(ctx::GrammarContext{N}, axis::Int, reversed::Bool, get_symbol_index) where {N}
    region = ctx.region
    lengths = ctx.scratch.lengths

    # Walk backwards through the children, starting from the end of the axis where the last child goes.
    pos::Int32 = reversed ? region.min[axis] : region.max[axis]
    for child_i in length(lengths):-1:1
        len = convert(Int32, lengths[child_i])
        (child_start, child_end) = if reversed
            (pos, pos + len - one(Int32))
        else
            (pos - len + one(Int32), pos)
        end
        pos = reversed ? (child_end + one(Int32)) : (child_start - one(Int32))

        symbol_index = get_symbol_index(child_i)
        if (len > 0) && (symbol_index != GRAMMAR_UNTOUCHED_SYMBOL_INDEX)
            child_min = CellIdx{N}(other_axis -> (other_axis == axis) ? child_start : region.min[other_axis])
            child_max = CellIdx{N}(other_axis -> (other_axis == axis) ? child_end : region.max[other_axis])
            push!(ctx.scratch.pending, GrammarRegion{N}(symbol_index, child_min, child_max, region.depth + 1))
        end
    end

    return nothing
end

"Paints every color and block leaf, then updates the biases. Returns whether any pixels changed."
function paint_grammar_leaves!(op::MarkovOpGrammar, algo::MarkovAlgorithm, algo_state::AlgoState,
                               grid::CellGrid{N}, leaves::Vector{GrammarLeafRegion{N}},
                               biases::Tuple, bias_states::Tuple)::Bool where {N}
    # The biases need to know what changed, so remember the pixels from before.
    previous_pixels::Optional{Array{UInt8, N}} = if isempty(biases)
        nothing
    else
        markov_allocator_acquire_array(algo_state.allocator, size(grid), UInt8)
    end
    try
        if exists(previous_pixels)
            copyto!(previous_pixels, grid)
        end

        # Fills a leaf with one color, returning whether any pixels changed.
        function fill_leaf!(leaf, color::UInt8)::Bool
            leaf_changed = false
            for pos::CellIdx{N} in leaf.min:leaf.max
                if grid[pos] != color
                    grid[pos] = color
                    leaf_changed = true
                end
            end
            return leaf_changed
        end

        changed = false
        for leaf in leaves
            if leaf.rule_index == GRAMMAR_ERROR_RULE_INDEX
                changed |= fill_leaf!(leaf, GRAMMAR_ERROR_COLOR)
            elseif leaf.rule_index == GRAMMAR_MIRROR_RULE_INDEX
                # Done after the Op leaves run.
            else
                production = op.rules[leaf.symbol_index][leaf.rule_index].production
                if production isa GrammarColor
                    changed |= fill_leaf!(leaf, production.color)
                elseif production isa GrammarBlock
                    changed |= paint_grammar_block!(grid, leaf.min, leaf.max, leaf.mirror_parity_axes, production.block,
                                                    algo_state.rng)
                end
            end
        end

        if changed && exists(previous_pixels)
            markov_opbias_update_all!(biases, bias_states, algo, algo_state,
                                      BoxI{N}(min=one(CellIdx{N}), max=convert(CellIdx{N}, vsize(grid))),
                                      previous_pixels)
        end
        return changed
    finally
        if exists(previous_pixels)
            markov_allocator_release_array(algo_state.allocator, previous_pixels)
        end
    end
end

"
Stretches the block over the given area of the grid, returning whether any pixels changed.
`flips` has a bit for each axis the block should be reflected along.
"
function paint_grammar_block!(grid::CellGrid{N}, area_min::CellIdx{N}, area_max::CellIdx{N}, flips::UInt32,
                              block::Array{UpscaleCellDest, NBlock}, rng::PRNG
                             )::Bool where {N, NBlock}
    area_size = area_max - area_min + one(Int32)
    changed = false
    for pos::CellIdx{N} in area_min:area_max
        local_pos = CellIdx{N}() do a
            grammar_has_axis(flips, a) ? (area_max[a] - pos[a]) : (pos[a] - area_min[a])
        end
        # Block axes past the grid's dimensions have size 1, which is enforced while parsing.
        block_idx = Vec{NBlock, Int32}() do a
            if a > N
                one(Int32)
            else
                convert(Int32, 1 + div(convert(Int, local_pos[a]) * size(block, a), convert(Int, area_size[a])))
            end
        end
        old_value = grid[pos]
        new_value = pick_upscale_value(block[block_idx], old_value, rng)
        if new_value != old_value
            grid[pos] = new_value
            changed = true
        end
    end
    return changed
end

# The inner Ops are rejected at parse-time if they reallocate.
markov_op_reallocates_grid(op::MarkovOpGrammar) = any(op.rules) do symbol_rules
    any(symbol_rules) do rule
        (rule.production isa GrammarOps) && any(markov_op_reallocates_grid, rule.production.ops)
    end
end


##################
#  DSL

dsl_format_grammar_symbol(op::MarkovOpGrammar, i::Int) = if i == GRAMMAR_UNTOUCHED_SYMBOL_INDEX
    "_"
else
    string(op.symbols[i])
end
dsl_format_grammar_child(op::MarkovOpGrammar, c::GrammarChild; per_copy::Bool = false) = string(
    dsl_format_grammar_symbol(op, c.symbol_index),
    if c.is_weight && !per_copy && is_default_grammar_weight(c.size)
        "" # A bare child has a weight of 1
    else
        "($(c.is_weight ? "w=" : "")$(per_copy ? "each" : "")(" * string(c.size) * "))"
    end
)
dsl_format_grammar_faces(op::MarkovOpGrammar, faces::Vector{GrammarFace}) = string(
    (", ($(f.face)) => $(dsl_format_grammar_symbol(op, f.symbol_index))" for f in faces)...
)
"Formats one value per axis (as a list), or one value for all of them"
dsl_format_grammar_per_axis(values::Vector, is_list::Bool) = if is_list
    string("[", iter_join(Iterators.map(dsl_format_grammar_value, values), ", ")..., "]")
else
    dsl_format_grammar_value(values[1])
end
dsl_format_grammar_value(c::CalcProgram) = "($c)"
dsl_format_grammar_value(a::GrammarInsetAmount) = if isnothing(a.max)
    "($(a.min))"
else
    "[($(a.min)), ($(a.max))]"
end
dsl_format_grammar(op::MarkovOpGrammar, p::GrammarSplit) = string(
    "split((", p.axis, "), ",
    iter_join(Iterators.map(c -> dsl_format_grammar_child(op, c), p.children), ", ")...,
    ")"
)
dsl_format_grammar(op::MarkovOpGrammar, p::GrammarRepeat) = string(
    "repeat((", p.axis, "), ", dsl_format_grammar_child(op, p.child; per_copy=p.child_per_copy),
    if isnothing(p.separator)
        ""
    else
        string(", ", dsl_format_grammar_child(op, p.separator; per_copy=p.separator_per_copy))
    end,
    if p.leftover.mode == GrammarLeftoverMode.stretch
        ""
    elseif p.leftover.mode in GRAMMAR_LEFTOVER_CHILD_MODES
        "; leftover=$(p.leftover.mode)($(dsl_format_grammar_symbol(op, p.leftover.symbol_index)))"
    else
        "; leftover=$(p.leftover.mode)"
    end,
    ")"
)
dsl_format_grammar(op::MarkovOpGrammar, p::GrammarInset) = string(
    "inset(",
    dsl_format_grammar_per_axis(p.amounts, p.per_axis),
    ", ", dsl_format_grammar_symbol(op, p.shell_symbol_index),
    ", ", dsl_format_grammar_symbol(op, p.core_symbol_index),
    dsl_format_grammar_faces(op, p.faces),
    ")"
)
dsl_format_grammar(op::MarkovOpGrammar, p::GrammarPlace) = string(
    "place(",
    dsl_format(p.box),
    ", ", dsl_format_grammar_symbol(op, p.inner_symbol_index),
    ", ", dsl_format_grammar_symbol(op, p.outer_symbol_index),
    dsl_format_grammar_faces(op, p.faces),
    ")"
)
dsl_format_grammar(op::MarkovOpGrammar, p::GrammarMirror) = string(
    "mirror(",
    dsl_format_grammar_per_axis(p.axes, p.axes_is_list),
    ", ", dsl_format_grammar_symbol(op, p.symbol_index),
    p.layout ? ", layout" : "",
    ")"
)
dsl_format_grammar(op::MarkovOpGrammar, p::GrammarRename) = dsl_format_grammar_symbol(op, p.symbol_index)
dsl_format_grammar(op::MarkovOpGrammar, p::GrammarColor) = "'$(dsl_format(p.color))'"
dsl_format_grammar(op::MarkovOpGrammar, p::GrammarKeep) = "_"
dsl_format_grammar(op::MarkovOpGrammar, p::GrammarBlock) =
    dsl_format_rewrite_md_array(dsl_format_rewrite_dest, p.block)
dsl_format_grammar(op::MarkovOpGrammar, p::GrammarOps) = string(
    "begin\n        ",
    iter_join(Iterators.map(dsl_format, p.ops), "\n        ")...,
    "\n    end"
)

is_default_grammar_weight(w::CalcProgram) = calc_is_constant(w) && (calc_constant_value(w) == 1)

dsl_format_grammar(op::MarkovOpGrammar, symbol_index::Int, rule::GrammarRule) = string(
    op.symbols[symbol_index],
    isnothing(rule.guard) ? "" : "(($(rule.guard)))",
    " => ",
    dsl_format_grammar(op, rule.production),
    is_default_grammar_weight(rule.weight) ? "" : " *($(rule.weight))"
)

dsl_format(op::MarkovOpGrammar) = string(
    "@grammar ",
    op.inherit_biases ? "inherit_biases " : "",
    "begin\n    ",
    iter_join(
        (dsl_format_grammar(op, symbol_index, rule)
           for (symbol_index, symbol_rules) in enumerate(op.rules)
             for rule in symbol_rules),
        "\n    "
    )...,
    "\nend"
)


"Finds the index of a symbol, or `GRAMMAR_UNTOUCHED_SYMBOL_INDEX` for `_`"
function parse_markovjunior_grammar_symbol(inputs::MacroParserInputs, loc, expr,
                                           symbol_lookup::Dict{Symbol, Int})::Int
    if expr == :_
        return GRAMMAR_UNTOUCHED_SYMBOL_INDEX
    elseif !isa(expr, Symbol)
        raise_parse_error(loc, inputs, "Expected a symbol (or `_`); got `", expr, "`")
    elseif !haskey(symbol_lookup, expr)
        raise_parse_error(loc, inputs, "Unknown symbol `", expr, "`; every symbol needs at least one rule")
    else
        return symbol_lookup[expr]
    end
end

"Parses a child like `Room` or `Room()` (a weight of 1), `Room(3)`, or `Room(w=2)`"
function parse_markovjunior_grammar_child(inputs::MacroParserInputs, loc, expr,
                                          symbol_lookup::Dict{Symbol, Int}
                                          ;
                                          allow_weight::Bool)::GrammarChild
    # Split the name from the size.
    nameExpr = nothing
    sizeExpr = nothing
    if expr isa Symbol
        nameExpr = expr
    elseif !@capture(expr, nameExpr_()) && !@capture(expr, nameExpr_(sizeExpr_))
        raise_parse_error(loc, inputs, "Expected a child like `Room`, `Room(3)`, or `Room(w=2)`; got `", expr, "`")
    end
    symbol_index = parse_markovjunior_grammar_symbol(inputs, loc, nameExpr, symbol_lookup)

    # Interpret the size.
    if @capture(sizeExpr, each(__))
        raise_parse_error(loc, inputs, "Only the children of `repeat()` can use `each(...)`; got `", expr, "`")
    elseif isnothing(sizeExpr)
        if !allow_weight
            raise_parse_error(loc, inputs, "Child `", expr, "` needs a size in pixels, like `", nameExpr, "(3)`")
        end
        return GrammarChild(symbol_index, calc_compile(1, GRAMMAR_CALC_SIZE_ENV), true)
    elseif Base.isexpr(sizeExpr, :kw)
        if sizeExpr.args[1] != :w
            raise_parse_error(loc, inputs, "A child's weight is written `w=...`; got `", expr, "`")
        elseif !allow_weight
            raise_parse_error(loc, inputs, "Child `", expr, "` needs a size in pixels, not a weight")
        end
        weight = parse_markovjunior_calc(inputs, loc, sizeExpr.args[2], GRAMMAR_CALC_SIZE_ENV, "Weight")
        return GrammarChild(symbol_index, weight, true)
    else
        pixel_size = parse_markovjunior_calc(inputs, loc, sizeExpr, GRAMMAR_CALC_SIZE_ENV, "Size")
        return GrammarChild(symbol_index, pixel_size, false)
    end
end

"
Parses a `repeat()` child like `Room(3)` or `Room(each(3:5))`,
  returning whether its size should be evaluated once per copy
"
function parse_markovjunior_grammar_repeat_child(inputs::MacroParserInputs, loc, expr,
                                                 symbol_lookup::Dict{Symbol, Int}
                                                )::Tuple{GrammarChild, Bool}
    nameExpr = nothing
    eachArgs = nothing
    per_copy = @capture(expr, nameExpr_(each(eachArgs__)))
    if per_copy
        if length(eachArgs) != 1
            raise_parse_error(loc, inputs, "Expected `each(size)`; got `", expr.args[2], "`")
        end
        expr = Expr(:call, nameExpr, eachArgs[1])
    end

    child = parse_markovjunior_grammar_child(inputs, loc, expr, symbol_lookup; allow_weight=false)
    return (child, per_copy)
end

"
Separates a production's arguments into positional and keyword ones,
  checking that the keywords are allowed and not repeated
"
function parse_markovjunior_grammar_call_args(inputs::MacroParserInputs, loc, expr::Expr,
                                              allowed_keywords::Tuple{Vararg{Symbol}}
                                             )::Tuple{Vector{Any}, Dict{Symbol, Any}}
    positional = Any[ ]
    keywords = Dict{Symbol, Any}()
    function add_keyword(kw)
        if !Base.isexpr(kw, :kw) || !isa(kw.args[1], Symbol)
            raise_parse_error(loc, inputs, "Expected a keyword argument like `name=value`; got `", kw, "`")
        end

        (name, value) = kw.args
        if !in(name, allowed_keywords)
            raise_parse_error(loc, inputs, "`", expr.args[1], "()` has no `", name, "` parameter",
                                isempty(allowed_keywords) ? "" : string(
                                    "; it takes ", iter_join(Iterators.map(k -> "`$k`", allowed_keywords), ", ")...
                                ))
        elseif haskey(keywords, name)
            raise_parse_error(loc, inputs, "`", name, "` is given more than once")
        end
        keywords[name] = value
    end
    for arg in expr.args[2:end]
        if Base.isexpr(arg, :parameters)
            foreach(add_keyword, arg.args)
        elseif Base.isexpr(arg, :kw)
            add_keyword(arg)
        else
            push!(positional, arg)
        end
    end
    return (positional, keywords)
end

"Parses face overrides like `-y => Floor`"
function parse_markovjunior_grammar_faces(inputs::MacroParserInputs, loc, exprs,
                                          symbol_lookup::Dict{Symbol, Int})::Vector{GrammarFace}
    return map(exprs) do expr
        faceExpr = nothing
        symbolExpr = nothing
        if !@capture(expr, faceExpr_ => symbolExpr_)
            raise_parse_error(loc, inputs, "Expected a face like `-y => Symbol`; got `", expr, "`")
        end
        return GrammarFace(
            parse_markovjunior_grammar_axis(inputs, loc, faceExpr),
            parse_markovjunior_grammar_symbol(inputs, loc, symbolExpr, symbol_lookup)
        )
    end
end

"Whether the expression is a list inside a `@grammar`, written like `[a, b]` or `(a, b)`"
is_markovjunior_grammar_list(expr) = Base.isexpr(expr, :vect) || Base.isexpr(expr, :tuple)

"
Parses either one value for every axis, or a list with one value per axis,
  returning the values and whether it was a list
"
function parse_markovjunior_grammar_per_axis(parse_value, ::Type{T}, inputs::MacroParserInputs, loc, expr
                                            )::Tuple{Vector{T}, Bool} where {T}
    if is_markovjunior_grammar_list(expr)
        return (T[ parse_value(e) for e in expr.args ], true)
    else
        return (T[ parse_value(expr) ], false)
    end
end

"Parses an axis, which is a calculation; constant axes also put a floor on the grid's dimensionality"
function parse_markovjunior_grammar_axis(inputs::MacroParserInputs, loc, expr)::CalcProgram
    axis = parse_markovjunior_calc(inputs, loc, expr, GRAMMAR_CALC_ENV, "Axis")
    if calc_is_constant(axis)
        v = calc_constant_value(axis)
        if !isa(v, Int) || iszero(v)
            raise_parse_error(loc, inputs,
                              "Axis should be a non-zero Int, like `x`, `-y`, or `3`; got `", expr, "` = ", v)
        end
        inputs.min_dims = max(inputs.min_dims, abs(v))
    end
    return axis
end

function parse_markovjunior_grammar_production(inputs::MacroParserInputs, loc, expr,
                                               symbol_lookup::Dict{Symbol, Int}
                                              )::GrammarProduction
    axisExpr = nothing
    childExprs = nothing
    if expr isa Char
        if !haskey(CELL_CODE_BY_CHAR, expr)
            raise_parse_error(loc, inputs, "Unsupported color value '", expr, "'")
        end
        return GrammarColor(CELL_CODE_BY_CHAR[expr])
    elseif expr == :_
        return GrammarKeep()
    elseif expr isa Symbol
        return GrammarRename(parse_markovjunior_grammar_symbol(inputs, loc, expr, symbol_lookup))
    elseif @capture(expr, split(axisExpr_, childExprs__))
        if isempty(childExprs)
            raise_parse_error(loc, inputs, "Expected `split(axis, children...)` with at least one child; got `",
                                expr, "`")
        end
        return GrammarSplit(
            parse_markovjunior_grammar_axis(inputs, loc, axisExpr),
            GrammarChild[
                parse_markovjunior_grammar_child(inputs, loc, c, symbol_lookup; allow_weight=true)
                  for c in childExprs
            ]
        )
    elseif @capture(expr, repeat(__))
        (args, keywords) = parse_markovjunior_grammar_call_args(inputs, loc, expr, (:leftover, ))
        if !in(length(args), 2:3)
            raise_parse_error(loc, inputs, "Expected `repeat(axis, Child(size)[, Separator(size)][; leftover=...])`",
                                "; got `", expr, "`")
        end
        (child, child_per_copy) = parse_markovjunior_grammar_repeat_child(inputs, loc, args[2], symbol_lookup)
        (separator, separator_per_copy) = if length(args) >= 3
            parse_markovjunior_grammar_repeat_child(inputs, loc, args[3], symbol_lookup)
        else
            (nothing, false)
        end

        leftover_expr = get(keywords, :leftover, :stretch)
        leftoverMode = nothing
        leftoverSymbol = nothing
        leftover_mode::Optional{E_GrammarLeftoverMode} = if leftover_expr isa Symbol
            tryparse(E_GrammarLeftoverMode, leftover_expr)
        elseif @capture(leftover_expr, leftoverMode_Symbol(leftoverSymbol_))
            tryparse(E_GrammarLeftoverMode, leftoverMode)
        else
            nothing
        end
        # Note that the modes which add a child must name it, and the others must not.
        leftover_has_child = leftover_mode in GRAMMAR_LEFTOVER_CHILD_MODES
        if isnothing(leftover_mode) || (leftover_has_child != exists(leftoverSymbol))
            raise_parse_error(loc, inputs, "Expected `leftover=` to be `stretch`, `spread`, `before(Symbol)`, ",
                                "`after(Symbol)`, or `around(Symbol)`; got `", leftover_expr, "`")
        end
        leftover = GrammarLeftover(
            leftover_mode,
            if leftover_has_child
                parse_markovjunior_grammar_symbol(inputs, loc, leftoverSymbol, symbol_lookup)
            else
                GRAMMAR_UNTOUCHED_SYMBOL_INDEX
            end
        )
        if (leftover.mode == GrammarLeftoverMode.spread) && isnothing(separator)
            raise_parse_error(loc, inputs, "`leftover=spread` grows the separators, so it needs a separator")
        end

        return GrammarRepeat(
            parse_markovjunior_grammar_axis(inputs, loc, args[1]),
            child, child_per_copy,
            separator, separator_per_copy,
            leftover
        )
    elseif @capture(expr, inset(__))
        (args, _) = parse_markovjunior_grammar_call_args(inputs, loc, expr, ())
        if length(args) < 3
            raise_parse_error(loc, inputs, "Expected `inset(amount, Shell, Core, faces...)`; got `", expr, "`")
        end
        parse_amount(a) = parse_markovjunior_calc(inputs, loc, a, GRAMMAR_CALC_ENV, "Inset amount")
        (amounts, per_axis) = parse_markovjunior_grammar_per_axis(GrammarInsetAmount, inputs, loc, args[1]) do a
            if is_markovjunior_grammar_list(a) && (length(a.args) == 2)
                GrammarInsetAmount(parse_amount(a.args[1]), parse_amount(a.args[2]))
            elseif is_markovjunior_grammar_list(a)
                raise_parse_error(loc, inputs, "Expected an inset amount, or a `[low, high]` pair of them; got `",
                                    a, "`")
            else
                GrammarInsetAmount(parse_amount(a), nothing)
            end
        end
        if isempty(amounts)
            raise_parse_error(loc, inputs, "`inset()` needs an amount")
        end
        return GrammarInset(
            amounts, per_axis,
            parse_markovjunior_grammar_symbol(inputs, loc, args[2], symbol_lookup),
            parse_markovjunior_grammar_symbol(inputs, loc, args[3], symbol_lookup),
            parse_markovjunior_grammar_faces(inputs, loc, args[4:end], symbol_lookup)
        )
    elseif @capture(expr, place(__))
        (args, _) = parse_markovjunior_grammar_call_args(inputs, loc, expr, ())
        if length(args) < 3
            raise_parse_error(loc, inputs, "Expected `place(box, Inner, Outer, faces...)`; got `", expr, "`")
        end
        return GrammarPlace(
            parse_markovjunior_calc_box(inputs, loc, args[1], GRAMMAR_CALC_BOX_ENV),
            parse_markovjunior_grammar_symbol(inputs, loc, args[2], symbol_lookup),
            parse_markovjunior_grammar_symbol(inputs, loc, args[3], symbol_lookup),
            parse_markovjunior_grammar_faces(inputs, loc, args[4:end], symbol_lookup)
        )
    elseif @capture(expr, mirror(__))
        (args, _) = parse_markovjunior_grammar_call_args(inputs, loc, expr, ())
        if !in(length(args), 2:3) || ((length(args) == 3) && (args[3] != :layout))
            raise_parse_error(loc, inputs, "Expected `mirror(axes, Source[, layout])`; got `", expr, "`")
        end
        (axes, axes_is_list) = parse_markovjunior_grammar_per_axis(CalcProgram, inputs, loc, args[1]) do a
            parse_markovjunior_grammar_axis(inputs, loc, a)
        end
        if isempty(axes)
            raise_parse_error(loc, inputs, "`mirror()` needs at least one axis")
        end
        return GrammarMirror(
            axes, axes_is_list,
            parse_markovjunior_grammar_symbol(inputs, loc, args[2], symbol_lookup),
            length(args) == 3
        )
    elseif any(h -> Base.isexpr(expr, h), (:hcat, :vcat, :ncat, :vect))
        block = parse_markovjunior_rewrite_block(inputs, loc, expr,
                                                 allow_wildcard=true, allow_set=true,
                                                 allow_list=false, allow_lookup=false)
        n_block_dims = scale_ops_block_dims!(inputs, (block, ))
        return GrammarBlock(scale_ops_normalize_block(UpscaleCellDest, block, n_block_dims))
    elseif Base.isexpr(expr, :macrocall) || Base.isexpr(expr, :block)
        ops = parse_markovjunior_sequence_main_block(expr, loc, inputs)
        check_markovjunior_scoped_ops(inputs, loc, "@grammar", ops)
        return GrammarOps(ops)
    else
        raise_parse_error(loc, inputs,
                          "Expected `split()`, `repeat()`, `inset()`, `place()`, `mirror()`, another symbol, a 'C' color, `_`, ",
                            "a `[ ... ]` block, or Ops; got `", expr, "`")
    end
end

function parse_markovjunior_op(::Val{Symbol("@grammar")}, inputs::MacroParserInputs,
                               loc, expr_args, expr_line)
    # Validate.
    args = collect(Any, expr_args)
    inherit_biases = !isempty(args) && (args[1] == :inherit_biases)
    rules_expr = inherit_biases ? args[2:end] : args
    if (length(rules_expr) != 1) || !Base.isexpr(rules_expr[1], :block)
        raise_parse_error(loc, inputs, "Expected `@grammar [inherit_biases] begin ... end`")
    end
    rules_expr = rules_expr[1]

    # Find every rule's symbol first, so rules can refer to symbols that are defined later.
    # The root symbol always comes first, wherever its rules are.
    symbols = Symbol[ GRAMMAR_ROOT_SYMBOL ]
    symbol_lookup = Dict{Symbol, Int}(GRAMMAR_ROOT_SYMBOL => 1)
    rule_sources = Tuple{Any, Int, Any, Any}[ ] # Location, symbol index, guard, and right-hand side
    parse_markovjunior_block(rules_expr.args) do rule_loc, line
        rule_loc = something(rule_loc, loc)
        if try_parse_markovjunior_calc!(inputs, rule_loc, line)
            return nothing
        end

        with_parser_stacktrace(inputs, "Rule $(length(rule_sources) + 1)") do
            lhsExpr = nothing
            rhsExpr = nothing
            if !@capture(line, lhsExpr_ => rhsExpr_)
                raise_parse_error(rule_loc, inputs, "Expected a rule like `Name => production`; got `", line, "`")
            end

            # The left side is a symbol, optionally with a guard.
            nameExpr = nothing
            guardExpr = nothing
            if lhsExpr isa Symbol
                nameExpr = lhsExpr
            elseif !@capture(lhsExpr, nameExpr_Symbol(guardExpr_))
                raise_parse_error(rule_loc, inputs,
                                  "Expected a symbol, optionally with a guard like `Room(size_min() > 3)`; got `",
                                    lhsExpr, "`")
            end
            if nameExpr == :_
                raise_parse_error(rule_loc, inputs, "`_` means 'leave untouched', and can't have rules")
            end

            symbol_index = get!(symbol_lookup, nameExpr) do
                push!(symbols, nameExpr)
                length(symbols)
            end
            push!(rule_sources, (rule_loc, symbol_index, guardExpr, rhsExpr))
        end
    end
    if !any(((_, symbol_index, _, _), ) -> (symbol_index == 1), rule_sources)
        raise_parse_error(loc, inputs, "`@grammar` needs a `", GRAMMAR_ROOT_SYMBOL, "` rule, for the whole grid")
    end

    # Parse each rule.
    # Without inherited biases, Op leaves shouldn't be validated against the outer biases either.
    rules = [ GrammarRule[ ] for _ in symbols ]
    outer_bias_stack = inputs.bias_stack
    if !inherit_biases
        inputs.bias_stack = Stack{Vector{AbstractMarkovBias}}(16)
    end
    try
        for (rule_i, (rule_loc, symbol_index, guard_expr, rhs)) in enumerate(rule_sources)
            with_parser_stacktrace(inputs, "Rule $rule_i `$(symbols[symbol_index])`") do
                guard = if isnothing(guard_expr)
                    nothing
                else
                    parse_markovjunior_calc(inputs, rule_loc, guard_expr, GRAMMAR_CALC_ENV, "Guard")
                end

                # Separate the weight (a trailing `*N` or `/N`) from the production.
                # Note that productions are never arithmetic,
                #   so any top-level multiplication or division is a weight.
                productionExpr = nothing
                weightExprs = nothing
                divisorExpr = nothing
                weight_expr = if @capture(rhs, *(productionExpr_, weightExprs__)) && !isempty(weightExprs)
                    (length(weightExprs) == 1) ? weightExprs[1] : Expr(:call, :*, weightExprs...)
                elseif @capture(rhs, productionExpr_ / divisorExpr_)
                    :( 1 / $divisorExpr )
                else
                    productionExpr = rhs
                    1
                end

                weight = parse_markovjunior_calc(inputs, rule_loc, weight_expr, GRAMMAR_CALC_ENV, "Weight")
                production = parse_markovjunior_grammar_production(inputs, rule_loc, productionExpr,
                                                                   symbol_lookup)
                push!(rules[symbol_index], GrammarRule(guard, weight, production))
            end
        end
    finally
        inputs.bias_stack = outer_bias_stack
    end

    return MarkovOpGrammar(inherit_biases, symbols, rules)
end
