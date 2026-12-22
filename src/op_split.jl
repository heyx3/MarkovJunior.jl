#NOTE: this file takes some things from op_rewrite.jl, op_scale.jl, and op_sequence.jl,
#   and should be included after them.

"
The `@split` Op (`MarkovOpSplit`): a split grammar which recursively divides the grid into labeled boxes,
  then paints the leaf boxes and runs Ops within them.
"
module OpSplit

using OrderedCollections, DataStructures
using MacroTools: @capture
using Bplus; @using_bplus

using ..CalcInterpreter
using ..MarkovJunior: @logic_logln, @logic_err, @markovjunior_assert,
                      weighted_random_array_element,
                      CELL_CODE_BY_CHAR, CELL_TYPES, CellGrid, CellIdx, UpscaleCellDest, pick_upscale_value,
                      MarkovAlgorithm, AlgoState, AbstractMarkovOp, AbstractMarkovBias, OpChangedGrid,
                      STANDARD_END_OF_OP_TICK_PRIORITY, STANDARD_MIN_COMPILE_TIME_TICK_PRIORITY, combine_op_results,
                      markov_opalgo_tick, markov_opalgo_on_subgrid, markov_opbias_update_all!,
                      markov_allocator_acquire_array, markov_allocator_release_array, markov_allocator_with_array,
                      AlgoCalcContext, ALGO_CALC_ENV, algo_calc_evaluate, algo_calc_context,
                      algo_calc_cell_at, algo_calc_cell_at_offset,
                      CALC_BOX_AXIS_INPUTS, CalcBox, eval_calc_box,
                      MacroParserInputs, raise_parse_error, with_parser_stacktrace,
                      parse_markovjunior_block, parse_markovjunior_calc, parse_markovjunior_calc_box,
                      try_parse_markovjunior_calc!, with_calc_inner_stack, parse_markovjunior_rewrite_block,
                      parse_markovjunior_sequence_main_block, check_markovjunior_scoped_ops,
                      scale_ops_block_dims!, scale_ops_normalize_block
import ..MarkovJunior: markov_algo_run, markov_op_reallocates_grid, parse_markovjunior_op
#

export MarkovOpSplit


##################
#  Calculations

"
`@split` calculations get the algorithm's common inputs, but relative to the current region:
  `size` (and so `area`) is the region's, and `cell_at()` starts at the region's first cell
  (though it can still read cells outside the region).

New versions are provided to query the full grid, `grid_size` and `grid_cell_at()`.

Lastly they get `region_min` (where the current region starts in the grid),
  and `depth` (how many expansions led to the current region).
"
const CALC_FUNCTIONS = (
    cell_at = CalcFunction(
        (context, args...) -> algo_calc_cell_at_offset(
            context,
            algo_calc_context(context).region_min .- 1,
            args...
        ),
        1, CalcInterpreter.VARIADIC
        ;
        needs_context = true
    ),
    grid_cell_at = CalcFunction(algo_calc_cell_at, 1, CalcInterpreter.VARIADIC; needs_context = true)
)
const CALC_ENV = CalcEnvironment(ALGO_CALC_ENV;
    functions = CALC_FUNCTIONS,
    inputs = (:depth, ),
    arrays = (:grid_size, )
)
"
The calculations for a child's size also get `len`, the length of the parent region along the axis.
`inset()` amounts get it too, as the region's length along the axis being inset.
"
const CALC_SIZE_ENV = CalcEnvironment(CALC_ENV;
    inputs = (:len, )
)

"`place()` boxes get the same inputs as other `@split` calculations, plus the box inputs for each axis"
const CALC_BOX_ENV = CalcEnvironment(CALC_ENV;
    inputs = tuple(CALC_BOX_AXIS_INPUTS...)
)

"
Regions nested deeper than this become errors, painted with `ERROR_COLOR`,
  so rules that recurse forever (e.g. `A => B`, `B => A`) can't hang the run.
Regions at the same depth never overlap, so the expansion does at most `grid area * max depth` steps.
"
const MAX_DEPTH = 1000
const ERROR_COLOR = CELL_CODE_BY_CHAR['M']

"
Extremal rule weights 0 and `Inf` cause rules to be fallbacks or mandatories, respectively.

Under the hood these become extreme finite weights, which requires every other weight
  to stay within `RULE_WEIGHT_FINITE_RANGE`.

Note that this works as long as there are less than ~100k rules being considered at once, which is always true.
The gap between each priority and the finite range (a factor of 1e50) is far bigger than
  the inverse of the smallest random number used to pick a rule (`nextfloat(0.0f0)`, about 1.4e-45),
  by 5 orders of magnitude.
"
const RULE_WEIGHT_MANDATORY = 1e150
const RULE_WEIGHT_FALLBACK = 1e-150
const RULE_WEIGHT_FINITE_RANGE = (1e-100, 1e100)

"
Several places in `@split` implementation use a uint bit-field of axes.
This limits the max number of grid dimensions to that many bits.
"
const MAX_DIMENSIONS = 8 * sizeof(UInt32)

"Logs a problem with a `@split` during a run, without stopping the algorithm"
log_error(msg...) = @logic_err("@split error: ", msg...)


##################
#  Definitions

"
The built-in `_` node, which has no rules and leaves its region untouched.
It's always in `MarkovOpSplit.symbols`, right after `ROOT_SYMBOL`.
"
const NOOP_SYMBOL = :_
"The index of `NOOP_SYMBOL` in `MarkovOpSplit.symbols`"
const NOOP_SYMBOL_INDEX = 2

"A branch to a child node from certain production rules -- `slice()`, `repeat()`, `inset()`"
struct DefChild
    symbol_index::Int # The type of node being expanded into
    size::CalcProgram # The size of this child (usually pixel size, but depends on context and below fields)
    is_weight::Bool # If true, the 'size' is actually a relative weight for how much parent space we occupy
                    # If false, the 'size' is a literal size in pixels (usually, depending on context)

    # Optional hard limits on a weighted child's final size in pixels.
    weighting_min::Optional{CalcProgram}
    weighting_max::Optional{CalcProgram}
end


"""
How a `repeat()` uses the space left over by its copies.

* `stretch`: the copies grow.
* `spread`: the separators grow.
* `before`, `after`, `around`: an extra child is added at the start, the end, or both.
"""
@bp_enum(DefRepeatLeftoverMode,
    stretch,
    spread,
    before, after, around
)
"The subset of `repeat()` leftover modes which add new children in the extra space"
const LEFTOVER_CHILD_MODES = (DefRepeatLeftoverMode.before, DefRepeatLeftoverMode.after, DefRepeatLeftoverMode.around)

"Where the space left over by a `repeat()` goes"
struct DefRepeatLeftover
    mode::E_DefRepeatLeftoverMode
    # For modes that add an extra child to fill gaps,
    #   this is that child (otherwise `NOOP_SYMBOL_INDEX`).
    symbol_index::Int
end


"
For rules like `inset` and `place`, specifies that a particular face against the inner region
  should have special behavior.
"
struct DefFaceOverride
    # The affected face, given by magnitude and sign
    face::CalcProgram
    # The symbol to use within this face
    symbol_index::Int
end

"An `inset()` amount along one axis, which may be different on the low and high sides"
struct DefInsetAmount
    min::CalcProgram
    max::Optional{CalcProgram} # If `nothing`, the `min` amount is used for both sides
end


#############################################
#  Productions (composite and leaf nodes)

"Slices the region along an axis into a sequence of children"
struct ProdSlice
    axis::CalcProgram # Negative to lay the children out in reverse
    children::Vector{DefChild}
end

"
Fills the region along an axis with as many copies of a child as will fit,
  optionally with a separator between each child
  and with customizable logic for handling leftover space.
"
struct ProdRepeat
    axis::CalcProgram

    repeated_child::DefChild
    # If true, child size is recalculated for every individual child (important for random ranges).
    # If false, child size is calculated once and then all children are the same size.
    eval_child_size_per_copy::Bool

    # Another repeated child that sits between each pair of main ones
    separator::Optional{DefChild}
    # If true, the separator's size is recalculated for every individual instance (important for random ranges).
    # If false, size is calculated once and then all instances will have that size.
    eval_separator_size_per_copy::Bool

    leftover::DefRepeatLeftover
end

"
Splits the region into a shell (one child node per face) and a core.
Shell area is greedily taken in axis order (so X faces are largest and last-axis faces are smallest).
"
struct ProdInset
    # If '!per_axis', then this has one element.
    # Extra grid axes implicitly have a value of 0.
    amounts::Vector{DefInsetAmount}
    per_axis::Bool
    # If there is a single inset value broadcasted across every axis,
    #   this indicates whether to recompute that value per-axis.
    # This is useful when the value is randomized or dependent on `len`.
    # Otherwise this is always set to `false`.
    single_amount_per_axis::Bool

    core_symbol_index::Int
    shell_symbol_index::Int

    # Changes the nodes used for specific faces on the shell, from the default 'shell_symbol_index'.
    shell_face_overrides::Vector{DefFaceOverride}
end

"Places a box inside the current region; the surrounding shell is split like `inset()`"
struct ProdPlace
    box::CalcBox

    inner_symbol_index::Int
    outer_symbol_index::Int

    # Changes the nodes used for specific faces around the box, from the default 'outer_symbol_index'.
    shell_face_overrides::Vector{DefFaceOverride}
end

"
Cuts the region in half along one or more axes, expands that half (quarter, etc),
  then mirrors the result (or just the nodes) across to the other half.

Normally fills the low half and mirrors to the high,
  but you can pass a negative axis to do the opposite.
"
struct ProdMirror
    # Negative axes indicate to fill in the high half instead of the low.
    axes::Vector{CalcProgram}

    # The type of node to use in each mirrored half.
    symbol_index::Int

    # If true, only the nodes are mirrored rather than the exact pixels.
    # This gives each side a similar structure, but different results
    #   whenever randomness comes into play.
    only_layout::Bool
end

"Expands into a different symbol covering the same region (possibly the no-op symbol)"
struct ProdRename
    symbol_index::Int
end

"Fills the region with one color"
struct ProdColor
    color::UInt8
end
"Stretches a block of colors over the region (using nearest-neighbor sampling)"
struct ProdBlock
    block::Array{UpscaleCellDest}
end
"Runs an Op within the region, like `@within_box`"
struct ProdOp
    op::AbstractMarkovOp
end

"
A method to fill in a particular region, either by generating child nodes
  or writing pixels into it (a.k.a. a leaf node).
"
const Production = Union{ProdSlice, ProdRepeat, ProdInset, ProdPlace, ProdMirror, ProdRename, ProdColor, ProdBlock, ProdOp}

"
Production rules are often referenced by their index in a master list.
This special index represents the pseudo rule 'runtime error; fill region with Magenta'
"
const ERROR_RULE_INDEX = 0


########
#  Op

"One possible way to expand a symbol into its child nodes"
struct DefRule
    # A boolean condition for whether this rule can be taken in the current state
    #   (e.g. `size_min() > 3` if we need at least 3 pixels wide on every axis).
    guard::Optional{CalcProgram}
    # How likely this rule is relative to the other candidates.
    weight::CalcProgram
    # How to apply this rule.
    production::Production
end

# All pieces of the grammar definition support equality through type-checking and per-field equality.
const DefAnyStruct = Union{DefChild, DefRepeatLeftover, DefFaceOverride, DefInsetAmount, Production, DefRule}
Base.:(==)(a::DefAnyStruct, b::DefAnyStruct) =
    (typeof(a) == typeof(b)) && all(
        f -> getfield(a, f) == getfield(b, f),
        fieldnames(typeof(a))
    )


"
A split grammar: starting from the whole grid,
  recursively divide it into sub-regions using various rules,
  eventually bottoming out and doing atomic things to the innermost regions.

You can think of this as a tree, with Composite Nodes throughout and Leaf Nodes at the bottom.
"
struct MarkovOpSplit <: AbstractMarkovOp
    # If true, then biases inherited by this grammar are passed through to Ops within each sub-region.
    # Note that the biases always see the whole grid this grammar operates on!
    inherit_biases::Bool

    # An ordered collection of the node names within this grammar.
    # The first one is always `ROOT_SYMBOL`, and the second is always `NOOP_SYMBOL`.
    symbols::Vector{Symbol}
    # For each node in 'symbols', this lists its possible production rules.
    rules::Vector{Vector{DefRule}}
end
"The symbol whose box covers the whole grid"
const ROOT_SYMBOL = :ROOT
"The index of `ROOT_SYMBOL` in `MarkovOpSplit.symbols`"
const ROOT_SYMBOL_INDEX = 1


##################
#  Runtime state

#=   The grammar runs in the following way:

    1. Expand the tree of regions, depth-first, using a stack of `RunPendingExpansion{N}`.
    2. Each time a leaf region is created, add it to a list of `RunPendingApplication{N}`.
        Some composite nodes also push leaf-like operations to that list
        (immediately after all their childrens' leaves, due to the depth-first ordering).
    3. Go through the list of `RunPendingApplication{N}` and execute all trivial ones
        (solid colors, hard-coded blocks).
    4. Go through the list of `RunPendingApplication{N}` again and execute all nontrivial ones
        (Ops, pixel-mirror results).

    The reason for separating trivial leaves from nontrivial is that
      nontrivial leaves can sometimes be affected by external pixels,
      e.g. leaf Ops are affected by the whole grid's biases.
    So it's useful for them to see what other leaves are doing.

    The reason for separating layout (steps 1-2) from execution (steps 3-4) is that
      it allows the user to edit leaf nodes without affecting RNG for the layout.
    This isn't vital, but provides a nicer UX during development.
=#

"
A labeled region of the grid, waiting to be expanded.
The first phase of grammar execution runs through these depth-first.
"
struct RunRegion{N}
    symbol_index::Int
    min::CellIdx{N}
    max::CellIdx{N}
    depth::Int
end
run_region_size(r::RunRegion) = r.max - r.min + one(Int32)

"
A placeholder among `RunRegion` instances, for a mirror's second half.
During the first phase of grammar execution, whenever an instance of this struct is hit,
  the main half of its mirror has been fully expanded and it's time to set up the other half.
"
struct RunMirrorEnd
    mirror_index::Int
end

"
A single iteration in the first phase of grammar execution --
  usually expanding a region; sometimes doing other stuff.
"
const RunPendingExpansion{N} = Union{RunRegion{N}, RunMirrorEnd}


"
A region which is fully expanded, a.k.a. a leaf node which does something specific to its pixels.
These are executed in the final phases of the grammar.
"
struct RunLeaf{N}
    symbol_index::Int

    # Which rule should be used to execute this leaf on its region.
    # May be `ERROR_RULE_INDEX`.
    rule_index::Int

    min::CellIdx{N}
    max::CellIdx{N}
end

"
A leaf-like operation, stored alongside `RunLeaf` instances,
  which copies the source half of a pixel `mirror()` into its destination half.
"
struct RunMirrorCopy{N}
    min::CellIdx{N}
    max::CellIdx{N}

    # A bitfield for which axes this area mirrors along.
    axes::UInt32
    # A bitfield for which axes keep the source half on the high end rather than the low.
    flipped_axes::UInt32
end

"An operation on a specific region of pixels, usually corresponding to a leaf in the grammar tree"
const RunPendingApplication{N} = Union{RunLeaf{N}, RunMirrorCopy{N}}


"A specific instance of the `mirror()` production rule"
struct RunMirror{N}
    symbol_index::Int
    min::CellIdx{N}
    max::CellIdx{N}

    # A bitfield for which axes are mirrored by this rule.
    axes::UInt32
    # A bitfield for which side of each axis holds the source data (false=min, true=max).
    source_high_axes::UInt32

    # If true, we only want to mirror the leaf nodes and not the specific pixels they wrote.
    only_layout::Bool

    # The starting point for this mirror's source half, in the grammar's list of leaf operations.
    first_leaf_index::Int
end

"
Everything that changes while a `@split` runs.

The first group of fields are global data.
The last group of fields are short-term buffers.
"
struct RunState{N}
    # Controls the first phase of the grammar, a depth-first traversal to find each leaf.
    # The results are written into `found_leaves`.
    pending_depth_first::Vector{RunPendingExpansion{N}}

    # The result of the first phase of the grammar: a chronological list of leaf operations
    #   (and/or special composite ops that also operate at the level of pixels).
    # The last phases of the grammar execute them.
    #
    # These operations are in the same depth-first order, so special composite ops (`mirror()`)
    #    can always depend on their child leaves being done first.
    found_leaves::Vector{RunPendingApplication{N}}

    # Each `mirror()` production rule that is used, in the order it is found (so depth-first).
    # Other parts of this state reference mirrors using an index into this list.
    found_mirrors::Vector{RunMirror{N}}

    # Short-term reusable buffers:
    rule_weights::Vector{Float64} # Per alternative rule of the region's symbol; 0 if ruled out
    child_sizes::Vector{Float64} # Per child of a `slice()` or `repeat()`, in pixels but not yet rounded
    child_lengths::Vector{Int} # `child_sizes` rounded to whole pixels
    child_mins::Vector{Float64} # Per child of a `slice()`, its min size in pixels (0 if unlimited)
    child_maxes::Vector{Float64} # Per child of a `slice()`, its max size in pixels (Inf if unlimited)
    child_is_settled::Vector{Bool} # Per child of a `slice()`, whether its size is final
    child_symbol_indices::Vector{Int} # Per child of a `repeat()`, its symbol
    shell_face_symbol_indices::Vector{Int} # Per face of an `inset()` or `place()`: -x, +x, -y, +y, etc
end
"
Manages the lifetime of a RunState using the given allocator,
  executing+returning your lambda with an instance.
"
function do_with_run_state(to_do, alloc, ::Val{N}) where {N}
    r = RunState{N}(
        markov_allocator_acquire_array(alloc, (), RunPendingExpansion{N}),
        markov_allocator_acquire_array(alloc, (), RunPendingApplication{N}),
        markov_allocator_acquire_array(alloc, (), RunMirror{N}),
        markov_allocator_acquire_array(alloc, (), Float64),
        markov_allocator_acquire_array(alloc, (), Float64),
        markov_allocator_acquire_array(alloc, (), Int),
        markov_allocator_acquire_array(alloc, (), Float64),
        markov_allocator_acquire_array(alloc, (), Float64),
        markov_allocator_acquire_array(alloc, (), Bool),
        markov_allocator_acquire_array(alloc, (), Int),
        markov_allocator_acquire_array(alloc, (), Int)
    )
    try
        return to_do(r)
    finally
        markov_allocator_release_array(alloc, r.pending_depth_first)
        markov_allocator_release_array(alloc, r.found_leaves)
        markov_allocator_release_array(alloc, r.found_mirrors)
        markov_allocator_release_array(alloc, r.rule_weights)
        markov_allocator_release_array(alloc, r.child_sizes)
        markov_allocator_release_array(alloc, r.child_lengths)
        markov_allocator_release_array(alloc, r.child_mins)
        markov_allocator_release_array(alloc, r.child_maxes)
        markov_allocator_release_array(alloc, r.child_is_settled)
        markov_allocator_release_array(alloc, r.child_symbol_indices)
        markov_allocator_release_array(alloc, r.shell_face_symbol_indices)
    end
end

"The algorithm state while expanding a specific `RunRegion`"
struct RunRegionExpansion{N, TCalcContext<:AlgoCalcContext{N}}
    op::MarkovOpSplit
    region::RunRegion{N}
    grid_size::CellIdx{N}
    run_state::RunState{N}
    calc_context::TCalcContext # `size` and `region_min` are the region's
end

"Evaluates a calculation for the current region; errors are logged and replaced with `fallback`"
eval_calc(p::CalcProgram, ctx::RunRegionExpansion, fallback::CalcValue; extra_inputs...) = algo_calc_evaluate(
    e -> begin
        log_error(e.msg, "; using ", fallback)
        fallback
    end,
    p, ctx.calc_context
    ;
    grid_size = ctx.grid_size.data,
    depth = ctx.region.depth,
    extra_inputs...
)
"Evaluates a size or weight, defaulting to 0 for negative or non-finite values"
function eval_amount(p::CalcProgram, ctx::RunRegionExpansion; len::Int = 0)::Float64
    v = convert(Float64, eval_calc(p, ctx, 0; len=len))
    return isfinite(v) ? max(0.0, v) : 0.0
end
"
Evaluates a rule's weight for picking among a symbol's rules,
  turning 0 and `Inf` into `RULE_WEIGHT_FALLBACK` and `RULE_WEIGHT_MANDATORY`.
Returns 0 if the rule can't be picked because its weight is invalid.
"
function eval_rule_weight(p::CalcProgram, ctx::RunRegionExpansion)::Float64
    v = eval_calc(p, ctx, NaN)
    if !isa(v, Real) || isa(v, Bool) || (v < 0)
        log_error("Rule weight `", p, "` should be a non-negative number; got `", v, "`. Ignoring the rule")
        return 0.0
    elseif isnan(v) # Calculation errors are already logged
        return 0.0
    elseif iszero(v)
        return RULE_WEIGHT_FALLBACK
    elseif isinf(v)
        return RULE_WEIGHT_MANDATORY
    end

    clamped = clamp(convert(Float64, v), RULE_WEIGHT_FINITE_RANGE...)
    if clamped != v
        log_error("Rule weight `", p, "` gave `", v, "`, outside the allowed range ",
                    RULE_WEIGHT_FINITE_RANGE, ". Using ", clamped)
    end
    return clamped
end
"Evaluates an axis index, returning it and whether it's reversed, or `nothing` if it's invalid"
function eval_axis(p::CalcProgram, ctx::RunRegionExpansion{N},
                   err_prefix::String = " Leaving the `",
                   err_suffix::String = "` region untouched"
                  )::Optional{Tuple{Int, Bool}} where {N}
    v = eval_calc(p, ctx, 0)
    if !isa(v, Int) || !in(abs(v), 1:N)
        log_error("Axis `", p, "` should be an Int from 1 to ", N, " (or negated); got `", v,
                    "`.",
                    err_prefix, ctx.op.symbols[ctx.region.symbol_index], err_suffix)
        return nothing
    end
    return (abs(v), v < 0)
end

"Extracts the given bit of a per-axis bitfield"
has_axis(mask::UInt32, axis::Integer)::Bool = !iszero(mask & (one(UInt32) << (axis - 1)))


##################
#  Runtime logic

function markov_algo_run(op::MarkovOpSplit,
                         algo::MarkovAlgorithm, algo_state::AlgoState,
                         inherited_biases::Tuple{Vararg{AbstractMarkovBias}},
                         inherited_bias_states::Tuple,
                         grid::CellGrid{N} = algo_state.grid,
                         alloc = algo_state.allocator
                        )::OpChangedGrid where {N}
    if N > MAX_DIMENSIONS
        error("@split supports at most ", MAX_DIMENSIONS, " dimensions; the grid has ", N)
    end

    return do_with_run_state(alloc, Val(N)) do run_state::RunState{N}
        # Phase 1: expand the whole layout depth-first, gathering all leaves and other atomic jobs.

        grid_size = convert(CellIdx{N}, vsize(grid))
        push!(run_state.pending_depth_first, RunRegion{N}(
            ROOT_SYMBOL_INDEX,   one(CellIdx{N}), grid_size,   0
        ))

        # Keep track of any infinite-loops, for later logging.
        n_depth_excessions::Int = 0
        depth_exceeded_symbol_index::Int = 0

        while !isempty(run_state.pending_depth_first)
            next = pop!(run_state.pending_depth_first)
            if next isa RunMirrorEnd
                finish_mirror!(run_state, run_state.found_mirrors[next.mirror_index])
            elseif next isa RunRegion{N}
                if next.symbol_index == NOOP_SYMBOL_INDEX
                    # The `_` node has no rules, so there's nothing to do
                    #   (and no need to log that no rule applied).
                elseif next.depth > MAX_DEPTH
                    push!(run_state.found_leaves, RunLeaf{N}(
                        next.symbol_index, ERROR_RULE_INDEX,
                        next.min, next.max
                    ))
                    n_depth_excessions += 1
                    depth_exceeded_symbol_index = next.symbol_index
                else
                    ctx = RunRegionExpansion(
                        op, next, grid_size, run_state,
                        AlgoCalcContext(algo, algo_state, grid;
                                        size = run_region_size(next).data,
                                        region_min = next.min.data)
                    )

                    # There are 0+ possible rule productions for a given node/symbol,
                    #   and each one may have conditions on being usable.
                    # Start by weighing each alternative, assigning 0 to ineligible ones.
                    rules = op.rules[next.symbol_index]
                    weights = run_state.rule_weights
                    resize!(weights, length(rules))
                    for (rule_i, rule) in enumerate(rules)
                        is_eligible::Bool = if isnothing(rule.guard)
                            true
                        else
                            guard_value = eval_calc(rule.guard, ctx, false)
                            if !isa(guard_value, Bool)
                                log_error("Guard `", rule.guard, "` should give true or false; ",
                                            "got `", guard_value, "`. Treating it as false")
                                false
                            else
                                guard_value
                            end
                        end

                        weights[rule_i] = is_eligible ? eval_rule_weight(rule.weight, ctx) : 0.0
                    end

                    # Keep trying candidates until one works (or none are left).
                    while true
                        # Get the total weight for the RNG,
                        #  and also check that there's at least one viable option.
                        # Use 'fold' instead of 'sum' for determinism.
                        total_weight = foldl(+, weights; init=0.0)
                        if total_weight <= 0
                            @logic_logln(
                                "No applicable production rule for a `",
                                op.symbols[next.symbol_index], "` region of size ",
                                run_region_size(next), "; leaving it untouched"
                            )
                            break
                        end

                        # Pick a candidate with weighted-randomness.
                        rule_i = weighted_random_array_element(
                            weights, total_weight,
                            # The random t must be >0, or the first rule would always win
                            #   even if it has zero-weight.
                            max(rand(algo_state.rng, Float32), nextfloat(zero(Float32)))
                        )
                        @markovjunior_assert(rule_i >= 1)

                        # Try it out.
                        if try_expand!(rules[rule_i].production, rule_i, ctx)
                            break
                        else
                            weights[rule_i] = 0.0
                        end
                    end
                end
            else
                error("Unhandled: ", typeof(next))
            end
        end
        @logic_logln("Grammar expanded into ", length(run_state.found_leaves), " leaves/atomics")

        # Log once per run, as a runaway rule usually produces many regions.
        (n_depth_excessions > 0) && log_error(
            "Infinite loop detected! ", n_depth_excessions,
            " region(s) went past the maximum depth of ", MAX_DEPTH,
            ". The last one was a `", op.symbols[depth_exceeded_symbol_index], "`. ",
            "The pixels in these regions will be painted ",
            "'", CELL_TYPES[ERROR_COLOR + 1].char, "'"
        )


        # Phase 2: apply the trivial leaf operations, in chronological order.
        total_result::OpChangedGrid = (() -> begin
            # The biases need to know what changed, so store the pixels from before.
            markov_allocator_with_array(alloc, size(grid), UInt8,
                                        isempty(inherited_biases)
                                       ) do previous_pixels::Optional{Array{UInt8, N}}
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
                # Stretches the block over the given leaf, returning whether any pixels changed.
                function paint_block!(leaf, block::Array{UpscaleCellDest, NBlock})::Bool where {NBlock}
                    area_size = leaf.max - leaf.min + one(Int32)

                    block_had_effects::Bool = false
                    for pos::CellIdx{N} in leaf.min:leaf.max
                        # Get the block index to sample, using nearest sampling
                        #   and broadcasting over extra grid dimensions.
                        block_idx = Vec{NBlock, Int32}() do a
                            if a > N
                                one(Int32)
                            else
                                local_pos_0 = pos[a] - leaf.min[a]
                                sample_idx_0 = div(
                                    local_pos_0 * convert(Int32, size(block, a)),
                                    area_size[a]
                                )
                                sample_idx_0 + one(Int32)
                            end
                        end

                        # Apply the block value.
                        old_value = grid[pos]
                        new_value = pick_upscale_value(block[block_idx], old_value, algo_state.rng)
                        if new_value != old_value
                            grid[pos] = new_value
                            block_had_effects = true
                        end
                    end
                    return block_had_effects
                end

                # Enter the main loop.
                changed = false
                for leaf in run_state.found_leaves
                    if leaf isa RunMirrorCopy
                        # Not done until the next phase.
                    elseif leaf isa RunLeaf
                        if leaf.rule_index == ERROR_RULE_INDEX
                            changed |= fill_leaf!(leaf, ERROR_COLOR)
                        else
                            production = op.rules[leaf.symbol_index][leaf.rule_index].production
                            if production isa ProdColor
                                changed |= fill_leaf!(leaf, production.color)
                            elseif production isa ProdBlock
                                changed |= paint_block!(leaf, production.block)
                            end
                        end
                    else
                        error("Unhandled: ", typeof(leaf))
                    end

                    markov_opalgo_tick(algo_state, STANDARD_MIN_COMPILE_TIME_TICK_PRIORITY)
                end

                if changed && exists(previous_pixels)
                    markov_opbias_update_all!(
                        inherited_biases, inherited_bias_states,
                        algo, algo_state,
                        BoxI{N}(
                            min=one(CellIdx{N}),
                            max=convert(CellIdx{N}, vsize(grid))
                        ),
                        previous_pixels
                    )
                end
                return changed
            end
        end)()
        if total_result # Stored as a union but currently must have a bool
            markov_opalgo_tick(algo_state, STANDARD_END_OF_OP_TICK_PRIORITY)
        end


        # Phase 3: apply the nontrivial leaf operations, in chronological order.
        for leaf in run_state.found_leaves
            if leaf isa RunMirrorCopy
                pixels_changed::Bool = (() -> begin
                    (source_min, source_max) = mirror_source(leaf)
                    leaf_axis_ranges = ntuple(axis -> leaf.min[axis]:leaf.max[axis], Val(N))

                    # The biases need to know what changed, so remember the pixels from before.
                    markov_allocator_with_array(alloc, length.(leaf_axis_ranges), UInt8,
                                                isempty(inherited_biases)) do previous_pixels
                        if exists(previous_pixels)
                            previous_pixels .= @view grid[leaf_axis_ranges...]
                        end

                        # Pixels outside the source get reflected into it.
                        changed = false
                        for pos::CellIdx{N} in leaf.min:leaf.max
                            source_pos = CellIdx{N}() do axis
                                if in(pos[axis], source_min[axis]:source_max[axis])
                                    pos[axis]
                                else
                                    leaf.min[axis] + leaf.max[axis] - pos[axis]
                                end
                            end

                            if grid[pos] != grid[source_pos]
                                grid[pos] = grid[source_pos]
                                changed = true
                            end
                        end

                        # Update biases.
                        changed && exists(previous_pixels) && markov_opbias_update_all!(
                            inherited_biases, inherited_bias_states,
                            algo, algo_state,
                            BoxI{N}(min=leaf.min, max=leaf.max),
                            previous_pixels
                        )

                        return changed
                    end
                end)()

                if pixels_changed
                    total_result = combine_op_results(total_result, true)
                    markov_opalgo_tick(algo_state, STANDARD_END_OF_OP_TICK_PRIORITY)
                end

                continue
            elseif leaf isa RunLeaf{N}
                # Continue to the code below
            else
                error("Unhandled: ", typeof(leaf), "(", leaf, ")")
            end
            # At this point we know the leaf is a RunLeaf.

            # Skip trivial ops that were done in the previous phase.
            if leaf.rule_index == ERROR_RULE_INDEX
                continue
            end
            production = op.rules[leaf.symbol_index][leaf.rule_index].production
            if !isa(production, ProdOp)
                continue
            end

            # This must be an Op to run in the leaf, so do that.
            @logic_logln("Running an op for `", op.symbols[leaf.symbol_index],
                           "` within ", leaf.min, " to ", leaf.max)
            leaf_result::OpChangedGrid = markov_opalgo_on_subgrid(
                algo, algo_state,
                view(grid, ntuple(i -> leaf.min[i]:leaf.max[i], Val(N))...),
                BoxI{N}(min=leaf.min, max=leaf.max),
                op.inherit_biases, inherited_biases, inherited_bias_states
            ) do inner_biases, inner_bias_states
                # Note that since the grid can't be reallocated in here,
                #   the bias states never get re-initialized and are therefore type-stable.
                return markov_algo_run(production.op, algo, algo_state, inner_biases, inner_bias_states)
            end

            # Finish bookkeeping for this leaf.
            total_result = combine_op_results(total_result, leaf_result)
            markov_opalgo_tick(algo_state, STANDARD_END_OF_OP_TICK_PRIORITY)
        end

        markov_opalgo_tick(algo_state, STANDARD_END_OF_OP_TICK_PRIORITY + 1)
        return total_result
    end
end

# Inner Ops are forbidden from reallocating, which is checked at parse-time.
markov_op_reallocates_grid(::MarkovOpSplit) = false



##########################
#  Executing productions

"
Applies a production rule to the current region, pushing new regions and/or leaves onto the stack.

If the rule was inapplicable to the region, does nothing and returns false.
Otherwise returns true.
"
try_expand!(rule, rule_i, run_region_expansion_context) = throw(MethodError(
    try_expand!, (rule, rule_i, run_region_expansion_context)
))

# Any leaf production rule is pretty simple -- push that leaf onto the stack.
function try_expand!(p::Union{ProdColor, ProdBlock, ProdOp}, rule_i::Int,
                     ctx::RunRegionExpansion{N})::Bool where {N}
    push!(ctx.run_state.found_leaves, RunLeaf{N}(
        ctx.region.symbol_index, rule_i,
        ctx.region.min, ctx.region.max
    ))
    return true
end

function try_expand!(p::ProdRename, rule_i::Int, ctx::RunRegionExpansion{N})::Bool where {N}
    push!(ctx.run_state.pending_depth_first, RunRegion{N}(
        p.symbol_index,
        ctx.region.min, ctx.region.max,
        ctx.region.depth + 1
    ))
    return true
end

"
Takes the space left over by a `slice()`'s explicitly-sized children,
  and properly distributes it to its weighted children.

At function start, `ctx.run_state.child_sizes` should hold each weighted child's weight.
On a successful completion, that array will hold their pixel sizes and this returns `true`.
On a failure (the `min`+`max` constraints can't all be met), returns `false`.
"
function distribute_weighted_space!(children::Vector{DefChild},
                                    space::Float64, region_length::Int,
                                    ctx::RunRegionExpansion)::Bool
    # This technique comes from CSS flexbox:
    #   children whose share goes out of bounds are settled at that bound,
    #   then the rest of the space is shared again among the unsettled children,
    #   repeat until nothing is out of bounds or bounds cannot be fixed.
    TOLERANCE = 1e-6
    sizes = ctx.run_state.child_sizes
    mins = resize!(ctx.run_state.child_mins, length(children))
    maxes = resize!(ctx.run_state.child_maxes, length(children))
    is_settled = resize!(ctx.run_state.child_is_settled, length(children))

    # Evaluate the limits, rounding them inwards to whole pixels so that rounding the sizes can't break them.
    # Explicitly-sized children are already settled.
    total_min::Float64 = 0.0
    total_max::Float64 = 0.0
    for (i, child) in enumerate(children)
        is_settled[i] = !child.is_weight
        if child.is_weight
            mins[i] = isnothing(child.weighting_min) ? 0.0 :
                          ceil(eval_amount(child.weighting_min, ctx; len=region_length) - TOLERANCE)
            maxes[i] = isnothing(child.weighting_max) ? Inf :
                           floor(eval_amount(child.weighting_max, ctx; len=region_length) + TOLERANCE)
            if mins[i] > maxes[i]
                return false
            end
            total_min += mins[i]
            total_max += maxes[i]
        end
    end
    if (space + TOLERANCE < total_min) || (space - TOLERANCE > total_max)
        return false
    end

    # Decide which group of children shares the space, and settle the other group.
    positive_weights_capacity::Float64 = 0.0
    for (i, child) in enumerate(children)
        if child.is_weight
            positive_weights_capacity += (sizes[i] > 0) ? maxes[i] : mins[i]
        end
    end
    zero_weights_share::Bool = (positive_weights_capacity < space - TOLERANCE)
    remaining_space = space
    for (i, child) in enumerate(children)
        if !child.is_weight
            continue
        elseif (sizes[i] > 0) && zero_weights_share
            sizes[i] = maxes[i]
            is_settled[i] = true
            remaining_space -= maxes[i]
        elseif (sizes[i] <= 0) && zero_weights_share
            sizes[i] = 1.0
        elseif sizes[i] <= 0
            sizes[i] = mins[i]
            is_settled[i] = true
            remaining_space -= mins[i]
        end
    end

    # Every unsettled child now has a positive weight.
    while true
        total_weight::Float64 = 0.0
        for i in 1:length(children)
            if !is_settled[i]
                total_weight += sizes[i]
            end
        end
        if total_weight <= 0
            # Every child has hit its limits!
            # We succeed iff there is no space left to distribute.
            return abs(remaining_space) <= TOLERANCE
        end
        share_per_weight = remaining_space / total_weight

        # Total up how far the shares are pushed by their limits.
        total_violation::Float64 = 0.0
        for i in 1:length(children)
            if !is_settled[i]
                share = share_per_weight * sizes[i]
                total_violation += clamp(share, mins[i], maxes[i]) - share
            end
        end

        # If the violations cancel out, every child can be clamped to its limits and we're done.
        if abs(total_violation) <= TOLERANCE
            for i in 1:length(children)
                if !is_settled[i]
                    sizes[i] = clamp(share_per_weight * sizes[i], mins[i], maxes[i])
                end
            end
            return true
        end

        # Otherwise settle the children which violate in the dominant direction, and try again.
        for i in 1:length(children)
            if !is_settled[i]
                share = share_per_weight * sizes[i]
                bound = (total_violation > 0) ? mins[i] : maxes[i]
                if (total_violation > 0) ? (share < bound) : (share > bound)
                    sizes[i] = bound
                    is_settled[i] = true
                    remaining_space -= bound
                end
            end
        end
    end
end

function try_expand!(p::ProdSlice, rule_i::Int, ctx::RunRegionExpansion)::Bool
    # Get the axis to slice along.
    axis_calc_result = eval_axis(p.axis, ctx)
    if isnothing(axis_calc_result)
        return false
    end
    (axis, reversed) = axis_calc_result
    region_length = convert(Int, run_region_size(ctx.region)[axis])

    # Evaluate the size term for each child.
    child_sizes = ctx.run_state.child_sizes
    resize!(child_sizes, length(p.children))
    for (i, child) in enumerate(p.children)
        child_sizes[i] = eval_amount(child.size, ctx; len=region_length)
    end

    # Finalize the size of each child.
    can_fit::Bool = (() -> begin
        # Count the total space occupied by explicitly-sized children,
        #   and the number of relatively-sized children.
        used_pixel_space::Float64 = 0.0
        n_weighted_children::Int = 0
        for (size, child) in zip(child_sizes, p.children)
            if child.is_weight
                n_weighted_children += 1
            else
                used_pixel_space += size
            end
        end

        # If the explicitly-sized children already eclipse the available space, give up.
        leftover::Float64 = region_length - used_pixel_space
        if leftover < -1e-6
            return false
        end
        leftover = max(0.0, leftover)

        # Give the extra space to the relatively-sized children, if any exist.
        if n_weighted_children > 0
            return distribute_weighted_space!(p.children, leftover, region_length, ctx)
        # Otherwise spread it out across the explicitly-sized children.
        elseif used_pixel_space > 0
            child_sizes .*= region_length / used_pixel_space
            return true
        # If all childrens' sizes evaluate to 0, consider this a failed rule application.
        else
            return false
        end
    end)()
    if !can_fit
        return false
    end

    # Put the children on top of the stack to be processed next.
    round_sizes!(ctx.run_state.child_lengths, child_sizes, region_length, ctx.calc_context.rng)
    push_children!(ctx, axis, reversed, i -> p.children[i].symbol_index)
    return true
end

function try_expand!(p::ProdRepeat, rule_i::Int, ctx::RunRegionExpansion)::Bool
    axis_data = eval_axis(p.axis, ctx)
    if isnothing(axis_data)
        return false
    end
    (axis, reversed) = axis_data
    len = convert(Int, run_region_size(ctx.region)[axis])

    # Evaluates a copy's (or separator's) size, or returns `nothing` if it's invalid.
    function eval_size(child::DefChild, min_size::Float64)::Optional{Float64}
        evaluated_size = eval_amount(child.size, ctx; len=len)
        if evaluated_size < min_size
            log_error("`repeat()` size `", child.size, "` should be ",
                        iszero(min_size) ? "at least 0" : "positive", "; got ", evaluated_size,
                        ". Leaving the `", ctx.op.symbols[ctx.region.symbol_index], "` region untouched")
            return nothing
        else
            return evaluated_size
        end
    end

    # Sizes which aren't evaluated per-copy are evaluated once, up front.
    fixed_child_size = p.eval_child_size_per_copy ? 0.0 : eval_size(p.repeated_child, eps(Float64))
    if isnothing(fixed_child_size)
        return false
    end
    fixed_separator_size = (isnothing(p.separator) || p.eval_separator_size_per_copy) ?
        0.0 :
        eval_size(p.separator, 0.0)
    if isnothing(fixed_separator_size)
        return false
    end

    # Add copies (and separators between them) until the next one doesn't fit.
    # Every copy should get at least one pixel, so there are never more copies than that.
    sizes = empty!(ctx.run_state.child_sizes)
    symbol_indices = empty!(ctx.run_state.child_symbol_indices)
    used = 0.0
    n_copies = 0
    while n_copies < len
        separator_size = 0.0
        if (n_copies > 0) && exists(p.separator)
            separator_size = p.eval_separator_size_per_copy ? eval_size(p.separator, 0.0) : fixed_separator_size
            if isnothing(separator_size)
                return false
            end
        end
        child_size = p.eval_child_size_per_copy ? eval_size(p.repeated_child, eps(Float64)) : fixed_child_size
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
        push!(symbol_indices, p.repeated_child.symbol_index)
        used += separator_size + child_size
        n_copies += 1
    end
    if n_copies < 1
        return false
    end

    # Hand out the leftover space.
    leftover = max(0.0, len - used)
    mode = p.leftover.mode
    if (mode == DefRepeatLeftoverMode.spread) && (n_copies < 2)
        mode = DefRepeatLeftoverMode.stretch # Nothing to spread
    end
    if mode in (DefRepeatLeftoverMode.stretch, DefRepeatLeftoverMode.spread)
        # Copies are at the odd indices, separators at the even ones.
        indices = (mode == DefRepeatLeftoverMode.stretch) ? (1:2:length(sizes)) : (2:2:length(sizes))
        if isnothing(p.separator)
            indices = 1:length(sizes)
        end
        total = foldl((subtotal, i) -> subtotal + sizes[i], indices; init=0.0) # Not `sum()`, which may use SIMD
        for i in indices
            sizes[i] += leftover * ((total > 0) ? (sizes[i] / total) : (1 / length(indices)))
        end
    elseif mode == DefRepeatLeftoverMode.before
        pushfirst!(sizes, leftover)
        pushfirst!(symbol_indices, p.leftover.symbol_index)
    elseif mode == DefRepeatLeftoverMode.after
        push!(sizes, leftover)
        push!(symbol_indices, p.leftover.symbol_index)
    elseif mode == DefRepeatLeftoverMode.around
        pushfirst!(sizes, leftover / 2)
        pushfirst!(symbol_indices, p.leftover.symbol_index)
        push!(sizes, leftover / 2)
        push!(symbol_indices, p.leftover.symbol_index)
    else
        error("Unhandled: ", mode)
    end

    # Push the children.
    round_sizes!(ctx.run_state.child_lengths, sizes, len, ctx.calc_context.rng)
    push_children!(ctx, axis, reversed, i -> symbol_indices[i])
    return true
end

function try_expand!(p::ProdInset, rule_i::Int, ctx::RunRegionExpansion{N})::Bool where {N}
    # Get the inset along each axis, on each side.
    region_size = run_region_size(ctx.region)
    eval_inset(c::CalcProgram, axis::Int) = convert(Int32, round(Int,
        eval_amount(c, ctx; len=convert(Int, region_size[axis]))
    ))
    single_amount = (p.per_axis || p.single_amount_per_axis) ? zero(Int32) : eval_inset(p.amounts[1].min, 1)
    min_amounts = CellIdx{N}() do axis
        if !p.per_axis
            p.single_amount_per_axis ? eval_inset(p.amounts[1].min, axis) : single_amount
        elseif axis <= length(p.amounts)
            eval_inset(p.amounts[axis].min, axis)
        else
            zero(Int32)
        end
    end
    max_amounts = CellIdx{N}() do axis
        if !p.per_axis
            min_amounts[axis]
        elseif axis <= length(p.amounts)
            # Note that a single amount applies to both sides,
            #    and is only evaluated once in case it's random.
            amount = p.amounts[axis]
            isnothing(amount.max) ? min_amounts[axis] : eval_inset(amount.max, axis)
        else
            zero(Int32)
        end
    end

    # The core can't be empty.
    if any(axis -> (min_amounts[axis] + max_amounts[axis]) >= region_size[axis], 1:N)
        return false
    end

    push_shell!(
        ctx,
        ctx.region.min + min_amounts,
        ctx.region.max - max_amounts,
        p.shell_symbol_index, p.shell_face_overrides, p.core_symbol_index
    )
    return true
end

function try_expand!(p::ProdPlace, rule_i::Int, ctx::RunRegionExpansion{N})::Bool where {N}
    # Calculate the box, relative to this region.
    local_box = eval_calc_box(log_error, p.box, run_region_size(ctx.region)) do calc, axis_inputs
        eval_calc(calc, ctx, 0; axis_inputs...)
    end
    if isnothing(local_box)
        return false
    end

    # Push the inner box and the faces around it.
    inner_offset = ctx.region.min - one(Int32)
    push_shell!(
        ctx,
        inner_offset + min_inclusive(local_box),
        inner_offset + max_inclusive(local_box),
        p.outer_symbol_index, p.shell_face_overrides, p.inner_symbol_index
    )
    return true
end

function try_expand!(p::ProdMirror, rule_i::Int, ctx::RunRegionExpansion{N})::Bool where {N}
    # Each axis may or may not be part of the mirror,
    #   and each mirrored axis may fill in the high-half or low-half as its source data.
    mirrored_axes_bitfield = zero(UInt32)
    high_axes_bitfield = zero(UInt32)
    for axis_calc in p.axes
        axis_data = eval_axis(axis_calc, ctx)
        if isnothing(axis_data)
            return false
        end
        (axis, reversed) = axis_data

        bit = one(UInt32) << (axis - 1)
        mirrored_axes_bitfield |= bit
        high_axes_bitfield = reversed ? (high_axes_bitfield | bit) : (high_axes_bitfield & ~bit)
    end

    # Register this mirror node.
    push!(ctx.run_state.found_mirrors, RunMirror{N}(
        ctx.region.symbol_index, ctx.region.min, ctx.region.max,
        mirrored_axes_bitfield, high_axes_bitfield, p.only_layout,
        length(ctx.run_state.found_leaves) + 1
    ))
    mirror_idx::Int = length(ctx.run_state.found_mirrors)

    # We want to expand the source area, then handle the destination which it mirrors into.
    # Remember that the 'pending' array is a stack, so push in reverse order.
    push!(ctx.run_state.pending_depth_first, RunMirrorEnd(mirror_idx))
    push!(ctx.run_state.pending_depth_first, RunRegion{N}(
        p.symbol_index,
        mirror_source(
            ctx.region.min, ctx.region.max,
            mirrored_axes_bitfield, high_axes_bitfield
        )...,
        ctx.region.depth + 1
    ))

    return true
end


"
Rounds the `in_sizes` to integers which add up to `total`,
  using the largest-remainder method with random tie-breaks.

The input size array is modified in the process, to avoid allocating an internal buffer.
"
function round_sizes!(out_sizes::Vector{Int}, in_sizes::Vector{Float64},
                      total::Int, rng::PRNG)
    @markovjunior_assert(minimum(in_sizes) >= -1e-6)

    # Floor each size into the output array, and keep the remainder in the input array.
    resize!(out_sizes, length(in_sizes))
    for i in 1:length(in_sizes)
        out_sizes[i] = floor(Int, in_sizes[i])
        in_sizes[i] -= out_sizes[i]
    end

    # Apply remainders as necessary to reach the `total` size.
    remaining_spaces::Int = total - sum(out_sizes)
    for _ in 1:remaining_spaces
        # Get the largest remainder(s).
        # Reservoir sampling allows us to randomly pick among them
        #   without building an explicit list of options.
        best_i::Int = 0
        best_count::Int = 0
        best_value::Float64 = -Inf
        for (i, remainder) in enumerate(in_sizes)
            if remainder > best_value
                (best_i, best_value, best_count) = (i, remainder, 1)
            elseif remainder == best_value
                best_count += 1
                if rand(rng, 1:best_count) == 1
                    best_i = i
                end
            end
        end

        # Apply the remainder.
        out_sizes[best_i] += 1
        in_sizes[best_i] = -Inf # Guaranteed to never be an option in future iterations
    end

    return nothing
end

"
Pushes a run of new sibling nodes onto the grammar's DFS stack (used in phase 1 of execution).

The children are to be laid out along axis `axis` through the current region,
   with their lengths pulled from the buffer `ctx.run_state.child_lengths`.
Child order can be conditionally reversed too.

The symbol representing each child's type is given implicitly,
  through the lambda `get_symbol_index(child_i)`.

Note that children are not pushed to the stack if their size is 0.
"
function push_children!(ctx::RunRegionExpansion{N}, axis::Int, reversed::Bool, get_symbol_index) where {N}
    next_pos::Int32 = reversed ? ctx.region.min[axis] : ctx.region.max[axis]
    for child_i in length(ctx.run_state.child_lengths):-1:1
        len = convert(Int32, ctx.run_state.child_lengths[child_i])
        if len < 1
            continue
        end

        child_start::Int32 = reversed ? next_pos : (next_pos - len + one(Int32))
        child_end::Int32 = reversed ? (next_pos + len - one(Int32)) : next_pos
        next_pos = reversed ? (child_end + one(Int32)) : (child_start - one(Int32))

        child_min = CellIdx{N}() do other_axis
            if other_axis == axis
                child_start
            else
                ctx.region.min[other_axis]
            end
        end
        child_max = CellIdx{N}() do other_axis
            if other_axis == axis
                child_end
            else
                ctx.region.max[other_axis]
            end
        end

        push!(ctx.run_state.pending_depth_first, RunRegion{N}(
            get_symbol_index(child_i),
            child_min, child_max,
            ctx.region.depth + 1
        ))
    end

    return nothing
end

"
Pushes child nodes within the current region for a 'core' box, and surrounding 'shells'.

If a shell is size-0 (because the core goes all the way to the edge on one axis),
  it is skipped.
Shell edges and corners go to the faces along the lowest axis (so X shells tend to be largest).
"
function push_shell!(ctx::RunRegionExpansion{N},
                     core_min::CellIdx{N}, core_max::CellIdx{N},
                     shell_symbol_index::Int,
                     face_overrides::Vector{DefFaceOverride},
                     core_symbol_index::Int) where {N}
    # Define our standard for indexing data by face.
    FACE_COUNT = N * 2
    face_idx(axis::Integer, is_min_side::Bool)::Int = (2 * convert(Int, axis)) - convert(Int, is_min_side)

    # Get the node name ("symbol") for each shell face -- by default all the same.
    face_symbol_indices = ctx.run_state.shell_face_symbol_indices
    resize!(face_symbol_indices, FACE_COUNT)
    fill!(face_symbol_indices, shell_symbol_index)
    for face in face_overrides
        axis_data = eval_axis(face.face, ctx,
                              " Using the default symbol for that face of the `", "` region")
        if isnothing(axis_data)
            continue
        end

        (axis, is_min_side) = axis_data
        face_symbol_indices[face_idx(axis, is_min_side)] = face.symbol_index
    end

    # Push in reverse order, so that the faces get expanded before the core.
    push!(ctx.run_state.pending_depth_first, RunRegion{N}(
        core_symbol_index,
        core_min, core_max,
        ctx.region.depth + 1
    ))
    # Priority goes to earlier axes when splitting up the shell -- for each shell face,
    #   earlier axes sit inside the core bounds and later axes spread across the whole region.
    axis_range_on_face(face, axis)::NTuple{2, Int32} = if axis < face
        (core_min[axis], core_max[axis])
    else
        (ctx.region.min[axis], ctx.region.max[axis])
    end
    for face_axis in N:-1:1
        for is_max_side in (true, false)
            symbol_index = face_symbol_indices[face_idx(face_axis, !is_max_side)]

            face_min = CellIdx{N}() do axis
                if axis != face_axis
                    axis_range_on_face(face_axis, axis)[1]
                elseif is_max_side
                    core_max[axis] + one(Int32)
                else
                    ctx.region.min[axis]
                end
            end
            face_max = CellIdx{N}() do axis
                if axis != face_axis
                    axis_range_on_face(face_axis, axis)[2]
                elseif is_max_side
                    ctx.region.max[axis]
                else
                    core_min[axis] - one(Int32)
                end
            end

            if face_min[face_axis] <= face_max[face_axis]
                push!(ctx.run_state.pending_depth_first, RunRegion{N}(
                    symbol_index,
                    face_min, face_max,
                    ctx.region.depth + 1
                ))
            end
        end
    end

    return nothing
end

"
Gets the source part of a mirrored region: along each mirrored axis, the low or high half.
Rounded up so it includes any middle slice.
"
function mirror_source(min::CellIdx{N}, max::CellIdx{N},
                       mirrored_axes::UInt32, source_high_axes::UInt32
                      )::Tuple{CellIdx{N}, CellIdx{N}} where {N}
    total_size = max - min + Int32(1)
    larger_half_size = CellIdx{N}(i -> cld(total_size[i], Int32(2)))

    return (
        CellIdx{N}() do a
            if has_axis(mirrored_axes, a) && has_axis(source_high_axes, a)
                max[a] - larger_half_size[a] + one(Int32)
            else
                min[a]
            end
        end,
        CellIdx{N}() do a
            if has_axis(mirrored_axes, a) && !has_axis(source_high_axes, a)
                min[a] + larger_half_size[a] - one(Int32)
            else
                max[a]
            end
        end
    )
end
mirror_source(rmc::RunMirrorCopy) = mirror_source(rmc.min, rmc.max, rmc.axes, rmc.flipped_axes)

"Applies a mirror op after its source region is finished, during the first grammar phase (layout)"
function finish_mirror!(run_state::RunState{N}, mirror::RunMirror{N}) where {N}
    # Pixel mirrors are leaf-like ops, running in a later phase.
    if !mirror.only_layout
        push!(run_state.found_leaves, RunMirrorCopy{N}(
            mirror.min, mirror.max,
            mirror.axes, mirror.source_high_axes
        ))
        return nothing
    end

    # Layout mirrors copy all leaf nodes from the source-half to the destination-half.
    # Mirrored axes are unfolded one at a time,
    #  each one duplicating *every* leaf gathered so far in this process.

    (source_min, source_max) = mirror_source(mirror.min, mirror.max,
                                             mirror.axes, mirror.source_high_axes)
    reflect_across_region(axis, pos) = mirror.min[axis] + mirror.max[axis] - pos

    for axis in 1:N
        if !has_axis(mirror.axes, axis)
            continue
        end
        axis_bit::UInt32 = one(UInt32) << (axis - 1)
        is_source_high::Bool = has_axis(mirror.source_high_axes, axis)

        # Don't reflect the copies made along this same axis.
        last_leaf_index::Int = length(run_state.found_leaves)
        for leaf_i in mirror.first_leaf_index:last_leaf_index
            leaf = run_state.found_leaves[leaf_i]
            (leaf_min, leaf_max) = (leaf.min, leaf.max) # Type-stable even though `leaf` is a Union

            # Find the coordinates of the reflected leaf.
            # For regions of odd length, exclude the shared middle-slice between source and dest.
            new_axis_min = reflect_across_region(axis, leaf_max[axis])
            new_axis_max = reflect_across_region(axis, leaf_min[axis])
            if is_source_high
                new_axis_max = min(new_axis_max, source_min[axis] - one(Int32))
            else
                new_axis_min = max(new_axis_min, source_max[axis] + one(Int32))
            end
            if new_axis_min > new_axis_max # Was the leaf 1-wide and on the middle slice?
                continue
            end
            new_min = CellIdx{N}(a -> (a == axis) ? new_axis_min : leaf_min[a])
            new_max = CellIdx{N}(a -> (a == axis) ? new_axis_max : leaf_max[a])

            # Recreate a mirrored version of this leaf.
            push!(run_state.found_leaves, if leaf isa RunMirrorCopy
                RunMirrorCopy{N}(new_min, new_max, leaf.axes, leaf.flipped_axes ⊻ axis_bit)
            else
                RunLeaf{N}(leaf.symbol_index, leaf.rule_index, new_min, new_max)
            end)
        end
    end

    return nothing
end


#############
#  Parsing

##  Helpers  ##

"Finds a symbol in the given lookup; failure throws a standard parsing error"
function parse_symbol(inputs::MacroParserInputs, loc, expr,
                      symbol_idx_lookup::Dict{Symbol, Int}
                     )::Int
    if !isa(expr, Symbol)
        raise_parse_error(loc, inputs,
            "Expected a symbol (or `_`); got `", expr, "`"
        )
    elseif !haskey(symbol_idx_lookup, expr)
        raise_parse_error(loc, inputs,
            "Unknown symbol `", expr,
            "`; either a typo or you forgot to provide rules for it"
        )
    else
        return symbol_idx_lookup[expr]
    end
end

"Parses a child node expression, like `Room` or `Wall{3}` or `Gap{w=2, min=4}`"
function parse_child(inputs::MacroParserInputs, loc, expr,
                     symbol_idx_lookup::Dict{Symbol, Int}
                     ;
                     allow_weight::Bool)::DefChild
    # Split the name from the size arguments.
    nameExpr = nothing
    argExprs = nothing
    if expr isa Symbol
        nameExpr = expr
        argExprs = [ ]
    elseif !@capture(expr, nameExpr_{argExprs__})
        raise_parse_error(loc, inputs,
            "Expected a child like `Room`, `Wall{3}`, or `Gap{w=2, min=4}`; got `", expr, "`"
        )
    end
    symbol_index = parse_symbol(inputs, loc, nameExpr, symbol_idx_lookup)

    # Separate the pixel size from the weighted settings (`w=`, `min=`, `max=`).
    pixel_size_exprs = [ ]
    weighted_settings = Dict{Symbol, Any}()
    for a in argExprs
        if Base.isexpr(a, :(=)) # Inside braces, Julia parses `w=...` as an assignment
            if !in(a.args[1], (:w, :min, :max))
                raise_parse_error(loc, inputs,
                    "A child's settings are `w=...`, `min=...`, and `max=...`; got `", expr, "`"
                )
            elseif haskey(weighted_settings, a.args[1])
                raise_parse_error(loc, inputs, "`", a.args[1], "` is given more than once in `", expr, "`")
            end
            weighted_settings[a.args[1]] = a.args[2]
        else
            push!(pixel_size_exprs, a)
        end
    end

    # Interpret the size.
    if length(pixel_size_exprs) > 1
        raise_parse_error(loc, inputs, "Child `", expr, "` has more than one size")
    elseif !isempty(pixel_size_exprs)
        size_expr = only(pixel_size_exprs)
        if @capture(size_expr, each(__))
            raise_parse_error(loc, inputs, "Only the children of `repeat()` can use `each(...)`; got `", expr, "`")
        elseif !isempty(weighted_settings)
            raise_parse_error(loc, inputs,
                "Child `", expr, "` has a size in pixels, so it can't also have `w=`, `min=`, or `max=`"
            )
        end
        pixel_size = parse_markovjunior_calc(inputs, loc, size_expr, CALC_SIZE_ENV, "Size")
        return DefChild(symbol_index, pixel_size, false, nothing, nothing)
    elseif !allow_weight
        raise_parse_error(loc, inputs, "Child `", expr, "` needs a size in pixels, like `", nameExpr, "{3}`")
    else
        parse_setting(name, description) = if haskey(weighted_settings, name)
            parse_markovjunior_calc(inputs, loc, weighted_settings[name], CALC_SIZE_ENV, description)
        else
            nothing
        end
        return DefChild(
            symbol_index,
            something(parse_setting(:w, "Weight"), calc_compile(1, CALC_SIZE_ENV)),
            true,
            parse_setting(:min, "Min size"),
            parse_setting(:max, "Max size")
        )
    end
end

"
Parses a child node expression, just like `parse_child()`,
  but with support for `each(...)` syntax in the size (like `Room{each(3:5)}`).

Includes a second return value for whether the `each(...)` syntax was used.
"
function parse_child_eachable(inputs::MacroParserInputs, loc, expr,
                              symbol_idx_lookup::Dict{Symbol, Int}
                             )::Tuple{DefChild, Bool}
    nameExpr = nothing
    eachArgs = nothing
    per_copy = @capture(expr, nameExpr_{each(eachArgs__)})

    if per_copy
        if length(eachArgs) != 1
            raise_parse_error(loc, inputs, 
                "Expected `each(...)` to have one argument; got ", length(eachArgs), ": [\n  ",
                iter_join(eachArgs, "\n  ")...,
                "\n]"
            )
        else
            expr = Expr(:curly, nameExpr, eachArgs[1])
        end
    end

    child = parse_child(inputs, loc, expr, symbol_idx_lookup; allow_weight=false)
    return (child, per_copy)
end

"
Separates a production's arguments into positional and keyword ones,
  checking that the keywords are allowed and not repeated.
"
function parse_call_args(inputs::MacroParserInputs, loc, call_expr::Expr,
                         allowed_keywords::Tuple{Vararg{Symbol}}
                        )::Tuple{Vector{Any}, Dict{Symbol, Any}}
    positional = Any[ ]

    keywords = Dict{Symbol, Any}()
    function add_keyword(kw)
        # Make sure it's actually a keyword arg.
        if !Base.isexpr(kw, :kw) || !isa(kw.args[1], Symbol)
            raise_parse_error(loc, inputs, "Expected a keyword argument like `name=value`; got `", kw, "`")
        end
        (name, value) = kw.args

        # Make sure it's unique and allowed.
        if !in(name, allowed_keywords)
            raise_parse_error(loc, inputs,
                "`", call_expr.args[1], "()` has no `", name, "` parameter",
                isempty(allowed_keywords) ? "" : string(
                    "; it takes ", iter_join(Iterators.map(k -> "`$k`", allowed_keywords), ", ")...
                )
            )
        elseif haskey(keywords, name)
            raise_parse_error(loc, inputs, "`", name, "` is given more than once")
        end

        keywords[name] = value
        return nothing
    end

    for arg in call_expr.args[2:end]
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
function parse_faces(inputs::MacroParserInputs, loc, exprs,
                     symbol_idx_lookup::Dict{Symbol, Int}
                    )::Vector{DefFaceOverride}
    return map(exprs) do expr
        faceExpr = nothing
        symbolExpr = nothing
        if @capture(expr, faceExpr_ => symbolExpr_)
            return DefFaceOverride(
                parse_axis(inputs, loc, faceExpr),
                parse_symbol(inputs, loc, symbolExpr, symbol_idx_lookup)
            )
        else
            raise_parse_error(loc, inputs,
                              "Expected something like `-y => Wall`; got `", expr, "`")
        end
    end
end

"Checks for a list and/or tuple expression"
is_list_expr(expr)::Bool = Base.isexpr(expr, :vect) || Base.isexpr(expr, :tuple)

"
Parses a per-axis expression -- either a singleton which is broadcasted, or an explicit list.
Executes your own lambda `parse_value` on each individual element.

If the former, returns `false` with a one-element array.
If the latter, returns `true` with a per-axis array.
"
function parse_per_axis(parse_value, ::Type{T},
                        inputs::MacroParserInputs, loc, expr
                       )::Tuple{Vector{T}, Bool} where {T}
    return if is_list_expr(expr)
        (T[ parse_value(e) for e in expr.args ], true)
    else
        (T[ parse_value(expr) ], false)
    end
end

"Parses a calculator expression for an axis.
If the expression is a constant value then that value puts a floor on the algo's dimensionality.
"
function parse_axis(inputs::MacroParserInputs, loc, expr)::CalcProgram
    axis = parse_markovjunior_calc(inputs, loc, expr, CALC_ENV, "Axis")

    if calc_is_constant(axis)
        v = calc_constant_value(axis)
        if (v isa Int) && !iszero(v)
            inputs.min_dims = max(inputs.min_dims, abs(v))
        else
            raise_parse_error(loc, inputs,
                "Expected an axis value like `x`, `-y`, or `3`; got `",
                    expr, "` = ", v
            )
        end
    end
    return axis
end


##  Top-level  ##

function parse_production_rule(inputs::MacroParserInputs, loc, expr,
                               symbol_idx_lookup::Dict{Symbol, Int}
                              )::Production
    axisExpr = nothing    # @capture local vars as part of a chain of 'if' statements
    childExprs = nothing  #   apparently need to be declared beforehand.

    if expr isa Char
        if haskey(CELL_CODE_BY_CHAR, expr)
            return ProdColor(CELL_CODE_BY_CHAR[expr])
        else
            raise_parse_error(loc, inputs, "Unsupported color value '", expr, "'")
        end
    elseif expr isa Symbol
        return ProdRename(parse_symbol(inputs, loc, expr, symbol_idx_lookup))
    elseif @capture(expr, slice(axisExpr_, childExprs__))
        if isempty(childExprs)
            raise_parse_error(loc, inputs,
                "Expected `slice(axis, children...)` with at least one child; got `",
                expr, "`"
            )
        end
        return ProdSlice(
            parse_axis(inputs, loc, axisExpr),
            DefChild[
                parse_child(inputs, loc, c, symbol_idx_lookup; allow_weight=true)
                  for c in childExprs
            ]
        )
    elseif @capture(expr, repeat(__))
        (args, keywords) = parse_call_args(inputs, loc, expr, (:leftover, ))
        if !in(length(args), 2:3)
            raise_parse_error(loc, inputs,
                "Expected `repeat(axis, Child{size}[, Separator{size}][; leftover=...])`",
                "; got `", expr, "`"
            )
        end

        (child, eval_child_size_per_copy) = parse_child_eachable(inputs, loc, args[2],
                                                                 symbol_idx_lookup)
        (separator, eval_separator_size_per_copy) = if length(args) >= 3
            parse_child_eachable(inputs, loc, args[3], symbol_idx_lookup)
        else
            (nothing, false)
        end

        # Extract the leftover expression, if one exists.
        leftover_expr = get(keywords, :leftover, :stretch)
        leftoverMode = nothing
        leftoverSymbol = nothing
        leftover_mode::Optional{E_DefRepeatLeftoverMode} = if leftover_expr isa Symbol
            tryparse(E_DefRepeatLeftoverMode, leftover_expr)
        elseif @capture(leftover_expr, leftoverMode_Symbol(leftoverSymbol_))
            tryparse(E_DefRepeatLeftoverMode, leftoverMode)
        else
            nothing # Invalid format; throw an error in a few lines
        end

        # Parse the leftover expression.
        leftover_has_child::Bool = leftover_mode in LEFTOVER_CHILD_MODES
        if isnothing(leftover_mode) || (leftover_has_child != exists(leftoverSymbol))
            raise_parse_error(loc, inputs,
                "Expected `leftover=` to be `stretch`, `spread`, `before(Symbol)`, ",
                "`after(Symbol)`, or `around(Symbol)`; got `", leftover_expr, "`"
            )
        end
        leftover = DefRepeatLeftover(
            leftover_mode,
            if leftover_has_child
                parse_symbol(inputs, loc, leftoverSymbol, symbol_idx_lookup)
            else
                NOOP_SYMBOL_INDEX
            end
        )
        if (leftover.mode == DefRepeatLeftoverMode.spread) && isnothing(separator)
            raise_parse_error(loc, inputs, "`leftover=spread` mode requires a separator symbol")
        end

        return ProdRepeat(
            parse_axis(inputs, loc, args[1]),
            child, eval_child_size_per_copy,
            separator, eval_separator_size_per_copy,
            leftover
        )
    elseif @capture(expr, inset(__))
        # Extract the arguments.
        (args, _) = parse_call_args(inputs, loc, expr, ())
        if length(args) < 3
            raise_parse_error(loc, inputs,
                "Expected `inset(amount, Core, Shell, faces...)`; got only ",
                length(args), " parameters"
            )
        end

        # A single amount may be wrapped in `each(...)` to evaluate it separately per axis.
        amount_expr = args[1]
        is_each = @capture(amount_expr, each(eachArgs__))
        if is_each
            if (length(eachArgs) != 1) || is_list_expr(eachArgs[1])
                raise_parse_error(loc, inputs,
                    "Expected `each(amount)` with a single amount, like `each(1:3)`; got `",
                    amount_expr, "`"
                )
            end
            amount_expr = eachArgs[1]
        end

        # Parse the inset amounts.
        # Each axis can have one value or a tuple of (min, max).
        parse_amount(a) = parse_markovjunior_calc(inputs, loc, a, CALC_SIZE_ENV, "Inset amount")
        (amounts, per_axis) = parse_per_axis(DefInsetAmount, inputs, loc, amount_expr) do a
            if is_list_expr(a)
                if length(a.args) == 2
                    DefInsetAmount(parse_amount(a.args[1]), parse_amount(a.args[2]))
                else
                    raise_parse_error(loc, inputs,
                        "Expected an inset amount or `[low, high]` pair of them; got `",
                        a, "`"
                    )
                end
            else
                DefInsetAmount(parse_amount(a), nothing)
            end
        end
        if isempty(amounts)
            raise_parse_error(loc, inputs, "`inset()` needs an amount")
        end

        return ProdInset(
            amounts, per_axis,
            !per_axis && (is_each || calc_mentions(amounts[1].min, (:len, ))),
            parse_symbol(inputs, loc, args[2], symbol_idx_lookup),
            parse_symbol(inputs, loc, args[3], symbol_idx_lookup),
            parse_faces(inputs, loc, args[4:end], symbol_idx_lookup)
        )
    elseif @capture(expr, place(__))
        # Extract the arguments.
        (args, _) = parse_call_args(inputs, loc, expr, ())
        if length(args) < 3
            raise_parse_error(loc, inputs, "Expected `place(box, Inner, Outer, faces...)`; got `", expr, "`")
        end

        return ProdPlace(
            parse_markovjunior_calc_box(inputs, loc, args[1], CALC_BOX_ENV),
            parse_symbol(inputs, loc, args[2], symbol_idx_lookup),
            parse_symbol(inputs, loc, args[3], symbol_idx_lookup),
            parse_faces(inputs, loc, args[4:end], symbol_idx_lookup)
        )
    elseif @capture(expr, mirror(__))
        (args, _) = parse_call_args(inputs, loc, expr, ())
        if !in(length(args), 2:3) || ((length(args) == 3) && (args[3] != :layout))
            raise_parse_error(loc, inputs, "Expected `mirror(axes, Source[, layout])`; got `", expr, "`")
        end

        (axes, axes_is_list) = parse_per_axis(CalcProgram, inputs, loc, args[1]) do a
            parse_axis(inputs, loc, a)
        end
        if isempty(axes)
            raise_parse_error(loc, inputs, "`mirror()` needs at least one axis")
        end

        return ProdMirror(
            axes,
            parse_symbol(inputs, loc, args[2], symbol_idx_lookup),
            length(args) == 3
        )
    elseif any(h -> Base.isexpr(expr, h), (:hcat, :vcat, :ncat, :vect))
        block = parse_markovjunior_rewrite_block(inputs, loc, expr,
                                                 allow_wildcard=true, allow_set=true,
                                                 allow_list=false, allow_lookup=false)
        n_block_dims = scale_ops_block_dims!(inputs, (block, ))
        return ProdBlock(scale_ops_normalize_block(UpscaleCellDest, block, n_block_dims))
    elseif Base.isexpr(expr, :macrocall)
        ops = parse_markovjunior_sequence_main_block(expr, loc, inputs)
        check_markovjunior_scoped_ops(inputs, loc, "`@split`", ops)
        return ProdOp(only(ops))
    elseif @capture(expr, *(__)) || @capture(expr, _ / _)
        raise_parse_error(loc, inputs,
            "A rule's weight goes on the left side, like `Room *2 => production`; got `", expr, "`"
        )
    else
        raise_parse_error(loc, inputs,
            "Expected `slice()`, `repeat()`, `inset()`, `place()`, `mirror()`, ",
            "another symbol, a 'C' color, `_`, a `[ ... ]` block, or an Op; got `",
            expr, "`"
        )
    end
end

function parse_markovjunior_op(::Val{Symbol("@split")}, inputs::MacroParserInputs,
                               loc, expr_args, expr_line)
    # Extract the different kinds of arguments and validate.
    expr_args = collect(Any, expr_args)
    inherit_biases::Bool = !isempty(expr_args) && (expr_args[1] == :inherit_biases)
    if !in(length(expr_args), (1 + inherit_biases):2)
        raise_parse_error(loc, inputs, "Expected `@split [inherit_biases] begin ... end`")
    end
    rule_defs::Vector = begin
        block = expr_args[1 + inherit_biases]
        if Base.isexpr(block, :block)
            block.args
        else
            raise_parse_error(loc, inputs, "Main grammar section must be a `begin ... end` block")
        end
    end

    # The rules are their own scope for `@calc` statements, and each rule only sees the ones before it.
    return with_calc_inner_stack(inputs) do
        # Scan the rule definitions; extract their parts and grab all defined symbols.
        symbol_idx_lookup = Dict{Symbol, Int}(
            ROOT_SYMBOL => ROOT_SYMBOL_INDEX,
            NOOP_SYMBOL => NOOP_SYMBOL_INDEX
        )
        symbols = [ Symbol(), Symbol() ]
        symbols[ROOT_SYMBOL_INDEX] = ROOT_SYMBOL
        symbols[NOOP_SYMBOL_INDEX] = NOOP_SYMBOL
        rule_sources = Vector{@NamedTuple{loc::Any, symbol_idx::Int, guard::Any, weight::Any, rhs::Any,
                                          n_calc_defs::Int}}()
        parse_markovjunior_block(rule_defs) do rule_loc, line
            rule_loc = something(rule_loc, loc)

            # First handle @calc statements -- users may keep them among our rules for convenience.
            if try_parse_markovjunior_calc!(inputs, rule_loc, line)
                return nothing
            end

            # Otherwise it's a real rule, like `Node => slice(...)`.
            with_parser_stacktrace(inputs, "Rule $(length(rule_sources) + 1)") do
                lhsExpr = nothing
                rhsExpr = nothing
                if !@capture(line, lhsExpr_ => rhsExpr_)
                    raise_parse_error(rule_loc, inputs,
                                      "Expected a rule like `Name => production`; got `", line, "`")
                end

                # The left side may end with a weight, `*N` or `/N`.
                # Note that a node and its guard are never arithmetic,
                #   so any top-level multiplication or division is a weight.
                unweightedExpr = nothing
                weightExprs = nothing
                divisorExpr = nothing
                weight_expr = if @capture(lhsExpr, *(unweightedExpr_, weightExprs__)) && !isempty(weightExprs)
                    if length(weightExprs) == 1
                        weightExprs[1]
                    else
                        Expr(:call, :*, weightExprs...)
                    end
                elseif @capture(lhsExpr, unweightedExpr_ / divisorExpr_)
                    :( 1 / $divisorExpr )
                else
                    unweightedExpr = lhsExpr
                    1
                end

                # The rest should be `Node` or `Node(guard)`.
                nameExpr = nothing
                guardExpr = nothing
                if @capture(unweightedExpr, nameExpr_Symbol(guardExpr_))
                    # (local vars already captured)
                elseif unweightedExpr isa Symbol
                    nameExpr = unweightedExpr
                else
                    raise_parse_error(rule_loc, inputs,
                        "Expected a symbol, optionally with a guard and/or weight ",
                        "like `Room(size_min() > 3) *2`; got `", lhsExpr, "`"
                    )
                end
                if nameExpr == NOOP_SYMBOL
                    raise_parse_error(rule_loc, inputs,
                                      "`_` is a special name which can't have custom rules")
                end

                # Extract this rule definition.
                symbol_index = get!(symbol_idx_lookup, nameExpr) do
                    push!(symbols, nameExpr)
                    length(symbols)
                end
                push!(rule_sources, (loc=rule_loc, symbol_idx=symbol_index, guard=guardExpr, weight=weight_expr,
                                     rhs=rhsExpr, n_calc_defs=length(inputs.calc_stack)))
            end
        end
        if !any(r -> (r.symbol_idx == ROOT_SYMBOL_INDEX), rule_sources)
            raise_parse_error(loc, inputs,
                              "`@split` needs a `", ROOT_SYMBOL, "` rule, for the whole grid")
        end

        # Now that we have all the metadata, parse each rule.
        # Hide the existing bias stack for the duration of this grammar,
        #    unless 'inherit_biases' is true.
        rules_per_symbol = [ DefRule[ ] for _ in symbols ]
        outer_bias_stack = inputs.bias_stack
        if !inherit_biases
            inputs.bias_stack = Stack{Vector{AbstractMarkovBias}}(16)
        end
        all_calc_defs = inputs.calc_stack
        try
            for (rule_i, rule) in enumerate(rule_sources)
                inputs.calc_stack = all_calc_defs[1:rule.n_calc_defs]
                with_parser_stacktrace(inputs, "Rule $rule_i, for `$(symbols[rule.symbol_idx])`") do
                    guard = if isnothing(rule.guard)
                        nothing
                    else
                        parse_markovjunior_calc(inputs, rule.loc, rule.guard, CALC_ENV, "Guard")
                    end

                    weight = parse_markovjunior_calc(inputs, rule.loc, rule.weight, CALC_ENV, "Weight")
                    if calc_is_constant(weight)
                        # Catch huge finite weights, that would break our handling of 0/inf weights.
                        v = calc_constant_value(weight)
                        is_valid = isa(v, Real) && !isa(v, Bool) && (
                            iszero(v) ||
                            (isinf(v) && (v > 0)) ||
                            (RULE_WEIGHT_FINITE_RANGE[1] <= v <= RULE_WEIGHT_FINITE_RANGE[2])
                        )
                        if !is_valid
                            raise_parse_error(rule.loc, inputs,
                                "A rule's weight should be 0, `Inf`, or between ",
                                RULE_WEIGHT_FINITE_RANGE[1], " and ", RULE_WEIGHT_FINITE_RANGE[2],
                                "; got `", v, "` from `", rule.weight, "`"
                            )
                        end
                    end
                    production = parse_production_rule(inputs, rule.loc, rule.rhs, symbol_idx_lookup)
                    push!(rules_per_symbol[rule.symbol_idx], DefRule(guard, weight, production))
                end
            end
        finally
            inputs.bias_stack = outer_bias_stack
            inputs.calc_stack = all_calc_defs
        end

        return MarkovOpSplit(inherit_biases, symbols, rules_per_symbol)
    end
end
 

end # module
