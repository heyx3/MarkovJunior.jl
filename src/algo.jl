#######################
#  Logging

"Enable detailed algorithm logging by redefining this to return `true`"
log_logic() = false

LOG_LOGIC_TAB::String = ""
macro logic_tab_in()
    MJ = @__MODULE__
    return quote
        if $log_logic()
            $MJ.LOG_LOGIC_TAB::String *= "    "
        end
        nothing
    end
end
macro logic_tab_out()
    MJ = @__MODULE__
    return quote
        if $log_logic()
            $MJ.LOG_LOGIC_TAB = $MJ.LOG_LOGIC_TAB[5:end]
        end
        nothing
    end
end

macro logic_log(args...)
    MJ = @__MODULE__
    return quote
        if $log_logic()
            text = join(map(tuple( $(esc.(args)...)) ) do arg
                if arg isa String
                    replace(arg, "\n"=>"\n$($MJ.LOG_LOGIC_TAB)")
                elseif arg == '\n'
                    "\n$($MJ.LOG_LOGIC_TAB)"
                else
                    replace(string(arg), "\n"=>"\n$($MJ.LOG_LOGIC_TAB)")
                end
            end)
            # Printing may yield to other tasks (see `with_outside_float_env()`).
            $MJ.with_outside_float_env(() -> print(stderr, text))
        end
        nothing
    end
end
macro logic_logln(args...)
    MJ = @__MODULE__
    return :(
        $MJ.@logic_log(
            $(esc.(args)...),
            '\n'
        )
    )
end

"
Prints a line to `stderr` about a problem during an algorithm run, without stopping it.
Use this instead of printing directly, because printing may yield to other tasks
  (see `with_outside_float_env()`).
"
macro logic_err(args...)
    MJ = @__MODULE__
    return quote
        text = string($(esc.(args)...))
        $MJ.with_outside_float_env(() -> println(stderr, text))
        nothing
    end
end


##################
#  Types

abstract type AbstractMarkovOp end
abstract type AbstractMarkovBias end

# Equality between ops and between biases is important for testing.
# We set a standard implementation of checking their precise types
#   and comparing their individual fields with == (by default Julia would use === on the fields).
Base.:(==)(a::AbstractMarkovOp, b::AbstractMarkovOp) =
    (typeof(a) == typeof(b)) && all(
        f -> getfield(a, f) == getfield(b, f),
        fieldnames(typeof(a))
    )
#


struct MarkovAlgorithm
    initial_fill::UInt8

    fixed_dimension::Optional{Int}
    min_dimension::Int # Will be 1 if there aren't any restrictions;
                       #   will be fixed_dimension if it exists

    sequence::Vector{AbstractMarkovOp}

    # Pragmas should be added to the top of the algorithm block,
    #   and are stored here both chronologically and in a Dict lookup.
    pragmas_chronological::Vector{Pair{Symbol, Int}} # Each key to its index -- `args = pragmas_map[key][value]`
    pragmas_map::Dict{Symbol, Vector{Vector{Any}}} # Each key maps to a list of its arguments each time it was invoked, in chronological order

    # "Add-ons" can be added by the user after parsing is finished,
    #    to inject per-instance parameters.
    add_ons::Dict{Symbol, Any}
end
Base.:(==)(a::MarkovAlgorithm, b::MarkovAlgorithm) = (
    a.initial_fill == b.initial_fill &&
    a.fixed_dimension == b.fixed_dimension &&
    a.min_dimension == b.min_dimension &&
    a.sequence == b.sequence &&
    a.pragmas_chronological == b.pragmas_chronological &&
    a.pragmas_map == b.pragmas_map &&
    a.add_ons == b.add_ons
)


"The tag that is emitted right after the algorithm starts, allowing you to decide when to actually let it run"
const TAG_ALGO_STARTING = :ALGORITHM_STARTING
"
The tag for when a new, separate grid (*not* a view of the current one) becomes the current grid.
The first one is the algorithm's initial grid, before the first tick; after that they're Ops' temporary grids.
"
const TAG_PUSH_GRID = :ALGORITHM_PUSHED_GRID
"The tag for when an Op reallocates the current grid"
const TAG_NEW_GRID = :ALGORITHM_REPLACED_GRID
"
The tag for when an Op is about to release the temp grid from the last `TAG_PUSH_GRID`.
The algorithm's initial grid is never popped.
"
const TAG_POP_GRID = :ALGORITHM_POPPED_GRID
"The tag for a completed algorithm run"
const TAG_ALGO_COMPLETED = :ALGORITHM_COMPLETED
"The tag for a canceled algorithm run"
const TAG_ALGO_CANCELED = :ALGORITHM_CANCELED

"The tags which are always followed by a reference to a new grid/view"
const CHANGING_GRID_TAGS = Set{Symbol}([
    TAG_NEW_GRID,
    TAG_PUSH_GRID, TAG_POP_GRID
])
const BUILTIN_TAGS = Set{Symbol}([
    TAG_ALGO_STARTING, CHANGING_GRID_TAGS...,
    TAG_ALGO_COMPLETED, TAG_ALGO_CANCELED
])
const IMPORTANT_BUILTIN_TAGS = Set{Symbol}([
    CHANGING_GRID_TAGS...,
    TAG_ALGO_COMPLETED, TAG_ALGO_CANCELED
])

"The leading character of a tag which marks it as a mutable event (users may modify the grid while it's paused)"
const MUTABLE_EVENT_TAG_PREFIX = '!'
"Checks whether the given tag represents a mutable event, without allocating a String"
@inline is_mutable_event_tag(tag::Symbol)::Bool =
    unsafe_load(Base.unsafe_convert(Ptr{UInt8}, tag)) == UInt8(MUTABLE_EVENT_TAG_PREFIX)

"
Ticks level 1 and 2 are very minor events
  that we usually don't want to waste any CPU cycles on checking.
"
const STANDARD_MIN_COMPILE_TIME_TICK_PRIORITY = 3
"The tick priority for the end of a normal Op, like @rewrite"
const STANDARD_END_OF_OP_TICK_PRIORITY = 4

"
Internal error type which signals that the algorithm has been canceled.

This is caught at the top of the algorithm loop; all Ops/Biases/etc.
  must not prevent it from propagating upward!
"
struct ErrorCancelAlgo <: Exception end
Base.showerror(io::IO, ::ErrorCancelAlgo) = error("ErrorCancelAlgo should never go uncaught!")

"""
Which tagged events get skipped instead of being sent to users.
# The important built-in ones (new/pushed/popped grid, and canceled/completed) are never skipped.
#   * `none_skippable`: all tagged events happen.
#   * `immutable_skippable`: only mutable events (see `is_mutable_event_tag()`) happen.
#   * `all_skippable`: no other tagged events happen.
"""
@bp_enum(SkipTaggedEvents,
    none_skippable,
    immutable_skippable,
    all_skippable
)

"
Controls ticking, tagged events, and cancellation.
You may edit any of these settings mid-run.
"
mutable struct MarkovTickSettings{MinCompileTimePriority}
    # The above type parameter removes low-priority ticks at compile time;
    #   this removes further ones with runtime checks.
    min_runtime_priority::Int

    skip_tagged_events::E_SkipTaggedEvents
    cancel_algo::Bool

    # A hint to algorithm logic that the visual output matters;
    #   without this there are some clever optimizations that re-order events.
    #
    # Implemented as a stack so that specific sequences can push and pop their own hint.
    # An empty stack represents 'false'.
    animated::Vector{Bool}

    MarkovTickSettings(min_tick_priority::Integer = STANDARD_MIN_COMPILE_TIME_TICK_PRIORITY
                       ;
                       skip_tagged_events::E_SkipTaggedEvents = SkipTaggedEvents.none_skippable
                      ) = new{min(convert(Int, min_tick_priority), STANDARD_MIN_COMPILE_TIME_TICK_PRIORITY)}(
        convert(Int, min_tick_priority),
        skip_tagged_events,
        false, preallocated_vector(Bool, 2)
    )
end
is_animated(t::MarkovTickSettings)::Bool = !isempty(t.animated) && t.animated[end]

"Checks whether the given tagged event would be sent to users, rather than skipped"
function is_tagged_event_emitted(t::MarkovTickSettings, tag::Symbol)::Bool
    if (t.skip_tagged_events == SkipTaggedEvents.none_skippable) || in(tag, IMPORTANT_BUILTIN_TAGS)
        return true
    elseif t.skip_tagged_events == SkipTaggedEvents.immutable_skippable
        return is_mutable_event_tag(tag)
    elseif t.skip_tagged_events == SkipTaggedEvents.all_skippable
        return false
    else
        error("Unhandled: ", t.skip_tagged_events)
    end
end

const AlgoCommsChannel = Channel{Union{Int, Symbol, CellGrid}}


"
A specific grid/grid-view with associated metadata.
The running algorithm keeps a stack of these, and the topmost element is what Ops should operate on.
"
mutable struct GridFrame
    grid::CellGrid

    # If false, this frame is a view into an earlier one.
    owns_memory::Bool
    # Whether Ops may replace/resize this grid (by calling `markov_opalgo_new_grid()`).
    # Always false if `owns_memory` is false.
    can_reallocate::Bool

    # Uniquely identifies this grid-allocation within the whole run.
    id::Int

    # How many cells of `grid` are actually being worked on.
    # Usually it's the whole thing, but some ops (`@within_regions`) work on a masked subset.
    area::Int
    # When temporarily working in a sub-region of the grid, this stores the min pixel of that region.
    # Usually we're operating on the whole grid and this is set to the origin (all 1's).
    # Note that this is on top of the `grid` itself potentially being a view; from our POV a grid is a grid.
    region_min::Tuple{Vararg{Int}}

    # The state of every bias which is active on this grid, in order.
    # Sometimes Ops need to refresh their type-stable tuple from this very unstable list.
    bias_states::Vector{Any}
end

"The running algorithm state, holding an RNG, stack of `GridFrame`, and other stuff"
mutable struct AlgoState{MinCompileTimeTickPriority}
    # The last element is the current grid, also available as `algo_state.grid`.
    grid_stack::Vector{GridFrame}
    # The most recent `GridFrame.id` to be handed out.
    last_grid_id::Int

    rng::PRNG
    allocator::AbstractMarkovAllocator

    # A global non-negative integer, available to calculator expressions (e.g. for perlin noise),
    #    chosen at the start of the run by the RNG.
    run_seed::Int
    # Custom data for the whole run (see docs/add_ons.md).
    # It's never reset, even when the grid is reallocated or a scoped Op swaps in a view;
    #   grid-dependent data should check `GridFrame.id`.
    data_store::Dict{Symbol, Any}

    channel::AlgoCommsChannel
    # (the inclusion of Symbol means that the Ints get boxed, however
    #    Julia keeps an array of pre-boxed small Ints so we shouldn't be affected --
    #    see https://github.com/JuliaLang/julia/issues/62598)

    ticking::MarkovTickSettings{MinCompileTimeTickPriority}
end
"Sets up the start of a run, on a grid which the run will own"
function AlgoState(initial_grid::CellGrid, rng::PRNG, allocator::AbstractMarkovAllocator,
                   run_seed::Int, data_store::Dict{Symbol, Any},
                   channel::AlgoCommsChannel, ticking::MarkovTickSettings)
    first_id = 1
    first_frame = GridFrame(initial_grid, true, true, first_id,
                            length(initial_grid), ntuple(i -> 1, ndims(initial_grid)),
                            Any[ ])
    return AlgoState([ first_frame ], first_id,
                     rng, allocator, run_seed, data_store, channel, ticking)
end

# `algo_state.grid` is a shortcut for the current grid.
@inline Base.getproperty(s::AlgoState, name::Symbol) = if name === :grid
    markov_opalgo_grid_frame(s).grid
else
    getfield(s, name)
end
Base.propertynames(::AlgoState) = (:grid, fieldnames(AlgoState)...)

"Gets the current grid along with its related data"
@inline markov_opalgo_grid_frame(s::AlgoState)::GridFrame = getfield(s, :grid_stack)[end]

"
Gets the grid that users should look at.
This is usually the current grid, but views aren't announced to users,
  so within a view it's the grid which that view looks into.
"
markov_opalgo_users_grid(s::AlgoState)::CellGrid =
    s.grid_stack[findlast(frame -> frame.owns_memory, s.grid_stack)].grid


######################
##  Calculator setup

"
The context for evaluating the algorithm's calculations:
  the values of its common calculation inputs, plus what's needed to evaluate a calculation.

This is the context for any calculator functions that need one (see `CalcFunction`),
  like `cell_at()`.
You can wrap your own context object around this by overloading `algo_calc_context()` to retrieve it.
"
struct AlgoCalcContext{N, TGrid<:CellGrid{N}}
    rng::PRNG

    grid::TGrid # The current grid
    size::NTuple{N, Int}
    area::Int
    ndims::Int

    seed::Int
    region_min::NTuple{N, Int}
end
"
Gathers the common calculation inputs for the given grid.

`size` defaults to the grid's resolution, `area` to `GridFrame.area`
  (or to the product of `size`, if that was overridden), `ndims` to the length of `size`,
  and `region_min` to `GridFrame.region_min`.
"
function AlgoCalcContext(algo::MarkovAlgorithm, algo_state::AlgoState, grid::TGrid
                        ;
                        size::Optional{NTuple{N, <:Integer}} = nothing,
                        area::Optional{Int} = nothing,
                        ndims::Optional{Int} = nothing,
                        region_min::Optional{NTuple{N, <:Integer}} = nothing
                       ) where {N, TGrid<:CellGrid{N}}
    final_size::NTuple{N, Int} = isnothing(size) ? Base.size(grid) : convert(NTuple{N, Int}, size)
    final_area::Int = if exists(area)
        area
    elseif isnothing(size)
        markov_opalgo_grid_frame(algo_state).area
    else
        prod(final_size)
    end
    final_ndims::Int = exists(ndims) ? ndims : length(final_size)
    final_region_min::NTuple{N, Int} = if exists(region_min)
        convert(NTuple{N, Int}, region_min)
    else
        markov_opalgo_grid_frame(algo_state).region_min::NTuple{N, Int}
    end
    return AlgoCalcContext{N, TGrid}(algo_state.rng, grid,
                                    final_size, final_area, final_ndims,
                                    algo_state.run_seed, final_region_min)
end

"The calculator inputs (a `NamedTuple`) which an `AlgoCalcContext` provides"
algo_calc_values(c::AlgoCalcContext) = (
    size = c.size,    area = c.area,    ndims = c.ndims,
    seed = c.seed,
    region_min = c.region_min
)

"
Evaluates a calculation (or a precompiled one) with the common MJ algo inputs,
  followed by any custom ones you defined.
"
@inline function algo_calc_evaluate(on_error, p::Union{CalcProgram, CalcPrecompiled},
                                    context
                                    ; inputs...)
    inner_context = algo_calc_context(context)
    return calc_evaluate(
        p, inner_context.rng,
        merge(algo_calc_values(inner_context), values(inputs))
        ;
        on_error = on_error,
        context = context
    )
end
"
Batch-evaluates a calculation (or a precompiled one) with the common MJ algo inputs,
    followed by any custom ones you defined.

The `inputs_each` parameter enumerates input data to evaluate --
  each element must be a named tuple of calculator inputs,
  plus any extra data you want for your `on_result`.

The first lambda processes each new value: `(input::NamedTuple, result::CalcValue) -> nothing`.

Each element's context is `context_each(inputs)`, by default always `context`
  (`inputs` already includes the common MJ inputs).
The common MJ inputs and the RNG always come from `context`,
  so each element's context should wrap the same `AlgoCalcContext`.
"
function algo_calc_evaluate_each(on_result, on_error, inputs_each,
                                 p::Union{CalcProgram, CalcPrecompiled},
                                 context
                                 ; context_each = Returns(context))
    inner_context = algo_calc_context(context)
    return calc_evaluate_each(
        on_result, p, inner_context.rng,
        Iterators.map(inputs_each) do inputs
            return merge(algo_calc_values(inner_context), inputs)
        end
        ;
        on_error, context_each
    )
end

"
Implements calculator function `cell_at(x, y, ...)`:
  the color of the current grid's cell at the given (1-based) coordinates.
Out-of-bounds returns -1 by default,
  or else the extra value you put at the end of the function call (`cell_at(x, y, 'b')`).
"
algo_calc_cell_at(context, args::CalcValue...) = algo_calc_cell_at(algo_calc_context(context), args...)
algo_calc_cell_at(context::AlgoCalcContext{N}, args::CalcValue...) where {N} = algo_calc_cell_at_offset(
    context,
    ntuple(i -> 0, Val(N)),
    args...
)
"Like `algo_calc_cell_at()`, but the given offset is added to the coordinates"
function algo_calc_cell_at_offset(_context, offset::NTuple{N, Int},
                                  args::CalcValue...
                                 )::CalcValue where {N}
    context::AlgoCalcContext{N} = algo_calc_context(_context)
    default::CalcValue = if length(args) == N
        -1
    elseif length(args) == N + 1
        args[N + 1]
    else
        throw(ArgumentError(string(
            "Got ", length(args), " arguments! Expected ",
            N, " coordinate components plus an optional OOB value",
        )))
    end

    if !all(i -> args[i] isa Int, 1:N)
        throw(ArgumentError("Coordinates must be integers"))
    end
    pos = ntuple(i -> (args[i]::Int) + offset[i], Val(N))

    return checkbounds(Bool, context.grid, pos...) ? Int(context.grid[pos...]) : default
end

"
The calculator environment with the algorithm's common definitions.
Individual Ops can extend/override this environment with `CalcEnvironment(ALGO_CALC_ENV; extras...)`.

Normally this environment requires an `AlgoCalcContext` as its context,
  but you can wrap your own context around that by simply defining `algo_calc_context(c::MyContext) = ...`
"
const ALGO_CALC_ENV = CalcEnvironment(
    constants = (
        x=1, y=2, z=3, w=4,
        ncolors=N_CELL_TYPES
    ),
    functions = (
        cell_at = CalcFunction(
            algo_calc_cell_at,
            1, CalcInterpreter.VARIADIC
            ;
            needs_context = true
        ),
    ),
    inputs = (:area, :ndims, :seed),
    arrays = (:size, :region_min),
    chars = CELL_CODE_BY_CHAR
)

"Override for custom calculator context objects, to provide an `AlgoCalcContext` to the built-in calculator functions"
algo_calc_context(c::AlgoCalcContext) = c


#################################
##  Helper functions for Ops

"
Implements our internal coroutine logic,
  potentially pausing the calling thread until the user resumes us.

Also does other bookkeeping like checking for algorithm cancellation.
"
@inline markov_opalgo_tick(s::AlgoState{MinP}, p::Int) where {MinP} = if p < MinP
    #NOTE: it's force-inlined so that this first condition disappears at compile-time
    nothing
elseif s.ticking.cancel_algo
    throw(ErrorCancelAlgo())
elseif p < s.ticking.min_runtime_priority
    nothing
else
    # Other tasks may run on this thread during the handshake (see `with_outside_float_env()`).
    with_outside_float_env() do
        put!(s.channel, p)
        @bp_check(take!(s.channel) === 0, "You should write 0 in response to every tick")
    end
    nothing
end

"
Implements our internal coroutine logic for tagged events,
  usually pausing the calling thread until the user resumes us.

Also does some other bookkeeping like checking for algorithm cancellation.
"
function markov_opalgo_tick(s::AlgoState, tag::Symbol)
    if is_tagged_event_emitted(s.ticking, tag)
        # Other tasks may run on this thread during the handshake (see `with_outside_float_env()`).
        with_outside_float_env() do
            put!(s.channel, tag)
            if tag in CHANGING_GRID_TAGS
                put!(s.channel, markov_opalgo_users_grid(s))
            end
            @bp_check(take!(s.channel) === 0, "You should write 0 in response to every tick")
        end
    end
    if s.ticking.cancel_algo
        throw(ErrorCancelAlgo())
    end
    return nothing
end


"
Reallocates the algorithm grid, lets the current biases react, then issues a tagged event for it.
Returns the new grid, a.k.a. `state.grid`,
  as well as the new bias states (which may have different types!).

The `bias_states` input is only passed for type-stability
  and must match the bias states stored in the current `GridFrame`.
"
function markov_opalgo_new_grid(new_state_setup_fn,
                                algo::MarkovAlgorithm, state::AlgoState,
                                new_size::Union{NTuple{NGrid, Integer}, Vec{NGrid, <:Integer}},
                                biases::NTuple{NBiases, AbstractMarkovBias},
                                bias_states::NTuple{NBiases, Any}
                               )::Tuple{CellGrid{NGrid}, NTuple{NBiases, Any}} where {NGrid, NBiases}
    frame = markov_opalgo_grid_frame(state)
    if !frame.can_reallocate
        error("The current grid can't be reallocated! It's either a view from a scoped Op ",
                "(`@within_box`, `@within_regions`, etc) or a fixed-size temporary grid. ",
                "This is normally caught at parse-time using `markov_op_reallocates_grid()`, ",
                "so there may be a bug with the current Op.")
    end
    @markovjunior_assert(length(frame.bias_states) == NBiases &&
                           all(i -> frame.bias_states[i] === bias_states[i], 1:NBiases),
                         "You must pass all inherited biases to markov_opalgo_new_grid()")

    # Dispatch on the grid and allocator type:
    return ((old_grid, alloc) -> begin
        # On failure, the old grid should remain the current one.
        new_grid::CellGrid{NGrid} = markov_allocator_acquire_array(alloc, Tuple(new_size), UInt8)
        try
            new_state_setup_fn(old_grid, new_grid)
        catch
            markov_allocator_release_array(alloc, new_grid)
            rethrow()
        end

        state.last_grid_id += 1
        frame.grid = new_grid
        frame.id = state.last_grid_id
        frame.area = length(new_grid)
        frame.region_min = ntuple(i -> 1, Val(NGrid))
        try
            # Replace each bias's state as soon as it's ready, so cleanup always sees the live one.
            foreach(1:NBiases) do i
                frame.bias_states[i] = markov_bias_new_grid(biases[i], bias_states[i],
                                                            algo, state, old_grid)
            end

            markov_opalgo_tick(state, TAG_NEW_GRID)
            return (new_grid, markov_opbias_current_states(state))
        finally
            markov_allocator_release_array(alloc, old_grid)
        end
    end)(frame.grid, state.allocator)
end


"
Pushes the given frame onto the grid stack, executes your lambda, then pops it off again.
Returns your lambda's output.

The given biases get their own separate states in the new frame, which are cleaned up at the end.
Your lambda signature must be
  `(biases::NTuple{N, AbstractMarkovBias}, bias_states::NTuple{N, Any}) -> Any`.

This is the internal implementation of
  `markov_opalgo_on_subgrid()` and `markov_opalgo_on_temp_grid()`.
"
function markov_opalgo_with_grid_frame(to_do,
                                       algo::MarkovAlgorithm, algo_state::AlgoState,
                                       frame::GridFrame,
                                       biases::Tuple{Vararg{AbstractMarkovBias}})
    push!(algo_state.grid_stack, frame)

    try
        bias_states = map(b -> markov_bias_initialize(b, algo, algo_state), biases)
        append!(frame.bias_states, bias_states)
        return to_do(biases, bias_states)
    finally
        # Clean up the bias states while they can still see the inner frame.
        # Note that any inner biases have already been cleaned up and removed by now.
        for (bias, bias_state) in zip(biases, frame.bias_states)
            markov_bias_cleanup(bias, bias_state, algo, algo_state)
        end

        pop!(algo_state.grid_stack)
    end
end

"
Pushes a view of the current grid onto the grid stack,
  executes your lambda, then pops it off again.
Manages the biases properly, and ends by returning your lambda's return value.
Your lambda signature must be
  `(inner_biases::NTuple{N, AbstractMarkovBias}, inner_bias_states::NTuple{N, Any}) -> OpChangedGrid`.

You set up the view, tell us its `area` within the larger one,
  and tell us about biases (e.g. whether the inner logic inherits them).

The outer bias states are left alone while your lambda runs,
  then updated all at once with the area's changes (if it reports any).
If the inner logic inherits the biases, they get separate states which only see the view,
  and which are cleaned up afterwards.
Either way, nothing replaces bias states while inside the scope.

You may also provide callbacks to prepare and restore data within the grid slice,
  in a way that the outer biases can't see, e.g. to mask out certain pixels from the scoped run.
Inherited biases are initialized after `prepare_view()` and cleaned up before `restore_view()`.

Within your lambda, Ops are forbidden from resizing the grid.
This is enforced already, but you should implement `markov_op_reallocates_grid()`
  to catch the problem at parse-time.

Note that `restore_view` is called even if the inner Ops throw,
  though the exception is rethrown afterward.

`n_cells` is how many of the view's cells are actually being worked on (see `GridFrame.area`),
  if it's not all of them (e.g. a `@within_regions` region, whose bounding box also holds dummy cells).
`region_min` is where that region's bounding box starts, *within the view* (see `GridFrame.region_min`).
"
function markov_opalgo_on_subgrid(to_do,
                                  algo::MarkovAlgorithm, algo_state::AlgoState,
                                  sub_grid::CellGrid{N}, area::BoxI{N},
                                  inherit_biases::Bool,
                                  outer_biases::Tuple{Vararg{AbstractMarkovBias}},
                                  outer_bias_states::Tuple,
                                  prepare_view = () -> nothing,
                                  restore_view = () -> nothing
                                  ;
                                  n_cells::Int = length(sub_grid),
                                  region_min::NTuple{N, Int} = ntuple(i -> 1, Val(N))
                                 ) where {N}
    @markovjunior_assert(vsize(sub_grid) == size(area),
                         "sub_grid size is ", vsize(sub_grid), " but reported box is ", area)
    n_outer_states = length(markov_opalgo_grid_frame(algo_state).bias_states)
    @markovjunior_assert(n_outer_states == length(outer_biases),
                         "Current grid has ", n_outer_states, " bias states, ",
                           "but there are ", length(outer_biases), " outer biases")
    alloc = algo_state.allocator

    # Set up the view's frame, which has its own list of bias states.
    algo_state.last_grid_id += 1
    inner_frame = GridFrame(sub_grid, false, false, algo_state.last_grid_id,
                            n_cells, region_min,
                            markov_allocator_acquire_array(alloc, (), Any))

    # Remember the scope's original pixels, so the outer biases can be updated afterwards.
    previous_pixels = if isempty(outer_biases)
        nothing
    else
        a::Array{UInt8, N} = markov_allocator_acquire_array(alloc, size(sub_grid), UInt8)
        copyto!(a, sub_grid)
        a
    end

    try
        result::OpChangedGrid = try
            prepare_view()
            markov_opalgo_with_grid_frame(to_do, algo, algo_state, inner_frame,
                                          inherit_biases ? outer_biases : ())
        finally
            restore_view()
        end

        if exists(previous_pixels) && (result === true)
            markov_opbias_update_all!(outer_biases, outer_bias_states,
                                      algo, algo_state,
                                      area, previous_pixels)
        end
        return result
    finally
        markov_allocator_release_array(alloc, inner_frame.bias_states)
        exists(previous_pixels) && markov_allocator_release_array(alloc, previous_pixels)
    end
end

"
Pushes a new temporary grid onto the stack, executes your lambda, then pops it off again.
Returns your lambda's output.

Note that this isn't the same as reallocating the current grid
  (see `markov_op_reallocates_grid()` and `markov_opalgo_new_grid()`);
  this temporarily switches focus to an unrelated grid.

The order of operations is:

1. `setup_temp_grid(original_grid, temp_grid)` fills in every pixel of the temporary grid.
  This is separate from your main lambda so that biases and users never see uninitialized pixels.
2. The new grid becomes the algorithm's current one, inherited biases are initialized on it,
  and `TAG_PUSH_GRID` is emitted.
3. `to_do(inner_biases::NTuple{N, AbstractMarkovBias}, inner_bias_states::NTuple{N, Any})`
  does whatever it wants while the temporary grid is active.
  If `inherit_biases` is true, then it gets the outer biases with fresh states that only see the temporary grid.
  Otherwise it starts with no biases.
4. `TAG_POP_GRID` is emitted, the previous grid becomes the current one again, and the temporary grid is released.
5. This function exits; assuming the original grid has been changed by you, remember to update biases!

If `can_reallocate` is true then Ops within your lambda may reallocate the temporary grid.
In that case watch out for `algo_state.grid` and the bias states being replaced
  (see `markov_opbias_current_states()`).
The easiest way to handle biases through grid resizing is to run your inner Ops as a `MarkovOpSequence`.
"
function markov_opalgo_on_temp_grid(to_do,
                                    algo::MarkovAlgorithm, algo_state::AlgoState,
                                    temp_size::Union{NTuple{NTemp, Integer}, Vec{NTemp, <:Integer}},
                                    can_reallocate::Bool,
                                    inherit_biases::Bool,
                                    outer_biases::Tuple{Vararg{AbstractMarkovBias}},
                                    setup_temp_grid
                                   ) where {NTemp}
    initial_temp_grid::CellGrid{NTemp} = markov_allocator_acquire_array(algo_state.allocator, Tuple(temp_size), UInt8)
    algo_state.last_grid_id += 1
    temp_frame = GridFrame(initial_temp_grid, true, can_reallocate, algo_state.last_grid_id,
                           length(initial_temp_grid), ntuple(i -> 1, Val(NTemp)),
                           markov_allocator_acquire_array(algo_state.allocator, (), Any))
    try
        setup_temp_grid(algo_state.grid, initial_temp_grid)

        try
            return markov_opalgo_with_grid_frame(algo, algo_state, temp_frame,
                                                 inherit_biases ? outer_biases : ()
                                                ) do inner_biases, inner_bias_states
                markov_opalgo_tick(algo_state, TAG_PUSH_GRID)
                return to_do(inner_biases, inner_bias_states)
            end
        finally
            # Even if the algorithm is being canceled,
            #   users must stop looking at the temporary grid before it's released.
            markov_opalgo_tick(algo_state, TAG_POP_GRID)
        end
    finally
        # Note that inner Ops may have replaced the initial grid.
        markov_allocator_release_array(algo_state.allocator, temp_frame.bias_states)
        markov_allocator_release_array(algo_state.allocator, temp_frame.grid)
    end
end

######################


#######################
##  Public interface

"
Runs the algorithm as a coroutine on a separate task,
   returning the Channel you use to communicate with it.
`seeds` should be a `Real` number or small enumeration of `Real` numbers.

You can use high-level tick helpers with `markov_algo_next()` and `markov_algo_complete()`,
  or follow the below low-level protocol:

1. `put!(channel, zero(Int))` to advance the algorithm
2. `take!(channel)` to get the next event
3. Event is either an integer for the Priority of the tick that just happened, or a `Symbol` tagged event.
    * If the event is `TAG_PUSH_GRID` (always the first event), `TAG_NEW_GRID`, or `TAG_POP_GRID`,
read the next grid being worked on with `take!(channel)::CellGrid`.
In the case of `TAG_POP_GRID`, this is the grid that was previously active when `TAG_PUSH_GRID` happened.
    * If the event is `TAG_ALGO_COMPLETED` or `TAG_ALGO_CANCELED`,
save the most recent grid data somewhere and then write `zero(Int)` to clean up the algorithm.
4. Go back to 1 to dispatch the next 'tick'.
5. Cancel the algorithm anytime with `close(channel)`, or by setting `ticking.cancel_algo = true`.
"
function markov_algo_run(algo::MarkovAlgorithm,
                         initial::Union{CellGrid, Tuple{Vararg{Integer}}, VecT{<:Integer}},
                         ticking::MarkovTickSettings = MarkovTickSettings()
                         ;
                         seeds = rand(UInt32),
                         allocator::AbstractMarkovAllocator = MarkovAllocatorHeapReused()
                        )::AlgoCommsChannel
    initial_size::Tuple{Vararg{Int}} = if initial isa CellGrid
        size(initial)
    elseif initial isa Vec
        convert.(Ref(Int), initial.data)
    elseif initial isa Tuple
        convert.(Ref(Int), initial)
    else
        error("Unhandled: ", typeof(initial))
    end

    if exists(algo.fixed_dimension) && (length(initial_size) != algo.fixed_dimension)
        error("Can't start a ", length(initial_size), "D MarkovJunior run with a ",
              algo.fixed_dimension, "D algorithm")
    end
    if length(initial_size) < algo.min_dimension
        error("Can't start a ", length(initial_size), "D MarkovJunior run with a ",
              algo.min_dimension, "+D algorithm")
    end

    rng::PRNG = (seeds isa Real) ? PRNG(seeds) : PRNG(seeds...)
    data_store = Dict{Symbol, Any}()
    return AlgoCommsChannel(0) do ch
        # Run in the standard floating-point environment, even if other tasks on this thread change theirs.
        with_standard_float_env() do
            initial_grid = markov_allocator_acquire_array(allocator, initial_size, UInt8)
            if initial isa CellGrid
                copyto!(initial_grid, initial)
            else
                fill!(initial_grid, algo.initial_fill)
            end
            algo_state = AlgoState(initial_grid, rng, allocator,
                                   rand(rng, 0:typemax(Int)), data_store,
                                   ch, ticking)

            try
                @logic_logln "Starting algorithm of size " size(algo_state.grid)
                with_outside_float_env(() -> @bp_check(take!(ch) === 0))
                markov_opalgo_tick(algo_state, TAG_PUSH_GRID)
                markov_opalgo_tick(algo_state, TAG_ALGO_STARTING)

                @logic_tab_in()
                for op in algo.sequence
                    @logic_logln "Starting a top-level op..."
                    @logic_tab_in()
                    markov_algo_run(op, algo, algo_state, (), ())
                    @logic_tab_out()
                end
                @logic_logln "Finishing algorithm of size " size(algo_state.grid)
                @logic_tab_out()
                markov_opalgo_tick(algo_state, TAG_ALGO_COMPLETED)
            catch e
                if isa(e, ErrorCancelAlgo) || isa(e, InvalidStateException)
                    @logic_logln "User canceled algorithm!"
                    # If canceled cleanly (without closing the channel),
                    #   issue a 'Canceled' tagged event through the channel.
                    (e isa ErrorCancelAlgo) && isopen(ch) && markov_opalgo_tick(algo_state, TAG_ALGO_CANCELED)
                else
                    rethrow()
                end
            finally
                markov_allocator_release_array(algo_state.allocator, algo_state.grid)
            end
        end
    end
end

"
Runs one 'step' of the algorithm, and returns what that step was:

* The priority of the tick that just completed
* The tagged event that just happened
* The new grid that just appeared, paired with the event that caused it
  (`TAG_PUSH_GRID`, `TAG_NEW_GRID`, `TAG_POP_GRID`).
  The very first step is always the initial grid with `TAG_PUSH_GRID`.

If the output is `TAG_ALGO_COMPLETED` or `TAG_ALGO_CANCELED`,
  you should call `markov_algo_cleanup()` to close out the algorithm run.
"
function markov_algo_next(channel::AlgoCommsChannel)::Union{Int, Symbol, Tuple{CellGrid, Symbol}}
    put!(channel, zero(Int))
    msg = take!(channel)
    if msg isa Int
        return msg
    elseif msg in CHANGING_GRID_TAGS
        return (take!(channel)::CellGrid, msg)
    elseif msg isa Symbol
        return msg
    else
        error("Unhandled: ", typeof(msg), "(", msg, ")")
    end
end
function markov_algo_cleanup(channel::AlgoCommsChannel)
    if isopen(channel)
        put!(channel, 0)
        close(channel)
    end
    return nothing
end

"
Executes the rest of the given algorithm (using its comms channel, returned from `markov_algo_run()`).
Runs your lambda on the final `CellGrid` representing the state after the algorithm is done,
  keeping in mind that this grid is deallocated as soon as your lambda exits.
Returns the output of your lambda.

Optionally uses another lambda for processing each tick and tagged event,
   of the form `(tick::Union{Int, Symbol}, current_grid::CellGrid) -> nothing`.

If you've already partially run this algorithm, you should supply the most recent grid it gave you,
   or else the grid passed to your lambdas will be `Nothing` until the next time it changes.

If you for some reason cancel the algorithm yourself while this function is executing,
   it will invoke your lambda with `nothing` for the grid instance.
"
function markov_algo_complete(process_final_state,
                              ch::AlgoCommsChannel,
                              current_grid::Optional{CellGrid} = nothing,
                              process_ticks = ((::Union{Int, Symbol}, ::CellGrid) -> nothing)
                             )
    try
        while true
            put!(ch, zero(Int))
            next_msg = take!(ch)

            if next_msg isa Int
                process_ticks(next_msg, current_grid)
            elseif next_msg isa Symbol
                if next_msg in CHANGING_GRID_TAGS
                    current_grid = take!(ch)
                elseif next_msg in (TAG_ALGO_COMPLETED, TAG_ALGO_CANCELED)
                    result = process_final_state(current_grid)
                    put!(ch, zero(Int))
                    return result
                else
                    process_ticks(next_msg, current_grid)
                end
            else
                error("Unhandled: ", typeof(next_msg))
            end
        end
    catch e
        # If the user canceled the algo, catch and process that.
        # The grid is already potentially deallocated, so pass `nothing` in place of it.
        if isa(e, InvalidStateException)
            return process_final_state(nothing)
        else
            rethrow()
        end
    end

    return nothing
end
