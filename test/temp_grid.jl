# Tests for running Ops in a temporary grid (`markov_opalgo_on_temp_grid()`),
#   and the events which tell users about it.
# Uses `CountingBias` from scale.jl, so it must be included after that file.

"
A custom Op `@test_temp_grid [can_reallocate] [inherit_biases] (size...) begin ... end`,
  which runs its inner Ops in a new black grid of the given size.
Afterwards, any non-black pixels are copied to the same place in the original grid.
"
struct TestTempGridOp <: MJ.AbstractMarkovOp
    temp_size::Tuple{Vararg{Int}}
    can_reallocate::Bool
    inherit_biases::Bool
    body::MJ.MarkovOpSequence
end
MJ.markov_op_reallocates_grid(::TestTempGridOp) = false
function MJ.parse_markovjunior_op(::Val{Symbol("@test_temp_grid")}, inputs::MJ.MacroParserInputs,
                                  loc, expr_args, expr_line)
    flags = expr_args[1:end-2]
    inherit_biases = (:inherit_biases in flags)
    (size_expr, ops_expr) = expr_args[end-1:end]
    temp_size = Tuple(convert(Vector{Int}, size_expr.args))
    return MJ.with_parser_inner_grid(inputs, loc, inherit_biases, length(temp_size)) do
        # Note that illegal reallocations aren't caught here, so that we can test the runtime check.
        TestTempGridOp(
            temp_size, (:can_reallocate in flags), inherit_biases,
            MJ.MarkovOpSequence(MJ.parse_markovjunior_sequence_main_block(ops_expr, loc, inputs), nothing, ())
        )
    end
end
function MJ.markov_algo_run(op::TestTempGridOp, algo, algo_state,
                            inherited_biases, inherited_bias_states)
    original_grid = algo_state.grid
    previous_pixels = copy(original_grid)

    changed_grid::Bool = MJ.markov_opalgo_on_temp_grid(
        algo, algo_state, op.temp_size,
        op.can_reallocate, op.inherit_biases, inherited_biases,
        (_, temp_grid) -> fill!(temp_grid, zero(UInt8))
    ) do inner_biases, inner_bias_states
        MJ.markov_algo_run(op.body, algo, algo_state, inner_biases, inner_bias_states)

        # Apply the temp grid, which may have been reallocated.
        temp_grid = algo_state.grid
        for pixel in CartesianIndices(original_grid)
            temp_pixel = ntuple(i -> (i <= ndims(original_grid)) ? pixel[i] : 1, ndims(temp_grid))
            if checkbounds(Bool, temp_grid, temp_pixel...) && !iszero(temp_grid[temp_pixel...])
                original_grid[pixel] = temp_grid[temp_pixel...]
            end
        end
        return original_grid != previous_pixels
    end

    # The outer biases can only be updated once the original grid is current again.
    if changed_grid
        MJ.markov_opbias_update_all!(
            inherited_biases, inherited_bias_states, algo, algo_state,
            BoxI{ndims(original_grid)}(min=one(MJ.CellIdx{ndims(original_grid)}), size=MJ.vsize(original_grid)),
            previous_pixels
        )
    end
    return changed_grid
end

"An allocator which checks that every array is released exactly once, and garbles grids on release"
struct CheckedAllocator <: MJ.AbstractMarkovAllocator
    live_arrays::IdDict{Any, Nothing}
    CheckedAllocator() = new(IdDict{Any, Nothing}())
end
function MJ.markov_allocator_acquire_array(a::CheckedAllocator, size::NTuple{N, Integer}, ::Type{T}) where {N, T}
    array = MJ.markov_allocator_acquire_array(MJ.MarkovAllocatorHeap(), size, T)
    a.live_arrays[array] = nothing
    return array
end
function MJ.markov_allocator_release_array(a::CheckedAllocator, array::AbstractArray)
    @bp_check(haskey(a.live_arrays, array), "Released an array that isn't live: ", typeof(array), size(array))
    delete!(a.live_arrays, array)
    (eltype(array) == UInt8) && fill!(array, MJ.CELL_CODE_INVALID)
    return nothing
end

(() -> begin

c(ch::Char) = MJ.CELL_CODE_BY_CHAR[ch]

"
Runs the given algorithm through the low-level protocol, checking that no memory or bias states are leaked.
Returns the final grid, plus the list of tagged events
  (paired with the size of the user's grid at that time, and whether it's the initial grid).

Optionally cancels the algorithm at the Nth event.
"
function run_events(mj::MarkovAlgorithm, size_or_grid
                    ;
                    cancel_at_event::Int = -1,
                    skip_tagged_events = MJ.SkipTaggedEvents.none_skippable,
                    on_event = (tag, grid) -> nothing)
    allocator = CheckedAllocator()
    ticking = MarkovTickSettings(; skip_tagged_events)
    ch = markov_algo_run(mj, size_or_grid, ticking; seeds=0xaabbcc, allocator=allocator)
    events = Tuple{Symbol, Tuple, Bool}[ ]
    (initial_grid, current_grid) = (nothing, nothing)
    while true
        put!(ch, 0)
        msg = take!(ch)
        if msg isa Symbol
            if msg in (MJ.TAG_NEW_GRID, MJ.TAG_PUSH_GRID, MJ.TAG_POP_GRID)
                current_grid = take!(ch)
                if isnothing(initial_grid)
                    initial_grid = current_grid
                end
            end
            # The user's grid should never be one that was already released.
            @bp_check(haskey(allocator.live_arrays, current_grid), msg)

            push!(events, (msg, size(current_grid), current_grid === initial_grid))
            on_event(msg, current_grid)
            if length(events) == cancel_at_event
                ticking.cancel_algo = true
            end
            if msg in (MJ.TAG_ALGO_COMPLETED, MJ.TAG_ALGO_CANCELED)
                break
            end
        end
    end

    final_grid = copy(current_grid)
    put!(ch, 0)
    while isopen(ch) # Let the algorithm's task finish its cleanup
        yield()
    end
    @bp_check(isempty(allocator.live_arrays), length(allocator.live_arrays), " arrays were leaked")
    @bp_check(isempty(COUNTING_BIAS_LIVE_STATES), COUNTING_BIAS_LIVE_STATES)
    return (final_grid, events)
end
START_EVENTS = [
    (MJ.TAG_PUSH_GRID, (4, 4), true),
    (MJ.TAG_ALGO_STARTING, (4, 4), true)
]


# Users are told about the temporary grid, and get the original one back afterwards.
simple_mj = @markovjunior begin
    @test_temp_grid can_reallocate (3, 2) begin
        @fill 'R'
        @event InTempGrid
        @upscale (2, 1)
    end
    @event Done
end
simple_events = [
    START_EVENTS...,
    (MJ.TAG_PUSH_GRID, (3, 2), false),
    (:InTempGrid, (3, 2), false),
    (MJ.TAG_NEW_GRID, (6, 2), false),
    (MJ.TAG_POP_GRID, (4, 4), true),
    (:Done, (4, 4), true),
    (MJ.TAG_ALGO_COMPLETED, (4, 4), true)
]
simple_result = [ (y <= 2) ? c('R') : c('b')   for x in 1:4, y in 1:4 ]
let (grid, events) = run_events(simple_mj, (4, 4))
    @bp_check(events == simple_events, events)
    @bp_check(grid == simple_result, grid)
end
# These events can't be skipped, or else users would lose track of the grid.
let (grid, events) = run_events(simple_mj, (4, 4); skip_tagged_events = MJ.SkipTaggedEvents.all_skippable)
    expected = filter(e -> !in(e[1], (MJ.TAG_ALGO_STARTING, :InTempGrid, :Done)), simple_events)
    @bp_check(events == expected, events)
    @bp_check(grid == simple_result, grid)
end
# The high-level helpers track the current grid too.
@bp_check(markov_algo_complete(copy, markov_algo_run(simple_mj, (4, 4))) == simple_result)
let ch = markov_algo_run(simple_mj, (4, 4)),
    grid_changes = [ ]
  #begin
    while true
        result = markov_algo_next(ch)
        if result isa Tuple{MJ.CellGrid, Symbol}
            (grid, event) = result
            push!(grid_changes, (event, size(grid)))
        elseif result == MJ.TAG_ALGO_COMPLETED
            break
        end
    end
    markov_algo_cleanup(ch)
    @bp_check(grid_changes == [
        (MJ.TAG_PUSH_GRID, (4, 4)),
        (MJ.TAG_PUSH_GRID, (3, 2)),
        (MJ.TAG_NEW_GRID, (6, 2)),
        (MJ.TAG_POP_GRID, (4, 4))
    ], grid_changes)
end

# Temporary grids work inside views, other temporary grids, and views of temporary grids.
# Views aren't announced, so users always see the whole grid that the view looks into.
let (grid, events) = run_events(@markovjunior(begin
        @within_box pixel(min=2, size=2) begin
            @event InView
            @test_temp_grid (2, 2, 3) begin
                @within_box pixel(min=1, size=1) begin
                    @test_temp_grid can_reallocate (5, ) begin
                        @upscale (2)
                        @fill 'G'
                    end
                    @event InInnerView
                end
            end
            @event BackInView
        end
    end), (4, 4))
  #begin
    @bp_check(events == [
        START_EVENTS...,
        (:InView, (4, 4), true),
        (MJ.TAG_PUSH_GRID, (2, 2, 3), false),
        (MJ.TAG_PUSH_GRID, (5, ), false),
        (MJ.TAG_NEW_GRID, (10, ), false),
        (MJ.TAG_POP_GRID, (2, 2, 3), false),
        (:InInnerView, (2, 2, 3), false),
        (MJ.TAG_POP_GRID, (4, 4), true),
        (:BackInView, (4, 4), true),
        (MJ.TAG_ALGO_COMPLETED, (4, 4), true)
    ], events)
    @bp_check(findall(!iszero, grid) == [ CartesianIndex(2, 2) ], grid)
    @bp_check(grid[2, 2] == c('G'), grid)
end

# Users can edit a temporary grid during mutable events.
let (grid, _) = run_events(@markovjunior(begin
        @test_temp_grid (4, 4) begin
            @event !Edit
            @rewrite R => G
        end
    end), (4, 4); on_event = (tag, grid) -> (tag == Symbol("!Edit")) && (grid[3, 1] = c('R')))
  #begin
    @bp_check(findall(!iszero, grid) == [ CartesianIndex(3, 1) ], grid)
    @bp_check(grid[3, 1] == c('G'), grid)
end

# Inherited biases get separate states for the temporary grid, which can survive it being reallocated.
for inherit in (false, true)
    COUNTING_BIAS_N_INITIALIZED[] = 0
    (grid, _) = run_events(markov_algo_parse("@markovjunior begin
        @sequence begin
            @test_temp_grid can_reallocate $(inherit ? "inherit_biases" : "") (2, 2) begin
                @rewrite 1 b => R
                @upscale (2...)
                @rewrite 1 b => G
            end
            @rewrite 1 b => M
        end counting()
    end"), (4, 4))
    @bp_check(count(==(c('R')), grid) == 4, grid)
    @bp_check(count(==(c('G')), grid) == 1, grid)
    @bp_check(count(==(c('M')), grid) == 1, grid)
    @bp_check(COUNTING_BIAS_N_INITIALIZED[] == (inherit ? 3 : 1), inherit, ": ", COUNTING_BIAS_N_INITIALIZED[])
end

# An Op's result is about the original grid, not the temporary one.
# Otherwise this would repeat forever.
let (grid, events) = run_events(@markovjunior(begin
        @sequence repeat begin
            @test_temp_grid (4, 4) begin
                @fill 'R' pixel(min=1, size=2)
            end
        end
    end), (4, 4))
  #begin
    @bp_check(count(==(c('R')), grid) == 4, grid)
    @bp_check(count(e -> e[1] == MJ.TAG_PUSH_GRID, events) == 3, events) # The initial grid, then twice for the Op
end

# The outer biases are updated with the original grid's changes, not the temporary one's.
# If the field didn't notice the new red pixel, there'd be nowhere to put the green one.
let (grid, _) = run_events(@markovjunior(begin
        @sequence begin
            @test_temp_grid (6, 6) begin
                @fill 'R' pixel(min=4, size=1)
            end
            @rewrite 1 b => G
        end field(R, live)
    end), (4, 4))
  #begin
    @bp_check(grid[4, 4] == c('R'), grid)
    @bp_check((grid[3, 4] == c('G')) || (grid[4, 3] == c('G')), grid)
end

# Ops can't reallocate the temporary grid if it wasn't allowed.
let failed = try
        run_events(@markovjunior(begin
            @test_temp_grid (2, 2) begin
                @upscale (2...)
            end
        end), (4, 4))
        false
    catch e
        true
    end
  #begin
    @bp_check(failed)
end

# Canceling at any point gives the original grid back to users, and cleans up everything.
# The original is unmodified, unless the cancellation was after the temporary grid was applied.
let mj = @markovjunior(begin
        @sequence begin
            @test_temp_grid can_reallocate inherit_biases (3, 3) begin
                @upscale (2...)
                @sequence begin
                    @test_temp_grid inherit_biases (2, 2) begin
                        @fill 'R'
                    end
                    @event Inside
                end counting()
            end
        end counting()
    end)
  #begin
    (_, all_events) = run_events(mj, (4, 4))
    @bp_check(length(all_events) == 9, all_events)
    for i in 1:(length(all_events) - 1)
        (grid, events) = run_events(mj, (4, 4); cancel_at_event = i)
        @bp_check(events[1:i] == all_events[1:i], i, ": ", events)
        @bp_check(events[end] == (MJ.TAG_ALGO_CANCELED, (4, 4), true), i, ": ", events)
        @bp_check(count(e -> e[1] == MJ.TAG_PUSH_GRID, events) == 1 +
                    count(e -> e[1] == MJ.TAG_POP_GRID, events),
                  i, ": ", events)
        temp_grid_was_applied = (i == length(all_events) - 1)
        @bp_check(all(iszero, grid) == !temp_grid_was_applied, i, ": ", grid)
    end
end

# The built-in tags are reserved.
for tag in (MJ.TAG_PUSH_GRID, MJ.TAG_POP_GRID)
    failed = try
        markov_algo_parse("@markovjunior begin\n @event $tag\nend")
        false
    catch e
        true
    end
    @bp_check(failed, tag)
end

end)()
