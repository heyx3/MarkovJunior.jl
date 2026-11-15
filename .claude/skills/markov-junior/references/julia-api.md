# Julia API

For embedding MarkovJunior in Julia code: parsing, running and driving an algorithm, and the core data types.
To write the algorithms themselves, see SKILL.md.

```julia
algo = @markovjunior [dims] [clear_value] begin ... end   # -> MarkovAlgorithm
algo = markov_algo_parse(source)                          # same, from a String or Expr
str  = markov_algo_to_string(algo)                        # == dsl_format(algo); cosmetics are lost

ch::AlgoCommsChannel = markov_algo_run(
    algo,
    initial,                          # a CellGrid to seed from, or a size as a Tuple/Vec of Integers
    ticking::MarkovTickSettings = MarkovTickSettings()
    ;
    seeds = rand(UInt32),             # a Real, or a small collection of Reals
    allocator = MarkovAllocatorHeapReused()
)
```

Exported: `@markovjunior`, `markov_algo_parse`, `MarkovAlgorithm`, `MarkovTickSettings`,
`markov_algo_run`, `markov_algo_next`, `markov_algo_complete`, `markov_algo_cleanup`,
`markov_algo_to_string`, plus `markovjunior_run_gui` and `markovjunior_run_ipc`.
Everything else (`dsl_format`, the `TAG_*` constants, `AlgoState`, `CellGrid`, ...) is
module-qualified: `MarkovJunior.X`.

An algorithm **runs as a coroutine on its own Task**; you drive it through the `Channel`.

> `markov_algo_run` is **overloaded for two unrelated jobs**: this coroutine launcher, and the
> per-Op execution hook that custom Ops implement (`markov_algo_run(op, algo, algo_state, ...)`,
> see extending.md). Different signatures, no relation.

## Driving the channel

Run it out in one go. The lambda's grid is deallocated the moment it returns, so copy anything
you want to keep. This helper cleans up after itself:

```julia
result = markov_algo_complete(ch, current_grid #= optional =#) do final_grid
    copy(final_grid)
end
# Optional 4th arg observes every tick: (tick::Union{Int,Symbol}, grid::CellGrid) -> nothing
```

Or step it. `markov_algo_next` returns the `Int` priority of the tick, the `Symbol` of a tagged
event, or, transparently on `TAG_NEW_GRID`, the new `CellGrid` itself:

```julia
current_grid = nothing
while true
    result = markov_algo_next(ch)
    if result isa MarkovJunior.CellGrid          # new/reallocated grid; also the very first result
        current_grid = result
    elseif result == MarkovJunior.TAG_ALGO_STARTING
        # about to run the first Op
    elseif result isa Int                        # a tick, at that priority
    # ---- the completion tags MUST be tested before the generic `isa Symbol` ----
    elseif result in (MarkovJunior.TAG_ALGO_COMPLETED, MarkovJunior.TAG_ALGO_CANCELED)
        do_something_with(current_grid)          # last chance; it's about to be freed
        markov_algo_cleanup(ch)
        break
    elseif result isa Symbol                     # a user `@event` tag
        process_user_event(result, current_grid)
    else
        @assert(false, result)
    end
end
```

> **Dispatch-order trap:** `TAG_ALGO_COMPLETED` and `TAG_ALGO_CANCELED` *are* `Symbol`s. Put a bare
> `elseif result isa Symbol` above them and it swallows both: the loop never breaks, never cleans
> up, and hands the completion tag to your user-event handler.

After `markov_algo_next` yields a completion/cancel tag you **must** call `markov_algo_cleanup(ch)`
to close out the run (it does the final `put!` and closes the channel; it's a no-op on an already
closed channel). `markov_algo_complete` does this for you.

Low-level protocol, if you'd rather not use those helpers:

1. `put!(ch, zero(Int))` to advance.
2. `take!(ch)` for the next event.
3. An `Int` is the priority of the tick that just happened; a `Symbol` is a tagged event.
   * On `TAG_NEW_GRID`, follow up with `take!(ch)::CellGrid` for the new grid.
   * On `TAG_ALGO_COMPLETED` / `TAG_ALGO_CANCELED`, save the grid you still hold, then
     `put!(ch, zero(Int))` to let it clean up (`markov_algo_cleanup` does this and closes the channel).
4. Loop.

Cancel with `close(ch)`, or more cleanly (no `catch` blocks) via `ticking.cancel_algo = true`.

## `MarkovTickSettings`

Mutable, and **safe to edit mid-run**. Constructor:
`MarkovTickSettings(min_tick_priority = STANDARD_MIN_COMPILE_TIME_TICK_PRIORITY; skip_tagged_events = SkipTaggedEvents.none_skippable)`.
The constructor argument also becomes a type parameter, which compiles out ticks below it;
`min_runtime_priority` then filters more at runtime.

| Field | Meaning |
|---|---|
| `min_runtime_priority::Int` | ticks below this are skipped at runtime |
| `skip_tagged_events::E_SkipTaggedEvents` | `none_skippable` (all fire), `immutable_skippable` (only `!` events fire), or `all_skippable` (none fire); new-grid and completed/canceled tags always fire. `is_tagged_event_emitted(ticking, tag)` checks it |
| `cancel_algo::Bool` | set true to unwind the algorithm cleanly |
| `animated::Vector{Bool}` | stack; non-empty-and-`true` disables event-reordering optimizations. Read it with `is_animated(ticking)`, don't poke the vector |

To fast-forward to the end: `skip_tagged_events = SkipTaggedEvents.all_skippable` and a huge `min_runtime_priority`.

## Tagged events

Built-ins (all `MarkovJunior.`-qualified), which a `@event` tag will never collide with:

| Constant | Symbol | When |
|---|---|---|
| `TAG_ALGO_STARTING` | `:ALGORITHM_STARTING` | about to start; your chance to gate the first tick |
| `TAG_NEW_GRID` | `:ALGORITHM_REPLACED_GRID` | an Op resized/reallocated the grid; **always followed by the grid itself**. Also fires for the initial grid, just before `TAG_ALGO_STARTING` |
| `TAG_ALGO_COMPLETED` | `:ALGORITHM_COMPLETED` | finished; grid is about to be deallocated |
| `TAG_ALGO_CANCELED` | `:ALGORITHM_CANCELED` | canceled; grid is about to be deallocated |

Also `BUILTIN_TAGS` and `IMPORTANT_BUILTIN_TAGS` (the latter is the three that are never skipped).
`@event !Name` tags keep their `!`; `is_mutable_event_tag(tag)` checks it.

## Cell types (`src/cells.jl`)

`CELL_CODE_INVALID` is `0xff` ("null"/unset); `CELL_CHAR_INVALID` is `'_'` (wildcard/unchanged).
Lookups: `CELL_CODE_BY_CHAR::Dict{Char, UInt8}`, `CELL_CODE_BY_SYMBOL` (faster for pragmas).
The 16-type cap exists so a set of cell types fits in a `UInt16` bitmask: `CellTypeSet`.
It builds from chars, a `String`, a `Symbol`, or `UInt8` codes, and is safe to delete from
while iterating (iteration state is just the last code, and the set is immutable anyway).

## Core types

| Alias / type | Definition |
|---|---|
| `CellGrid{N}` | `AbstractArray{UInt8, N}` |
| `CellGridConcrete{N}` | `Array{UInt8, N}` |
| `CellIdx{N}` | `Vec{N, Int32}` (**B+ `Vec` is `{N, T}`, dimension first**) |
| `GridDir` | `axis::Int32` (1-based) + `sign::Int32` (+-1) |
| `CellLine{N}` | `start_cell` + `movement::GridDir` + `length`: an oriented strip |
| `CellRegion{N}` | wrapper around `BoxI{N}`; the multidimensional sibling of `CellLine` |
| `CellList{N}` | explicit list of cells (any shape) |
| `CellMask{N}` | `mask::AbstractArray{Bool,N}` + `offset`: `mask[i]` is grid cell `i + offset` |
| `CellArea{N}` | `Union` of the four above; what `markov_bias_calculate` receives |

`for_each_cell(f, area, breakable=false)` walks any `CellArea`, calling `f(local_idx, cell_idx)` where
`local_idx` is a 1-based `Int32` for a `CellLine`/`CellList` and a `Vec` for a `CellRegion`/`CellMask`. Pass `true` to let
your lambda return `true` and break early (the call then returns whether it broke).
`first_cell(area)` gets the first cell `for_each_cell` would visit.

## Reading algorithm data

* `algo.pragmas_map[:Name] -> Vector{args}`, `algo.pragmas_chronological -> [:Name => occurrence_index, ...]`.
* `algo.add_ons::Dict{Symbol, Any}` (per parsed instance) and `algo_state.data_store` (per run); see extending.md.
