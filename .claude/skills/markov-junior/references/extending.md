# Extending MarkovJunior.jl

Conventions and extension points for **modifying `src/`** or adding custom Ops, Biases and Priorities.
For embedding the library, see julia-api.md.
How each built-in Op works is in the docstrings and comments of its source file, which are the authority;
this file only covers what no single file tells you.

## Where things live

| Subsystem | Start reading at |
|---|---|
| DSL parser, `@calc` definitions, `dsl_format` | `src/dsl.jl` |
| `AlgoState`, `markov_algo_*`, scoping helpers (`markov_opalgo_*`) | `src/algo.jl` |
| Op / Bias interfaces, `markov_opbias_*` helpers | `src/algo_interfaces.jl` |
| One Op each | `src/op_<name>.jl` (`@grammar` is the sub-module `OpGrammar`) |
| Biases | `src/bias_field.jl`, `src/bias_temperature.jl` |
| Calculator language (thresholds, boxes, grammar sizes, `@calc`) | `src/CalcInterpreter.jl`; its users are `thresholds.jl`, `boxes.jl`, `op_grammar.jl` |
| Cell types, areas | `src/cells.jl` |
| GUI tool, IPC server, C++ client | `src/tool_*.jl`, `src/ipc_interface.jl`, `src_cpp/` |

## Scoped Ops and run state

Contracts shared by `@within_box`, `@within_regions` and `@grammar`'s Op leaves, plus anything you write that runs Ops on part of the grid:

* They call `markov_opalgo_on_subgrid` (algo.jl), which swaps `algo_state.grid` for a view and runs the inner Ops on it.
  Everything size-relative inside (thresholds, `uv` boxes) is therefore relative to the view.
* **Biases:** outer bias states are updated with the view's changes but never replaced, so `grid_generation` doesn't
  change inside a scope. With `inherit_biases` the inner Ops get separate states, initialized on entry and cleaned up on exit.
* **No reallocation inside a scope:** rejected at parse time via `markov_op_reallocates_grid`, and at run time via
  `algo_state.scope_depth` (just the nesting depth).
* **Identifying a view:** `grid_view_id` is 0 for the whole grid, gets a fresh run-wide ID on entering each scope's view,
  and is restored on exit. `data_store` is never reset (not on reallocation, not on scope entry), so grid-dependent data
  must be keyed by `(grid_generation, grid_view_id)`.
* **`area`:** thresholds' `area` is `AlgoState.grid_area` (`size_prod()` normally), set via
  `markov_opalgo_on_subgrid(...; n_cells)`. Pass `n_cells` if your view contains cells that aren't really "yours".

**Calculator environments:** build one with `CalcEnvironment(ALGO_CALC_ENV; ...)`, and compile with `parse_markovjunior_calc()` so the
visible `@calc` definitions get inlined. An Op parsing its own nested block must do so within `with_calc_inner_stack()`
(the sequence parsers already do), and should implement `markov_op_calcs()` so `dsl_format` can write the `@calc`
definitions its calculations need; nested blocks of Ops are formatted with `dsl_format_ops_lines()`.
A bias with calculations implements `markov_bias_calcs()`, and every Op that writes biases includes them in its
`markov_op_calcs()` via `markov_biases_calcs()`.

## Conventions

* **Determinism is mandatory.** Never iterate a plain `Set`/`Dict`; use `OrderedSet`/`OrderedDict`
  from *OrderedCollections.jl*. Allocate collections through `algo_state.allocator`, not directly.
* **Cross-machine determinism is mandatory** (within one Julia version; see the README).
  Any float that can steer a decision must come from IEEE-exact ops (`+ - * /`, `sqrt`, comparisons, rounding)
  in a fixed order. So: use `DeterministicMath` (`det_pow`, `det_exp`, `det_log`, `det_sind`/`det_cosd`/`det_tand`
  (degrees; the calculator's `sin`/`cos`/`tan`), `det_sin_turns`/`det_cos_turns` (`sinT`/`cosT`), radian
  `det_sin`/..., ...) instead of Base `^`/`exp`/`log`/trig, which use `muladd` and differ with/without FMA;
  never use `muladd`, `fma`, `evalpoly`, `@fastmath`, or `@simd` on such floats;
  and sum floats with plain loops or `foldl`, not Base `sum`/`prod` or Statistics `mean`/`std` (SIMD reorders them by
  vector width). Integer math is always fine. `DeterministicMath.check_determinism()` runs at precompile and load;
  `scripts/check_determinism.jl` compares whole scenes across CPU targets.
* **The CPU float environment is enforced per run.** Each algorithm run executes inside
  `with_standard_float_env()` (round-to-nearest, subnormals kept), because rounding mode and flush-to-zero are
  per-thread CPU state that other tasks/native code can change. So during a run, anything that can yield to other
  tasks (`put!`/`take!`, printing, waiting on locks) must go inside `with_outside_float_env()`; print problems with
  `@logic_err`, never `println(stderr, ...)`. Tasks don't switch during dispatch, JIT, or GC.
  Don't enable flush-to-zero for speed: it isn't IEEE, and x86 and ARM flush differently. No scene currently
  produces subnormals; if a hot spot ever does, flush them in software at that spot.
* **Ops return only `OpChangedGrid`.** Bias states are mutable and updated in place:
  Ops that change pixels call `markov_opbias_update_all!`, and Ops that own biases wrap their body in
  `markov_opbias_with_new_biases` (the states also live in `algo_state.bias_state_stack`, for cleanup).
* **Grid resizing** goes through `MJ.markov_opalgo_new_grid(setup, algo, algo_state, size, biases, bias_states)`,
  which re-creates bias states via `markov_bias_new_grid`, bumps `algo_state.grid_generation`,
  and returns `(new_grid, new_bias_states)`.
  Ops that run other Ops (e.g. `@sequence`) re-read `markov_opbias_current_states(algo_state)` when that changes.
* **Naming:** `markov_opalgo_*` (algo.jl) and `markov_opbias_*` (bottom of algo_interfaces.jl)
  are helpers for Op implementations; `markov_algo_*` is the public algorithm API.
* **Ticks are a coroutine yield:** `markov_opalgo_tick(algo_state, priority)` blocks until the user resumes.
  Priorities 1-2 are per-pixel noise and usually compile out;
  `STANDARD_MIN_COMPILE_TIME_TICK_PRIORITY` is 3, `STANDARD_END_OF_OP_TICK_PRIORITY` is 4.
* **Exception hygiene:** always release allocations, and never swallow `MarkovJunior.ErrorCancelAlgo`.
* **Tests:** `test/runtests.jl` dispatches to sibling scripts. Most behavior is also covered by running `scenes/`.
* Prefer the **IPC** service over the DLL (see ipc.md).

## Getting custom data in

Three mechanisms, by lifetime:

| Mechanism | Scope | Mutable during a run? |
|---|---|---|
| `@pragma` | baked into the DSL text | no |
| `algo.add_ons` | one parsed `MarkovAlgorithm` instance | no |
| `algo_state.data_store` | one *run* of an algorithm | **yes** |

### Pragmas

Read back as `algo.pragmas_map` / `algo.pragmas_chronological`:

```julia
mj = @markovjunior begin
    @pragma A b c d
    @pragma B
    @pragma(A, 1, 2, 3)   # the other Julia macro syntax
    ...
end

mj.pragmas_map[:A] == [ [ :b, :c, :d ], [ 1, 2, 3 ] ]   # name -> args, chronological
mj.pragmas_chronological == [ :A => 1, :B => 1, :A => 2 ]  # name => which occurrence
```

### Add-ons

```julia
mj = @markovjunior ...
mj.add_ons[:my_custom_op_param] = 4.5   # only this parsed instance
```

Do **not** modify `add_ons` while an instance is running.

### Data store

```julia
algo_state.data_store[:my_custom_n_applications] += 1
depth_i::Int = algo_state.data_store[:my_custom_n_applications]
```

It's a type-unstable `Dict{Symbol, Any}`, so always annotate what you pull out, and consider wrapping
values in a `RefValue` so they can mutate without boxing.
It's never reset, so grid-dependent data should be keyed by `(grid_generation, grid_view_id)`
(see *Scoped Ops and run state*).

## Allocators

Every array/set used during a run should come from `algo_state.allocator`, so users can swap in their
own pooling strategy. The allocator is type-unstable, so annotate its results.

```julia
my_alloc::Array{Int32, ndims(grid)} = markov_allocator_acquire_array(
    algo_state.allocator, size(grid) .÷ 2, Int32
)
...
markov_allocator_release_array(algo_state.allocator, my_alloc)
```

* Pass a 0-tuple as the size for a resizable `Vector` that starts empty.
* `Set`s and *OrderedCollections.jl* ordered sets allocate the same way, minus the size argument;
  every freshly-acquired set is already empty. Use ordered sets (see Conventions).

## Logging

Gated on `MarkovJunior.log_logic()`, which defaults to `false`. Redefine it to `true` to enable
(Julia will re-JIT, which costs real time). Un-exported macros:

* `@logic_log(...)` / `@logic_logln(...)` — print args, inserting a tab after every newline
* `@logic_tab_in()` / `@logic_tab_out()` — adjust the indent level

## Parsing

Extensions parse from a Julia AST and stringify back; cosmetic details (comments, whitespace) need not
survive. The AST must be *parseable* Julia, not necessarily *valid* Julia. Use *MacroTools.jl*'s
`@capture` for anything non-trivial.

Two helpers give you a DSL-level stack trace, using the `loc` and `inputs` params passed into your
parse function:

* `raise_parse_error(loc, inputs, msg...)` — always use this instead of `error`, except for genuine
  internal errors.
* `with_parser_stacktrace(inputs, msg_str) do ... end` — push a frame, run the block, pop it.
  Wrap every descent into a sub-expression.

The raw trace lives in `inputs.op_stack_trace::Stack{Any}`.

## Custom Ops

1. Define a struct `<: AbstractMarkovOp` whose fields mirror your DSL syntax.
2. Implement `markov_algo_run`.
3. Implement `markov_op_reallocates_grid(op)::Bool` (required, no default): `true` if it calls
   `markov_opalgo_new_grid`; Ops containing Ops return `any(markov_op_reallocates_grid, inner_ops)`.
   Ops that run other Ops inside part of the grid should use `markov_opalgo_on_subgrid` (algo.jl),
   whose lambda `(inner_biases, inner_bias_states) -> OpChangedGrid` runs the inner Ops itself.
4. Implement `dsl_format` and `parse_markovjunior_op`.

```julia
const MJ = MarkovJunior
function MJ.markov_algo_run(
    op::MyCustomOp,
    algo::MarkovAlgorithm,
    algo_state::MJ.AlgoState,          # grid, RNG, allocator, data_store, ...

    inherited_biases::Tuple{Vararg{MJ.AbstractMarkovBias}},
    inherited_bias_states::Tuple{Vararg{Any}},

    # Hidden extra args are the idiom for getting concrete types at compile time:
    grid::TGrid = algo_state.grid,
    alloc::TAllocator = algo_state.allocator
)::MJ.OpChangedGrid where {   # changed the grid?; `nothing` = cosmetic, could never change it
    NGridDims, TGrid<:MJ.CellGrid{NGridDims},
    TAllocator<:MarkovJunior.AbstractMarkovAllocator
}
    VI = MJ.CellIdx{NGridDims}   # grid index type; == Vec{NGridDims, Int32}

    # Resizing / re-dimensioning the grid must go through this helper, which also updates biases.
    # Bias states get replaced (maybe with new types), so it returns the new ones with the new grid.
    (grid, inherited_bias_states) = MJ.markov_opalgo_new_grid(
        algo, algo_state, size(grid) .÷ 2,
        inherited_biases, inherited_bias_states
    ) do old_grid, new_grid
        # fill in 'new_grid' from 'old_grid'
        return nothing
    end

    return MJ.markov_allocator_with_array(alloc, size(grid), eltype(grid)) do old_grid
        old_grid .= grid

        # ... mutate the grid ...

        # Ticks are coroutine yields: they block until the user resumes the algorithm.
        # Priorities 1-2 (per-pixel noise) usually compile out.
        MJ.markov_opalgo_tick(algo_state, MJ.STANDARD_MIN_COMPILE_TIME_TICK_PRIORITY)  # 3
        MJ.markov_opalgo_tick(algo_state, :my_custom_event)   # tagged event, same as @event

        my_area = ...
        for pixel::VI in my_area
            grid[pixel] = 0
            MJ.markov_opalgo_tick(algo_state, 1)
        end
        MJ.markov_opalgo_tick(algo_state, MJ.STANDARD_END_OF_OP_TICK_PRIORITY)   # 4

        # Report changes so inherited biases can resync.
        # Pass the modified rectangle plus the grid's previous contents.
        isempty(my_area) && return false
        MJ.markov_opbias_update_all!(
            inherited_biases, inherited_bias_states,
            algo, algo_state,
            BoxI{NGridDims}(min=one(VI), size=vsize(grid)),   # lazy: "the whole grid changed"
            old_grid
        )
        return true
    end
end
```

Parsing side, for an Op whose syntax is `@my_op (a, b) c...`:

```julia
using MacroTools

MJ.dsl_format(op::MyCustomOp) = let a = op.a, b = op.b,
                                    cs = join(("($c)" for c in op.c), " ")
    "@my_op ($a, $b) $cs"
end

function MJ.parse_markovjunior_op(::Val{Symbol("@my_op")}, inputs::MJ.MacroParserInputs,
                                  loc::LineNumberNode, expr_args, full_line::Expr)
    if length(expr_args) < 1
        MJ.raise_parse_error(loc, inputs, "Expected at least one argument in the form `(a, b)`")
    elseif !@capture(expr_args[1], (a_, b_)) || !isa(a, Integer) || !isa(b, Integer)
        MJ.raise_parse_error(loc, inputs,
                             "First argument should be a tuple of two integers; got ", expr_args[1])
    end

    cs = [ ]
    for (c, i) in enumerate(expr_args[2:end])
        MJ.with_parser_stacktrace(inputs, "c[$i]: $c") do
            if !isa(c, Integer)
                MJ.raise_parse_error(loc, inputs, "Expected integer!")
            else
                push!(cs, convert(Int, c))
            end
        end
    end

    return MyCustomOp(convert(Int, a), convert(Int, b), cs)
end
```

## Custom Biases

Biases push `@rewrite` toward some rewrites over others. Attached to a `@sequence` they're inherited
by every Op inside; custom Ops may honor them too. DSL syntax is a **function call**
(`my_bias(a, b/c)`), versus a macro for Ops.

Implement, in this order:

1. `markov_bias_initialize` — return the initial state. It must be mutable if it ever changes.
2. `markov_bias_update` — after a grid modification, update the state **in place**; returns nothing.
   * Optional: `markov_bias_new_grid` — after the grid is reallocated, return a new state
     (may be a new type). Default is cleanup-then-initialize.
3. `markov_bias_calculate` — the bias for a candidate change.
   Must be a **non-negative number**, or `nothing` to forbid the change outright.
4. `markov_bias_cleanup` — release allocations.
5. `dsl_format` / `parse_markovjunior_bias`.
6. `markov_bias_validate` — constrain where/how it may be used (e.g. "only one at a time");
   see its doc-string.

## Custom Priorities

Priorities pick which *rule* a `@rewrite` focuses on; they live inside one Op and work per-rule rather
than per-application. Syntax: `PRIORITIZE(name, args...)`.

1. Define a struct `<: AbstractMarkovRewritePriority`.
2. `dsl_format` and `parse_markovjunior_rewrite_priority`.
3. `pick_rule_using_rewrite_priority` for the logic.

Returning an invalid rule index, or a rule that matches nowhere, ends the `@rewrite` immediately.

> **The priority interface is expected to change** — be careful across MarkovJunior.jl upgrades.
> Check the built-in priorities in `src/op_rewrite.jl` for working examples.
