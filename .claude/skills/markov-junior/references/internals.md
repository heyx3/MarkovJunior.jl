# Internals

How the built-in Ops are implemented. Only needed when **editing `src/`**; to write scenes, SKILL.md is enough.
The source docstrings are the authority: when this file and the code disagree, trust the code.

## `@calc` (`src/CalcInterpreter.jl`, `parse_markovjunior_calc` in `dsl.jl`)

* `try_parse_markovjunior_calc!` (dsl.jl) is called by both sequence parsers and the grammar rule loop.
  Definitions are always global: collected into `MacroParserInputs.calc_macros`, then
  `algo.calc_macros::OrderedDict{Symbol, CalcMacro}`. `dsl_format` hoists them all to the top.
* `push!(algo.calc_macros, calc_macro_parse("half(a) = a / 3"))` adds/replaces one between runs. This is how
  runs get parameterized (the `--calc` flag of `render_png.jl` does it).
* Semantics (`CalcInterpreter.CalcMacro`): arguments are compiled with the caller and **evaluated once** (by value,
  so `twice(1:6)` is always even). The body is macro-like: parsing checks only the definition's shape.
  Calls to unknown functions compile into `CalcNodeMacroCall`, which looks the name up in the table passed to
  `calc_evaluate(p, rng, on_error, macros; inputs...)` on every evaluation, compiles the body in the **caller's**
  `CalcEnvironment` plus the parameters as inputs (`calc_macro_body_env`; they hide same-named constants/inputs),
  and caches it until that macro is replaced. A body never sees its caller's parameters (`CalcCompiler.macro_env`).
  Max nesting depth is 64 (`MAX_MACRO_DEPTH`), so infinite recursion is a `CalcError`.
* Only environments built with `CalcEnvironment(...; macros = true)` defer unknown functions; others still fail
  to compile. `@grammar`'s environments allow them, and `OpGrammar.RunRegionExpansion.calc_macros` passes `algo.calc_macros` along.

## Thresholds (`src/thresholds.jl`)

`Threshold(calc)` compiles against `THRESHOLD_CALC_ENV`. Inputs: array `size`, `area`, axis constants
(`CALC_AXIS_CONSTANTS`, shared by thresholds, boxes and grammars), and `@calc` functions.
`area` equals `size_prod()` except inside `@within_regions`, where it's the region's cell count (`AlgoState.grid_area`,
set via `markov_opalgo_on_subgrid(...; n_cells)`); `size` then describes the (grown) view.
Evaluated when the Op starts and rounded. `<= 0` means the Op does nothing (no clamp).
Runtime errors / `Bool` / non-finite results log `Threshold error:` and use 1.

Two-argument disambiguation by the *other* argument's shape: `@rewrite`'s first arg is rules if it's `a => b`
or a `begin` block; `@sequence`'s is Ops if it's a macro call or block (`repeat` is checked first);
`@within_regions` settings are `inherit_biases`, `border(N)`, `along(...)`, or else the threshold (only one).

## Boxes (`src/boxes.jl`, used by `@fill`, `@within_box` and grammar `place()`)

`CalcBox`. Values are calculations (`CALC_BOX_ENV`: `len`, `center` = 0.5 uv / `len/2` pixel, `texel` = `1/len`,
array `size`, axes `x y z w`, `@calc`), evaluated each run.
A scalar is evaluated once for all axes, unless wrapped in `each(...)` or it directly uses `len`/`center`/`texel`,
even via `@calc` bodies (`calc_box_param_is_per_axis` -> `CalcInterpreter.calc_mentions`, a syntactic scan).
`eval_calc_box` returns `Optional{BoxI{N}}`; the min/max/size/center combination is done by B+'s
`Box{N, Float64}` constructor. Edges round to nearest (half up) and clamp to the grid; an empty box does nothing.

## Scoped Ops (`@within_box`, `@within_regions`, `@grammar`)

* Inner Ops run with `algo_state.grid` swapped to a view. Scoping helpers live in `algo.jl`
  (`markov_opalgo_on_subgrid`).
* Outer biases aren't applied inside by default (they're updated with the view's changes afterwards).
  `inherit_biases` gives them separate states for the view (initialized, then cleaned up on exit).
  The outer states are never replaced, only updated, so `grid_generation` doesn't change inside a scope.
* Inner Ops may not reallocate the grid: rejected at parse-time via `markov_op_reallocates_grid(op)` and at
  run-time via `algo_state.scope_depth`.
* `grid_view_id`: 0 for the whole grid, a fresh run-wide ID on entering each scope's view, restored on exit.

## `@within_regions`

* Each rule is `WithinRegionsRule` (`.op`, `.mask_color`; default mask `WITHIN_REGIONS_DEFAULT_MASK` = black).
  Default border is `WITHIN_REGIONS_DEFAULT_BORDER` = 1.
* Region discovery, once at the start (each region only changes itself): connected components, along each axis
  (or only the `along(...)` axes; `spread_axes`), never diagonally.
  Pass 1 seeds each rule's regions (in rule order) only from its unshared colors, growing through any of its
  unclaimed colors (earlier rules win contested cells). Pass 2: each leftover group of only shared colors goes to
  a random rule containing its first cell's color (uses the RNG only if such groups exist).
  Regions are listed in discovery order (by rule, then pass 2); seeds aren't stable across rule edits.
* Each region runs on its bounding box grown by the border (clipped to the grid; grows along every axis regardless
  of `along`). Cells with the rule's colors that aren't part of this region are masked with the rule's mask color.
  Everything outside the region is restored afterwards.
* Selection: random order without biases; otherwise the most desirable region next (ties random), rescored before
  every pick, so `live` biases react. A region the biases forbid is skipped; if all are, it stops.
  Biases see each region (not its border) as a `CellMask`.

## `@grammar` (`src/op_grammar.jl`, sub-module `OpGrammar`)

* The root is `OpGrammar.ROOT_SYMBOL`. Lists are `[...]` or `(...)` on input (`OpGrammar.is_list_expr`), always
  brackets on output.
* Sizes/weights/guards/axes/faces/inset amounts/place boxes are `CalcInterpreter` programs, compiled at parse time
  against `OpGrammar.CALC_ENV` / `OpGrammar.CALC_SIZE_ENV`: arrays `size`, `grid_size`, input `depth`,
  constants `x y z w`, plus `len` for child sizes, plus the algorithm's `@calc` functions.
  `place()` boxes use `OpGrammar.CALC_BOX_ENV`. Runtime calc errors print to stderr and fall back
  (0, or `false` for guards).
* Children use largest-remainder rounding, with random ties.
* `inset` and `place` both push via `OpGrammar.push_shell!`: faces `-y => Sym` (low side) / `y => Sym` override
  the shell symbol; empty faces are skipped; corners go to the lowest-axis faces.
* `mirror(axes, Source[, layout])`: Source expands in the low half per axis (high half for `-axis`; odd lengths
  give the source the middle). A `RunMirrorEnd` marker (index into `RunState.found_mirrors`) is pushed under the source,
  so it pops once the source's subtree is done. Pixel mode then adds a `RunMirrorCopy` leaf that
  copies pixels in the Op-leaf pass (after the source's Op leaves). Layout mode reflects the source's leaves into
  each other orthant, clipped off the middle. Blocks aren't reflected, but a nested pixel mirror's
  `RunMirrorCopy.flipped_axes` is XORed so it copies from the reflected source side.
* Alternatives: picked by weight among those whose guard passes; one that doesn't fit is dropped and another is
  picked. No backtracking into children.
* Regions deeper than `OpGrammar.MAX_DEPTH` (1000) are painted `OpGrammar.ERROR_COLOR` (magenta, leaf rule
  index 0) with one logged error per run, so endless recursion terminates.
* Phases: expand the whole tree depth-first, paint colors/blocks (one bias update over the grid), then run Op leaves
  in tree order via `markov_opalgo_on_subgrid`.
* Constant axes and block dimensions raise the algorithm's minimum dimensionality.

## Run-state keying

`algo_state.data_store` is never reset: not on grid reallocation, and not when scoped Ops run inner Ops on a view.
Grid-dependent data should be keyed by `(grid_generation, grid_view_id)`. `grid_generation` bumps on reallocation
only; `scope_depth` is just the nesting depth.
