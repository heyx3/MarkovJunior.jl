---
name: markov-junior
description: Reference for MarkovJunior.jl, a Julia any-dimensional procedural generation library, and writing algorithms in its `@markovjunior` DSL (Ops, rewrite rules and modifiers, symmetry, biases, thresholds, cell colors). Use whenever reading or writing `@markovjunior` algorithm/scene code, editing files under this repo's scenes/ or src/, rendering a scene, or working with MarkovAlgorithm, markov_algo_* functions, AbstractMarkovOp/Bias, or the IPC interface.
---

# MarkovJunior.jl

A Julia reimagining of [Maxim Gumin's MarkovJunior](https://github.com/mxgmn/MarkovJunior),
  built for production use and generalized to **any number of grid dimensions**.
Math/GUI/rendering sit on top of the **B+** game framework (see the `bplus` skill).

An algorithm is a chronological sequence of *Ops* that mutate a grid of 1-byte colored pixels.
Think of it as an animation: blank grid -> finished image/scene.

This file is for **writing algorithms**. Other files, read only when needed:

*Writing algorithms, in depth:*
* [references/field-bias.md](references/field-bias.md): every `field(...)` option, `temperature`, `solve`.
* [references/grammar.md](references/grammar.md): `@grammar` constructs, alternatives, calculations.
* [references/within-regions.md](references/within-regions.md): `@within_regions` rules, regions, masking, selection.
* [references/symmetry.md](references/symmetry.md): symmetry for multidimensional block rules.

*Using the library from code:*
* [references/julia-api.md](references/julia-api.md): driving an algorithm from Julia, `MarkovTickSettings`, tagged events, core types.
* [references/ipc.md](references/ipc.md): integrating the IPC executable into another program (e.g. C++/Unreal), and the named-pipe protocol.

*Developing the library:*
* [references/extending.md](references/extending.md): a map of `src/`, cross-file contracts (scoped Ops, run state), conventions; custom Ops, Biases, Priorities. Per-Op details are in the source docstrings.

## Where to look

* `scenes/`: heavily-commented example algorithms. **The best learning material.**
* `docs/dsl.md`: the full DSL docs (this file is the condensed form). `docs/add_ons.md`, `docs/field_bias_numerics.md`.
* `src/dsl.jl` is the parser; each Op lives in `src/op_<name>.jl`; biases in `src/bias_*.jl`.
* `scripts/render_png.jl` renders a scene to a PNG (see *Rendering scenes* below).

## Running an algorithm from Julia

```julia
algo = @markovjunior begin ... end            # or markov_algo_parse(source_string)
ch = markov_algo_run(algo, (64, 64); seeds = 5)   # a size (the length sets the dimensionality) or a CellGrid
result = markov_algo_complete(ch) do final_grid
    copy(final_grid)                          # the grid is freed when this lambda returns
end
```

The GUI is `markovjunior_run_gui`, and the IPC service is `markovjunior_run_ipc`.
For stepping through events/ticks, see [references/julia-api.md](references/julia-api.md).

## Algorithm header

```julia
@markovjunior begin ... end        # any dimensionality, black start
@markovjunior 'M' begin ... end    # start filled with Magenta
@markovjunior 2 begin ... end      # lock to 2D
@markovjunior 'b' 2 begin ... end  # both (scenes also write them in this order)
```

Ops can imply a *minimum* dimensionality (a `\[z]` symmetry, a 2D `@fill` box, a 2D block rule).
Any mismatch between the header, the Ops, and the actual grid throws.

> **1-based everywhere.** The first axis is 1, `pixel` coordinates start at 1.

The parser runs on Julia's own AST, so DSL statements must be *parseable* Julia, not *valid* Julia
  (`4 = 5` parses fine, so it's legal DSL). Both macro call styles work:
`@my_macro a b c` and `@my_macro(a, b, c)`.
With the space-separated form, some sub-expressions **must** be parenthesized (flagged below).

## Colors

16 cell types, each with a one-char DSL name:

| code | char | color | code | char | color |
|---|---|---|---|---|---|
| 0 | `b` | Black   | 8  | `T` | Teal    |
| 1 | `g` | Gray    | 9  | `O` | Orange  |
| 2 | `w` | White   | 10 | `P` | Pink    |
| 3 | `R` | Red     | 11 | `L` | Olive   |
| 4 | `G` | Green   | 12 | `I` | Indigo  |
| 5 | `B` | Blue    | 13 | `N` | Brown   |
| 6 | `Y` | Yellow  | 14 | `E` | Beige   |
| 7 | `M` | Magenta | 15 | `S` | SkyBlue |

`_` is the wildcard (in a rewrite source) / "leave unchanged" (in a dest).
Grids are `UInt8` arrays of the color codes; the first axis is X.

---

# Ops

## `@pragma`: algorithm-wide settings / embedded data

Always at the **top** of the block. Read back from `algo.pragmas_map[:Name]` (see extending.md).

```julia
@pragma GuiMaterial R glass 0.5 0.2 (1.0, 0.5, 0.5)  # opacity roughness albedo
@pragma GuiMaterial B empty_space
@pragma GuiMaterial G dielectric 0.2 (0.05, 1.0, 0.02)   # roughness albedo (metal is identical)
@pragma GuiMaterial Y light_source (5.0, 5.0, 1.0)       # emissive HDR color
```

For data that must change *during* a run, use a custom Op writing to the data store instead.

## `@calc`: user functions for calculations

```julia
@calc long() = grid_size_max_axis()     # constants are zero-argument functions; no other form exists
@calc half(a) = a / 2
```

* Usable in any threshold, box, or `@grammar` calculation. Can be written anywhere an Op or grammar rule can,
  and is visible to everything after it until the end of its block (a block of Ops, or a `@grammar`'s rules).
* Redefining a name replaces it from then on; the new body can call the old one (`@calc f() = f() + 1`).
  A body only sees definitions before it, so recursion is impossible.
* Arguments are evaluated once, by value. A body sees the caller's environment (`size`, `area`, ...) plus its own
  parameters. Calls are resolved and compiled while parsing, so unknown functions are parse errors.
* From Julia, `markov_algo_parse(src; calc_overrides = [ calc_macro_parse("half(a) = a / 3") ])` replaces every
  definition of that name (or adds it), which is how runs get parameterized.

## `@event`: tagged event (a named tick)

```julia
@event BeforeSpawnPlacement    # read-only pause: users may inspect the grid
@event !BeforeSpawnPlacement   # writable pause: users may modify the grid
```

The `!` form lets secondary state (notably active Biases) resync after user edits, which can be expensive
under active Biases, so use it sparingly. Over IPC, a grid upload is only accepted while paused at a `!` event.

## `@rewrite`: the core Op

`@rewrite [threshold] rules [bias]`, where `rules` is one rule or a `begin ... end` block,
and each rule is `source => dest [modifiers...]`. Runs until no rule matches or the threshold is hit.
Matches are chosen uniform-randomly unless changed by priority / weights / biases.

```julia
@rewrite (size_average()/2 : size_prod()/50) begin
    PRIORITIZE(earliest)   # optional, must come first

    R => b                 # basic
    R => G   * 2           # weight: twice as likely
    R => G   / 2           # weight: half as likely
    R => G   %0.75         # mask: ~25% of grid pixels randomly forbidden as a match start
    R => G   %(0.5:0.9)    # mask: randomized coverage in that range

    R_B => __G             # `_` = wildcard (source) / leave unchanged (dest)
    YY[Gb] => RYY          # source set: third pixel may be Green or black
    YY[Gb] => YY[bG]       # dest set: maps element-wise, so Green<->black swap
    YY[Gb] => YY{Gb}       # `{}` = pick randomly from the set
    Y__    => Y[3][2]      # `[i]` = copy the source pixel at index i

    RGB => UMb  \[+x, Y]           # symmetry (see below)
    RGB => YMb  \[+(1), 2, 4...]   # numeric axes; `4...` = all axes from 4 up, both directions
    RGB => YMb  /2  \[+x]          # order matters: mask, then weight, then symmetry

    R_[Bb]w => [2]_[bB]{wbR}  %(0.4:0.6)  *4  \[-(1), z...]   # everything at once
end begin
    field(G <- R, soft)    # biases: one expression, or a begin...end block
    field(G -> Y, recompute)
end
```

**Rules.** Source and dest must describe the **same pixel count** (`RGB => wbgY` errors).
A dest set must have as many elements as its corresponding source set.

**Modifier order is fixed: mask `%` -> weight `*`/`/` -> symmetry `\[...]`.**
All rules in one `@rewrite` share the same grid mask, so `%0.2` covers a strict subset of `%0.5`.
Weights only make sense inside a multi-rule block.

### Threshold (first argument, optional)

A calculation evaluated when the Op starts, then rounded; `<= 0` means the Op does nothing.
Inputs: the array `size` of the current grid (`size(i)`, `size_prod()` = cell count, `size_average()` = mean
axis length, etc.), `area` (= `size_prod()`, except inside a `@within_regions` region, where it's the
region's own cell count), axis names `x y z w`, and any `@calc` functions.
Runtime errors / `Bool` / non-finite results log `Threshold error:` and use 1.

| Form | Meaning |
|---|---|
| *(omitted)* | run until no rule matches |
| `10` | at most 10 matches |
| `(size_prod()/10)`, `(0.5*size_average())`, `(size(1)/4)` | relative to pixel count / mean axis length / one axis |
| `(size_prod()/100):20` | random range (`Int:Int` picks an Int; any other number pair is a Float range) |
| `(clamp(size_prod() ÷ 50, 2, 8))`, `n_paths()` | any calculation, including `@calc` functions |
| `threshold(expr)` | explicit marker; `dsl_format` always prints this |

Parenthesize anything containing spaces. When there are two arguments, the first is the threshold unless it
looks like the other kind: `@rewrite`'s first arg is rules if it's `a => b` or a `begin` block; `@sequence`'s
first arg is Ops if it's a macro call or block.

### `PRIORITIZE(...)`: which rule gets considered

Higher precedence than weights and biases. Written as the first line of the rules block.

* `everything`: **default**. Every possible *application* is equally likely, so a rule with 100 matches
  is 100x likelier than one with 1 match. Weights scale those counts.
* `fair`: every *rule* is equally likely, regardless of match count.
* `earliest` / `latest`: always take the first / last rule with any match. **Weights ignored.**
* `common` / `rare`: take the rule with the most / fewest matches (counts scaled by weight).

### Symmetry `\[ ... ]`

Default: any axis, either direction. `+` puts the rule's first pixel at the min end of the strip, `-` at the max end.

```julia
@rewrite RR => Yb  \[-x, Y]       # -X, -Y and +Y only
@rewrite RR => Tb  \[+(3)...]     # positive direction on axis 3 and every axis above
```

* Axis names `x`/`y`/`z`/`w` and numbers `1`/`2`/... are interchangeable; beyond 4D you need numbers.
* **A direction on a numeric axis requires parentheses**: `+(2)`, not `+2` (`+2` parses as plain `2`).
* `a...` allows every axis from `a` upward.
* Mentioning an axis raises the algorithm's minimum dimensionality.
* Auto-normalization: a 1-pixel rule is always forced to `\[+(x)]` (your symmetry is ignored);
  a rule that's palindromic in both source and dest has all symmetries collapsed to positive.

### Multidimensional (block) rules

Swap the character strip for a Julia multidimensional array literal. Everything above still applies.

```julia
[ a   [ab]   c
  d    e     f ;;;      # `;;;` starts a new Z-slice, `;;;;` a new 4D slice
  g    h     i
  j    k     l
] => [
  c    _     a
  d    e     f ;;;
  g [2,1,1]  i          # index-copy now needs one index per dimension
  j  {jkl}   l
]
```

Blocks may have **fewer** dimensions than the grid, never more (a 3D block is fine on a 4D grid).

> **Axis order gotcha:** the first two Julia array axes are flipped internally.
> Julia arrays read Row->Column; here the **first axis is X** (columns).

Block symmetry uses a different, per-block-axis syntax; see [references/symmetry.md](references/symmetry.md).

### Biases

Appended to the `@rewrite` (or to a `@sequence`, where they're inherited by every Op inside).
One expression, or a `begin ... end` block of several. All options: [references/field-bias.md](references/field-bias.md).

```julia
field(A)                 # pathing field: rewrites favor cells close to A cells
field(-A)                # ...or far away from them
field(A->BC)             # only cells reachable from A through B/C may be rewritten
field(A->BC, soft)       # ...off-path cells aren't forbidden, just the least favored
field(A, live)           # recompute as the grid changes (expensive; default is once, at Op start)
field(A, randomness=0.2) # 0 = deterministic (default) ... 1 = bias disabled
temperature(2)           # add noise to every candidate's bias, to shuffle near-ties
```

`solve(...)` is unfinished; don't use it.

## `@fill`: deterministic region fill / replace

`@fill 'C' [S(A=N, B=M)] [rule] [mask]`

```julia
@fill 'R' uv(min=0, size=0.5) %0.2   # 20% of the pixels in the min-corner half, reddened
@fill 'B' pixel(min=1, size=4)
@fill 'w' uv(center=0.5, size=texel) # one pixel (texel = 1/len); size=0 would draw nothing
@fill 'N' pixel(min=2, max=len-1)    # values are calculations: len/center/texel per axis, size array, @calc
@fill 'b'                            # whole grid
@fill 'w' +g                         # only overwrite Gray pixels
@fill 'w' -RGB                       # overwrite everything except Red/Green/Blue
```

* Space `S` is `uv` (0 = grid min edge, 1 = max edge) or `pixel` (coords from 1). Omit the box for the whole grid.
  This box syntax is shared by `@within_box` and grammar `place()`.
* Box params, pick two: `min`, `max` *(inclusive)*, `size`, `center`.
* Values are calculations: `len` (axis length), `center`, `texel` (`1/len`), the array `size`, axes `x y z w`,
  and `@calc` functions. Edges round to nearest and clamp to the current grid; an empty box does nothing.
* A value is a scalar (applied to every axis) or a vector like `[3, 20]`, which forces at least that many dimensions
  and leaves the remaining axes spanning the whole grid. **`5` and `(5,)` differ:** the latter only sets axis 1.
* `[rule]` filters affected pixels (`+` whitelist, `-` blacklist); `[mask]` is the same `%X` / `%(a:b)` as in rewrite rules.

## `@sequence`: nested chronological block

`@sequence [threshold] begin ... end [bias]`

```julia
@sequence (size_average()/10) begin
    @fill 'R' uv(min=0, size=0.5) %0.2
    @rewrite 1 R => G
    @rewrite G_ => GB
end field(G <- w)     # inherited by every Op inside
```

Threshold is the same as `@rewrite`'s, plus one extra option:
**`repeat`**: loop until the first non-cosmetic inner Op fails to change anything
(an all-cosmetic pass also stops it).
With no threshold, the sequence runs exactly **once** (unlike `@rewrite`, where no threshold means "until no matches");
  this is the usual way to group Ops under a shared bias.
Empty Op blocks (`@sequence`, `@within_box`, etc., including ones with only `@calc` lines) are a parse error.

## `@within_box`: run Ops inside part of the current grid

`@within_box [inherit_biases] S(A=N, B=M) begin ... end`

```julia
@within_box uv(min=0.25, size=0.5) begin
    @fill 'w' uv(center=0.5, size=texel)   # center of the box, not the current grid
    @rewrite (size_prod()/10) wb => ww        # `size` is the box's size
end
```

* The box uses `@fill`'s syntax. Inside, the current grid is the box, so everything size-relative
  (`uv`, thresholds) is relative to the box. Nesting is fine.
* Outer biases don't apply inside by default; `inherit_biases` makes them apply.
* Inner Ops may not reallocate the grid (`@upscale`/`@downscale`): a parse error.

## `@within_regions`: run Ops inside each connected region

`@within_regions [threshold] [inherit_biases] [border(N)] [along(axes...)] begin ... end [bias]`
(or a single `colors => @op` rule in place of the block). Details: [references/within-regions.md](references/within-regions.md).

```julia
@within_regions 3 border(2) along(x, y) begin
    gT => @sequence begin             # each connected region of g/T cells; one Op per rule
        @fill 'Y' uv(center=0.5, size=texel)
        @rewrite (area/20) g => N     # `area` = the region's own cell count
    end
    R => @rewrite R => B
end field(-O)                         # biases pick which regions run (up to the threshold)
```

* Each rule is `colors => ONE Op` (use `@sequence` for several); rules may share colors but each needs one unique color.
* Regions are found once at the start, connected orthogonally (never diagonally).
* Each region runs like `@within_box` on its bounding box plus `border(N)` (default 1);
  other regions' cells in that box are masked (default black, or `BY(w) => ...`), and writes outside the region are reverted.
* The biases choose which regions run, unless `inherit_biases`. No `@upscale`/`@downscale` inside.

## `@grammar`: split grammar over the whole current grid

`@grammar [inherit_biases] begin ... end`. Details: [references/grammar.md](references/grammar.md).

```julia
@grammar begin
    ROOT => split(y, Ground(3), Floors, Roof(0.15len))   # `ROOT` = the whole current grid; sizes are pixels
    Floors => repeat(y, Floor(6))                        # as many copies as fit
    Floor => inset(1, Wall, Interior)                    # a 1-pixel shell and a core
    Wall => split(size_max_axis(), Solid, Door(1), Solid) /2   # `/2` = weight, among alternatives for `Wall`
    Wall => Solid
    Interior(size_max() > 12) => Room                    # `(...)` = guard: only if true
    Solid => 'N'                                         # a color char paints the region
    Room => @fill 'Y' uv(center=0.5, size=texel)             # an Op runs on the region
    Roof => _                                            # untouched
end
```

Also `place(box, Inner, Outer)`, `mirror(axes, Source)`, and a `[ G ; N ]` pixel block, which is stretched over the region.
Symbols are bare names, colors are chars, and several rules for one symbol are alternatives picked by weight.

## `@upscale`: stretch the grid

`@upscale (factors...) [rules]`

```julia
@upscale (2...)            # double every axis
@upscale (3, 2) begin      # X*3, Y*2, other axes unchanged
    R => [ w b g ; M M M ]
    {GB} => [ _ {wb} _ ]   # size-1 axes (here Y) are extruded
end
```

* Factors: a trailing `...` applies the last factor to all further axes; otherwise they default to 1.
  Each named factor raises the algorithm's minimum dimensionality.
* Each rule is `source => block`. The source is one color or a `{...}` set; the first matching rule wins,
  and unmatched pixels just stretch.
* Block cells may be a color, a `{...}` set (random pick per pixel), or `_` (the source pixel's color).
* Each block axis must be 1 (extruded) or equal its factor. Remember block literals swap Julia's first two axes,
  so `[ a b c ]` is 3x1 and `[ a ; b ]` is 1x2.
* Reallocates the grid, so it can't go inside `@within_box`/`@within_regions`/`@grammar`.

## `@downscale`: shrink the grid

`@downscale (factors...) [rules]`

```julia
@downscale (2...)                 # halve every axis, each pixel picked randomly from its block
@downscale (2, 2) common          # a fallback with no rules can go on its own
@downscale (3, 2) begin
    w <= has(w)                   # any block containing w (no braces inside has/always)
    R <= [ R G B ; w {wgb} b ]    # source sets match any of their colors
    {GB} <= [ _ M _ ]             # `_` matches anything; dest sets are a random pick
    common                        # the fallback, which must be the last line
end
```

* Same factors as `@upscale`. The new size rounds up: leftover pixels at the far edges form partial blocks.
* Rules are `dest <= block` or `dest <= has(colors)`. The dest is a color or `{...}` set (never `_`);
  block cells are colors, sets or `_`. The first matching rule wins.
  Each block axis must be 1 (extruded) or equal its factor.
* Partial blocks can match `has()` rules but never block rules.
* Fallback (for anything unmatched): `random` (default), `common`, `rare`, `first` (the block's min corner),
  or `always(colors)`. Ties are broken randomly.
* Reallocates the grid, like `@upscale`.

---

# Gotchas

* **Everything is 1-based**, and in a block rule the **first axis is X** (columns): `[ a b c ]` is 3x1.
* **Parenthesize** thresholds, box values and other calculations containing spaces (`@rewrite (size_prod()/10) ...`).
* **Rule modifier order is fixed:** mask `%` -> weight `*`/`/` -> symmetry `\[...]`.
* **A direction on a numeric symmetry axis needs parentheses:** `+(2)`, not `+2`.
* **Symmetry blocks need commas** between elements, or you get an obscure Julia parse error.
* **No threshold means different things:** `@rewrite` runs until nothing matches; `@sequence` runs once.
* **Source and dest of a rule must have the same pixel count**, and a dest set the same length as its source set.
* **Scalar vs. vector boxes:** `5` applies to every axis; `(5,)` only to axis 1.
* **Empty `begin ... end` Op blocks are a parse error**, as is a block of Ops as a `@within_regions` rule body.
* **`@upscale`/`@downscale` can't be nested** in `@within_box`, `@within_regions` or `@grammar`.
* **Not implemented:** `@convolve`, `@not_animated`, `solve(...)` (partial), and the block-symmetry macros
  `@rotations` / `@inversions`. They appear in `docs/dsl.md` (see *Symmetry macros*) but don't exist in `src/`;
  don't emit them. Writing a symmetry macro gives a confusing `Expected a tuple of grid axes` parse error.
  Spell the permutations out as explicit tuples (see symmetry.md).

# Rendering scenes

To *see* an algorithm's output, run `scripts/render_png.jl` (it activates the repo itself; `--help` lists every setting):

```bash
env -u JMJ_BUILD_WITH_TOOL julia --startup-file=no -t auto scripts/render_png.jl Tower2D --seed 5 --size 80x60 -o out.png
```

* The scene is a name in `scenes/` or a path, so write scratch scenes to the scratchpad and pass their path.
* The size's length sets the dimensionality (default `64x64`, or `32x32x32` for 3D-only scenes);
  `--seed` takes an integer or any string (hashed, like the GUI).
* Views: `flat` (default below 3D; y=1 at the top, like the GUI; for 3D, one `--layer`),
  `iso` (default for 3D: voxel raytrace from the +X+Y+Z corner, Z up, with shadows, AO, edge lines,
  and the scene's `@pragma GuiMaterial`; black is empty and blue is glass by default; `--hide wE` empties more colors),
  and `slices` (every Z layer tiled, best for interiors). `--yaw`/`--pitch` move the iso camera.
* `--calc "name() = 8"` (repeatable) adds/replaces `@calc` functions when parsing (`calc_overrides`).
* `--max-ticks N` renders a partial run; `--print` also dumps the grid as cell chars, for exact reading.
* The first run of a scene spends most of its time in JIT (10-25s); the render itself takes about a second.
