# `@split`: split grammar over the whole current grid

Full docs: `docs/dsl.md` (*`@split`*), plus the heavily-commented `scenes/` that use it
(`HighLevelStructure.jl`). Implementation details are in the docstrings of `src/op_split.jl`.

`@split [inherit_biases] begin ... end`: each rule rewrites a symbol into a way of splitting up its region.

```julia
@split begin
    ROOT => slice(y, Ground{3}, Floors, Roof{0.15len})          # `ROOT` = the whole current grid
    Floors => repeat(y, Floor{6})
    Floor => inset(1, Interior, Wall)                         # shell = one box per face
    Street => repeat(x, Lot{each(5:9)}, Alley{1}; leftover=after(Park))  # per-copy sizes, separator
    Lot => place(uv(center=[0.2:0.8, 1], size=[0.6, 0.5]), House, Yard, -y => Front)  # rest = per-face boxes
    Facade => mirror(x, Half)                                 # pixel copy (exact); `mirror([x, -y], Q, layout)` copies boxes
    Wall /2 => slice(size_max_axis(), Solid, Door{1}, Solid)  # weight goes on the left
    Wall => Solid
    Interior(size_max() > 12) => slice(size_max_axis(), Room{w=(1:3)}, Interior{w=2})   # guard
    Interior => Room
    Solid => 'N'                                              # colors are chars; symbols are bare names
    Door => 'b'
    Room *3 => @fill 'Y' uv(center=0.5, size=texel)         # Op leaf, runs like @within_box
    Ground => [ G ; N ]                                       # block, stretched (nearest) over the box
    Roof => _                                                 # untouched
end
```

## Rules and alternatives

* A rule's right side is `slice`, `repeat`, `inset`, `place`, `mirror`, another symbol, a color char, a single Op
  (runs on the region like `@within_box`), a pixel block, or `_` (leave untouched).
  A plain `begin ... end` block is a parse error; for several Ops, or `@calc` statements of the leaf's own,
  use `@sequence begin ... end`. A weight goes on the left, so an Op needs no parentheses: `Room *3 => @fill 'R'`.
* Several rules for one symbol are **alternatives**, picked by weight among those whose guard passes. Weights go on the left: `Sym *3 => ...`, `Sym(guard) /2 => ...`; a trailing weight is a parse error.
  A guard is written on the left: `Sym(condition)`.
* An alternative that doesn't fit its region (pixels too big, `repeat` gets 0 copies, empty `inset` core, bad runtime
  axis) is dropped and another is picked; none left = untouched. There's no backtracking into children.
* Lists are `[...]` or `(...)`; output always uses brackets.

## Children

`A{3}` is 3 pixels, `A{w=2}` weight 2, bare `A` or `A{}` weight 1, and a `_` child is an untouched gap.
Weights share what the pixel-sized children leave; with no weights, the pixel-sized ones stretch.
Rounding is largest-remainder, with random ties.

## Constructs

* `slice(axis, Child, ...)`: divide along an axis.
* `repeat(axis, Child{px}[, Sep{px}][; leftover=stretch|spread|before(S)|after(S)|around(S)])`: copies are added
  until the next doesn't fit (capped at `len` copies). `each(size)` re-evaluates a size per copy.
  `stretch` (default) grows the copies, `spread` grows the separators (a parse error without one; with only one
  copy it falls back to `stretch`), and `before(S)`/`after(S)`/`around(S)` give the leftover space to an extra `S`
  child at the start, the end, or split between both (`S` may be `_`).
* `inset(amount, Core, Shell, faces...)`: `amount` is one value, or a per-axis list whose entries may be
  `[low, high]` pairs. The shell is one box per face; faces can be overridden (below).
* `place(box, Inner, Outer, faces...)`: `box` is `@fill`-style `uv(...)`/`pixel(...)` with two of
  min/max/size/center, but the values are calculations (a scalar is evaluated per axis; a list is per axis; axes past
  the list use the full length), relative to the region. Edges are rounded and clamped; empty = doesn't fit.
* Faces for `inset`/`place`: `-y => Sym` (low side) / `y => Sym` override the shell symbol on that face;
  empty faces are skipped; corners go to the lowest-axis faces.
* `mirror(axes, Source[, layout])`: `Source` expands in the low half per axis (high half for `-axis`; odd lengths
  give the source the middle). The other half is an exact pixel copy, or with `layout`, only the source's boxes are
  reflected onto the other side (each box expands separately; blocks aren't reflected; clipped off the middle).
  A `Source` of `_` mirrors whatever is already in the grid.

## Calculations

Sizes, weights, guards, axes, inset amounts and `place` boxes are calculations over: the arrays `size` (this region)
and `grid_size`, e.g. `size(2)`, `size_max_axis()`; `depth` (recursion depth); the axis constants `x y z w`;
`len` (for child sizes, the region's axis length); and your `@calc` functions.
A runtime calc error prints to stderr and falls back (0, or `false` for a guard).

## Execution

The whole tree expands first (depth-first), then colors/blocks are painted, then Op leaves run in tree order.
Constant axes and block dimensions raise the algorithm's minimum dimensionality.
Infinite recursion is caught: regions deeper than 1000 are painted magenta, with one error logged per run.
