# `@within_regions`: run Ops inside each connected region

Full docs: `docs/dsl.md` (*`@within_regions`*). Implementation details are in the docstrings of `src/op_within_regions.jl`.

`@within_regions [threshold] [inherit_biases] [border(N)] [along(axes...)] begin ... end [bias]`
(or a single `colors => @op` rule in place of the block)

```julia
@within_regions 3 border(2) along(x, y) begin
    gT => @sequence begin             # each connected region of g/T cells; one Op per rule
        @fill 'Y' uv(center=0.5, size=texel)
        @rewrite (area/20) g => N     # `area` = the region's own cell count
    end
    R => @rewrite R => B
end field(-O)                         # biases pick which regions run (up to the threshold)
```

## Rules

* Each rule is `colors => ONE Op`; use `@sequence begin ... end` for several. A block of Ops as a rule body
  is a parse error.
* A rule can mask foreign cells with a color: `BY(w) => ...` (default mask color is black); see *Regions* below.
* Rules may share colors, but each needs >= 1 color no other rule has (parse error otherwise).

## Regions

* A region is a connected component of cells whose colors are all in one rule, connected along each axis
  (or only the `along(...)` axes), never diagonally. They're found **once, at the start**.
* Where rules share colors, earlier rules claim contested cells first. Leftover groups made only of shared colors go to
  a random one of the rules sharing them (e.g. a pure-Yellow blob with rules `BY` and `RY`).
  Regions are listed in discovery order (by rule, then the shared-color groups), which can shift when you edit the rules.

## Running a region

* The Op runs like `@within_box` on the region's bounding box grown by `border(N)` (default 1; clipped to the grid;
  it grows along every axis regardless of `along`). The border cells keep their real colors.
* Cells inside that box that aren't part of the region are "external". Those sharing the rule's colors (e.g. another
  region sitting inside a concave one's box, even within the border) are replaced with the rule's mask color so the
  Op doesn't waste time on them. The Op may read and even write other external cells, but all external writes are
  reverted afterwards, so only the region's own cells can change.
* In the Op, `area` is the region's cell count, while `size`/`size_prod()` describe the box including its border.
* No reallocating Ops (`@upscale`, `@downscale`) inside.

## Choosing regions

* The threshold limits how many regions run (omitted = all of them).
* Without biases, regions run in random order. With biases, the most desirable region goes next (ties random),
  rescored before every pick, so `live` biases react. A region the biases forbid is skipped; when every remaining one is
  forbidden, the Op stops. Biases see each region (not its border) as a mask of cells.
* The Op's own and inherited biases only choose regions, unless `inherit_biases` is given, in which case they also
  apply to the Ops inside.
