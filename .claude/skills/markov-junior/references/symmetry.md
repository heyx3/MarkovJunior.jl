# Multidimensional block symmetry

Applies to `@rewrite` rules written as multidimensional array literals (blocks), not to flat character strips.
Strip symmetry (`\[+x, Y, 4...]`) is covered in SKILL.md.

## The mental model

A block's orientation on the grid is a **selection process**:

1. Pick a grid axis and a sign (`+`/`-`) for the block's **first** axis to lie along.
2. Pick a *different* grid axis and sign for the block's **second** axis.
3. Repeat for the remaining block axes.

So a symmetry statement is just: *for each block axis, the list of grid axes/directions it may pick.*
Choices are resolved **in the order you write them**; any block axis you don't mention may take
whatever grid orientation is still available.

Because of that, most statements shrink a lot when the grid dimensionality is fixed.

```julia
# 2D block, only X may flip:
\[ x[ x ], y[ +y ] ]
# Same thing, assuming the grid is always 2D (X's options are whatever's left):
\[ y[ +y ] ]

# 3D block: rotate/flip horizontally, never touch the vertical:
\[ x[x, y], y[x, y], z[ +z ] ]
# Same thing, assuming a 3D grid:
\[ z[+z] ]
```

Ellipsis works here too:

```julia
\[
    # Block's Y axis can face anywhere except the grid's Y axis.
    y[ x, z... ]
]
```

> **You must put commas between elements of a symmetry statement.**
> Without them the Julia parser fails in a way that can't be rethrown as a clear error.

## Grouping axes

Group related axes in a tuple and list explicit permutations, also as tuples.
This lets you express constraints that per-axis lists can't.

```julia
# Block X and Y rotate amongst themselves, never flip:
\[ (x, y)[ (+x, +y), (+y, -x), (-x, -y), (-y, +x) ] ]

# Either X flips, or the whole block reorients onto the grid's WZ plane:
\[ (x, y)[ (x, +y), (z, w), (w, z) ] ]

# 3D block, only full inversion allowed:
\[ (x, y, z)[ (+x, +y, +z), (-x, -y, -z) ] ]
```

## Forbidding flips: `{axes...}`

`{...}` forbids a *set* of block axes from containing a flip, wherever those axes end up.

```julia
\[ {x, y} ]   # a 2D block may orient anywhere in the grid, but only via rotation
```

Combined example — a 3D rule in a 4D grid whose first axis is Time.
It may rotate freely in space, never flip, and no axis may point along Time:

```julia
[ a b c
  d e f ;;;
  g h i
  j k l
] => [
  c b a
  d e f ;;;
  g h i
  j k l
] \[
    {x, y, z},
    x[ y, z, w ],
    y[ 2, 3, 4 ],
    z[ 2, z, 4 ],
]
```

(Letters and numbers are interchangeable, as the `y`/`z` lines above show.)

## Permutation macros — not implemented

`docs/dsl.md` (*Symmetry macros*) documents two shorthands that expand into permutation lists:

* `@rotations(axes...)` — all rotation permutations of two or more axes.
* `@inversions(axes...)` — permutations where one or more of the listed axes flip.

**Neither exists in `src/`.** Using one fails with a misleading
`Expected a tuple of grid axes` inside the symmetry statement, not an "unsupported" message.

Write the permutations out by hand instead:

```julia
# instead of  \[ (x, y)[ @rotations(x, y) ] ]
\[ (x, y)[ (+x, +y), (+y, -x), (-x, -y), (-y, +x) ] ]

# instead of  \[ (x, y)[ (+y, +z), @inversions(y, z) ] ]
\[ (x, y)[ (+y, +z), (-y, +z), (+y, -z), (-y, -z) ] ]
```
