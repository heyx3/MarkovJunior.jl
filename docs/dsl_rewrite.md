# `@rewrite`

The full-detail doc on the `@rewrite` Op.

## Rules

The format of a single rewrite rule is `source => dest [modifiers]`,
  where both `source` and `dest` are an ordered list of color characters.
These lists represent a strip of pixels on the grid;
  the algorithm finds instances of `source` and potentially replaces them with `dest`.

The different modifiers are explained in detail below, but here is a quick reference in the same order they must appear in:
  * The *mask* `%X` randomly forbids a specific amount of the grid from matching the first pixel of this rule,
for example `%0.75` will randomly pick about one-fourth of the grid's pixels to not have the rule start there.
You can also provide a randomized range in parentheses, like `%(0.5:0.9)`.
Importantly, **all** rules in a single `@rewrite` op will use the same grid mask,
for example a rule with `%0.2` covers a strict subset of the area affected by a rule with `%0.5`.
  * The *weight* `*X` and `/X` change the chance of this rule being applied, relative to the others.
For example `*2` makes the rule twice as likely to be chosen.
  * The *symmetry* `\[ ... ]` lists the axes and directions this strip can run along:
`\[ x,  -y ]` can run along -X, +X, and -Y.
Add an ellipsis to allow every symmetry past a certain dimension, e.g. `W...` 
  allows the rule to face down any axis from W up to infinity.

Each color list is a string of color chars, e.g. `RGB` means "Red then Green then Blue".
Source and destination strings must describe the same number of pixels,
  so `RGB => wbgY` would throw an error.

You may provide a set of colors for a single source pixel,
  e.g. `RG[Bb]` means "Red then Green then (Blue or black)".
In this case you may make a corresponding list in the destination pixel, e.g.
  `RG[Bb] => RG[Yw]` means to replace the strip with "Red then Green then (Yellow if we were Blue; white if we were black)".
Destination color sets must have as many elements as their corresponding source.

You can use underscores, as a wildcard for source pixels and as "leave unchanged" for dest pixels.
For example, the rule `R_[Bb] => BY_` means to find a strip of "Red then anything then (Blue or black)",
  and replace with "Blue then Yellow then (whatever was there already)".

Destination colors can take randomly from a set, by enclosing their options with braces:
  `RGB => RG{wb}` turns Blue into either white or black.

Finally, destination colors can take specific colors from their source by index:
  `R_R => RR[2]` moves any color sandwiched between Reds to their edges.

## Multiple rules

You can provide a group of rewrite rules in a `begin ... end` block, for example:

````julia
@rewrite begin
    # All Red pixels become either Green or white.
    R => G
    R => w
    # All Yellow-Black pairs turn the black into white or Green.
    Yb => _[wG]
end
````

By default all individual matches have the same chance of being chosen.
Another way of saying this is that each rule is weighted by
  the number of matches it currently has.
To change how rules are weighted against each other,
  see [Priority](#priorities) and [Bias and weights](#bias-and-weights) below.

## Priority

In a block with multiple rules, you can change which rules are considered first.
This is called the Priority, and it has higher precedence than other things which influence rules
  (e.g. biases and weights).
In fact, weights are completely ignored under certain Priorities!

To select a Priority `x`, add it to the rules block (conventionally at the top) with `PRIORITIZE(x)`.
Priorities may have extra arguments, e.g. `PRIORITIZE(x, 1, "hello")`,
  but none of the built-in ones actually use this feature.

* `PRIORITIZE(everything)` : **The default priority**.
Each potential rule application has the same chance of being selected,
   at least before weights and biases are applied.
So if rule A has 100 possible applications and rule B has only one,
  then rule A is 100x more likely to be chosen than B.
If rule B has `*2` weighting, then A drops to 50x more likely.
* `PRIORITIZE(fair)` : Every rule has the same chance of being picked,
  at least before weights and biases are applied.
This means that a rule with 200 possible applications and one with 2 possible applications
  would have the same odds of being chosen.
* `PRIORITIZE(earliest)` : Always choose the first rule that has at least one possible application.
Rule weights are ignored under this Priority.
* `PRIORITIZE(latest)` : Opposite of `earliest`, always choose the last rule that has at least one possible application.
Rule weights are ignored under this Priority.
* `PRIORITIZE(common)` : Always choose the rule with the most potential applications.
The counts for each rule are scaled by that rule's weight.
This is similar to the default `everything` behavior, except it *always* chooses the most popular rule.
* `PRIORITIZE(rare)` : Always choose the rule with the fewest potential applications.
The counts for each rule are scaled by that rule's weight.

To define your own priorities, define a new `AbstractMarkovRewitePriority`
  and implement the interface described in its doc-string.
Custom priorities can take extra arguments with the syntax `PRIORITIZE(my_priority, ...)`.
They can also force the rewrite op to end immediately,
  by rule an invalid rule index or a rule that doesn't match anywhere.

## Threshold

By default `@rewrite` will apply its rules forever -- until there are no matches left.
However you can provide a *threshold* as the first argument, to limit this.

The threshold is a [calculation](#calculations), evaluated each time the Op starts,
  then rounded to the nearest integer.
A threshold of 0 or less means the Op does nothing (write e.g. `max(1, size_prod()/100)` if you need at least 1).
Besides the usual math, it can use:
* `size`: the size of the grid, as an array.
  For example `size_prod()` is its total number of pixels/voxels, `size_average()` is its average length along each axis,
    and `size(1)` (or `size(x)`) is its length along the x axis (see [the array functions](#calculations)).
* `area`: the number of pixels/voxels being worked on.
  That's usually the same as `size_prod()`, but inside [`@within_regions`](#within_regions)
    it only counts the region's own cells, not the dummy cells filling out its bounding box.
* The algorithm's [`@calc`](#calc) functions.

````julia
@rewrite 10 R=>G                       # A hard-coded number of matches
@rewrite (size_prod()/10) R=>G                # Relative to the grid's size
@rewrite (0.5*size_average()) R=>G
@rewrite (size_prod()/100):20 R=>G            # A random value; mixing Int and Float gives a Float range
@rewrite (clamp(area ÷ 50, 2, 8)) R=>G # Anything else
@rewrite n_paths() R=>G                # A `@calc` function
@rewrite threshold(n_paths()) R=>G     # The same, explicitly marked as the threshold
````

Like any macro argument, a threshold containing spaces must be **in parentheses** if using the simpler macro syntax.

When there are two arguments, the first is taken to be the rules if it looks like rules
  (a `src => dest` rule or a `begin` block), and otherwise the threshold.
Wrapping a threshold in `threshold(...)` removes any doubt; printed algorithms always do this.

If the threshold fails while running (e.g. calling a `@calc` function that doesn't exist, or giving `true`),
  an error is printed to `stderr` and it's treated as 1.

## Symmetry

By default each rule can be applied along any grid axis, and in either direction
  (`+` meaning the first pixel of the rule is at the min end of the strip; `-` meaning it's at the max end).
To change this, add the following modifier to the end of the rule: `\[ axis1, axis2, -(axis3)... ]`,
  naming each matchable axis (using `x`/`y`/`z`/`w` and `1`/`2`/... interchangeably),
  and optionally a single direction with `+(a)` or `-(a)`.

Due to limitations of Julia's parser, parentheses are **required** when giving a direction for a numeric dimension,
  e.g. `+(2)` vs `+y`.
Otherwise `+2` is parsed as just `2` and permits either direction!

Some examples:

````julia
# Single-rule example
@rewrite RR => Yb  \[-x, Y]  # Only allowed to face -x, -Y, +Y

# Multi-rule example
@rewrite begin
    RR => YY            # May run along any orthogonal direction
    RR => Tb \[+(3)...] # Only able to point upward in the third, fourth, etc axes
    RG => GR \[x, Y]    # Runs along any 2D direction, but e.g. on 3D grids it cannot point along the Z
end
````

Symmetry axes put a lower-bound on the grid's dimensionality.
For example, if you mention a Z axis in any rule's symmetry
  then the whole algorithm cannot run on a 1D or 2D grid.

This modifier must be written **after** the [weight modifier](#bias-and-weights) (see below).

Note that symmetries are automatically restricted to prevent redundant matches.
In particular:
  * If the rewrite rule is a single pixel it will always be given the symmetry `\[ +(x) ]` --
  any symmetry statement you provide is ignored.
  * If the rewrite rule is symmetric along the strip in both source and destination
  (meaning symmetries `-a` and `+a` are equivalent), then all symmetries are converted to the positive direction --
  `\[ -x, y ]` becomes `\[ +x, +y ]`.

## Bias and Weights

As mentioned before, a `@rewrite` with multiple rules will normally choose what to do with uniform randomness.
You can change this behavior by adding weights to each rule,
  and/or a "bias" section to the end of the statement (as either a single expression or a block):

````julia
# A single bias term:
@rewrite R=>G   field(R->Y & B)

# Weighted rules, no bias term:
@rewrite begin
    R => G  *2   # Weight of 2, twice as common
    Y => B       # Default weight of 1
    B => Y  /2   # Half as common; could also write *0.5
end

# Several bias terms:
@rewrite R=>G  begin
    field(R->Y & B)
    field(G->R, live)
end
````

The various biases are described [in the companion doc](dsl_biases.md).

## Weighted rules

When a `@rewrite` has multiple rules to choose from, then by default each has a weight of 1.
You can change this weight to any positive value.
For example if a weight was changed to `0.2` then it's one-fifth as likely to be chosen
  than under a uniform weighting.

Weights are stated as a multiplication or division right after the rule,
  and only allowed in blocks (since weight has no effect on a single rule anyway):

````julia
@rewrite begin
    # Usually replace G with Y, sometimes replace it with R
    G => Y  *3
    G => R
end
````

Weight modifiers must be specified after the mask (e.g. `%0.5  *3`)
  and before the [symmetry modifier](#symmetry) (e.g. `*3  \[ -x ]`).

## Multidimensional matches

A tweak to the syntax for rewrite rules allows you to match *blocks* of pixels -- 2D, 3D, and more!
Instead of a flat string of characters like `a[bc]d_e[fgh]`, use Julia's multidimensional arrays, e.g.

````julia
# A 2D block rule:
[ a b c
  d e f
] => [
  b a f
  e d c
]

# A 3D block rule, using the usual rewrite tricks:
[ a   [ab]    c
  d    e      f ;;;
  g    h      i
  j    k      l
] => [
  c    _      a
  d    e      f ;;;
  g [2, 1, 1] i  # Now taking by index requires 3 indices -- X, Y, Z!
  j  {jkl}    l
]

# A 4D block rule, with modifiers:
[ a b c
  d e f ;;;
  g h i
  j k l ;;;;
  m n o
  p q r ;;;
  s t u
  v w x
] => [
  c b a
  e d f ;;;
  g g i
  l k l ;;;;
  m n o
  p q r ;;;
  s t u
  v w x
]  *2  \[
    # Symmetry is now per-block-axis; read the section about it further below.

    #   Horizontal (X and Y) axes of the block must stay horizontal,
    #     but can rotate and flip amongst each other.
    x[ x, y ],
    y[ x, y ],

    #   Z axis of the block must stay pointed upwards.
    z[ +Z ]

    #   Fourth axis of the block must stay along the fourth axis of the grid,
    #      but may flip backwards along it.
   # w[ W ]
    # Does not actually need to be written because it's implicitly the only choice left for a 4D grid.
]
````

> *If you're familiar with Julia, be aware that we flip the first two array axes internally.*
> *Mathematicians think in terms of Row->Column, but we think about X->Y, so for us Column should be the first axis.*

Blocks can have fewer dimensions than the grid itself, but not more.
For example a 3D block can be used on a 4D grid but not a 2D grid.

## Multidimensional symmetry

By default, like with normal rewrite rules, blocks can be oriented any which way.
This gets very complicated as you go beyond 2D, but there is a simple way to think about it:
  a block's orientation on the grid is merely a process of selection.

1. Pick a grid axis and sign (towards + or towards -), for the first block axis to orient along.
2. Pick a *different* grid axis and a sign, for the second block axis to orient along.
3. Repeat for the other block axes.

This simple model leads to a surprisingly simple description of multidimensional symmetries:
For each block axis, provide an explicit list of the axes/directions it may choose to orient along.
The axis choices are made in the order you write,
  and afterwards any unmentioned block axes can choose any available grid orientation.

Here are examples of block symmetry modifiers:

````julia
# For a 2D block that only allows flipping of the X axis:
\[   x[ x ], y[ +y ]   ]
# If we assume the grid is always 2D, it can be simplified:
\[   y[ +y ]   ]

# For a 3D block that allows horizontal rotation/flips but no messing with the vertical:
\[ x[x, y], y[x, y], z[ +z ] ]
# Again, If we assume the grid is always 3D then it shortens a lot:
\[z[+z]]
````

> **NOTE**: *you must add commas between the elements of a symmetry statement!*
> *Otherwise the parser will break and throw a strange parsing error,*
> * which is hard for us to catch and rethrow more clearly.*

As with the simpler "strip" rewrite rules, you can use `a...`
  to indicate matching with any extra dimensions starting at `a`.

````julia
\[
    # Block's Y axis can face anywhere but the grid's Y axis.
    y[ x, z... ]
]
````

### Grouping axes

When two or more axes have a close relationship, you may group them together
  and provide explicit permutations as tuples.
For example, this permits the block X and Y axes to rotate amongst themselves but never flip.

````julia
\[  (x, y)[ (+x, +y), (+y, -x), (-x, -y), (-y, +x) ]  ]
````

> *This use-case actually has its own macro, `\[  (x, y)[ @rotations(x, y) ]  ]`.*
> *The macro can be used with any number of axes too!*

This next example either allows the block's X to flip,
  or for the whole block to reorient along the grid's WZ plane.

````julia
\[
    (x, y)[ (x, +y), (z, w), (w, z) ]
]
````

Here is a 3D block symmetry that only allows full inversion of the block:

````julia
\[
    (x, y, z)[ (+x, +y, +z), (-x, -y, -z) ]
]
````

### No-flipping axes

One last feature is the ability to forbid sets of block axes from containing a flip,
  no matter where they end up, with the syntax `{axes...}`.
For example if a 2D block should be able to orient anywhere in a grid but only through rotations,
  you can write `\[ {x,y} ]`.

Suppose we're generating a 4D grid where the first axis is meant to be Time.
The below 3D rewrite rule can be rotated any way in space --
  not flipped, and none of its axes are allowed to stretch through Time.
````julia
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
````

#### Symmetry macros

To simplify the most common use-cases, some macros are provided that inject permutations.

* `@rotations(axes...)` inserts the rotation permutations of two or more axes.
You can limit the first two axes to only rotate between themselves by doing `\[   (x, y)[ @rotations(x, y) ]   ]`.
You can limit the block axes `y`, `z`, and `w` to only rotate between three grid axes `x`, `y`, and `z`
  by doing `\[   (y, z, w)[ @rotations(x, y, z) ]     ]`.
* `@inversions(axes...)` inserts permutations where one or more axes flip.
For example `\[  (x, y)[ (+y, +z), @inversions(y, z) ]   ]` turns into
`\[   (x, y)[ (+y, +z), (-y, +z), (+y, -z), (-y, -z) ]   ]`.
