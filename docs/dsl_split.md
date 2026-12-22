# `@split`


The syntax is `@split [inherit_biases] begin ... end`.
Inside the block are a set of rules.
Each rule describes how a specific node may paint its area or break down into smaller nodes:
  `Node => production`.

Like other Ops, `@split` supports [calculator expressions](dsl.md#calculations) --
  random ranges, region size queries (`size(x)`, `size_max_axis()`, `size_average()`), etc.
In some places (mentioned below) you can surround a whole expression with `each(...)`,
  to force it to be recomputed each time it's needed.
Special calculator values are as follows:

* The `size` operations, normally telling you the resolution of the grid,
  now tell you the resolution of the current region within the grammar
  (and `area` is the region's cell count).
  * A new array `grid_size` tells you about the resolution of the entire grid.
* `region_min` is the coordinate of the current region's min pixel, as an array.
* The `cell_at` function, normally reading the pixel at a grid coordinate,
  now reads the pixel at a *region* coordinate -- so `cell_at(1, 1)` is the min region corner
  and "out-of-bounds" values like `cell_at(0, 0)` may actually be within the grid!
  * A new function `grid_cell_at` reads pixels relative to the entire grid space.
  * Because grammar nodes are fully expanded before any pixel changes happen,
  these calls almost always read the original pixel values of the grid.
  The exception is when running Ops within a region.
* `depth` counts how many rules led to the current box (starting at 0 for `ROOT`).

## Rule syntax

The root node of the grid has the special name `ROOT`, and there must be at least one rule for it.

Each kind of node can have *several* rule options, which are chosen randomly.
The random choice can be weighted by adding `*n` or `/n` to the left side of a rule,
  for example `Node *3 => production` makes that production rule 3x as likely as its competitors.
Infinitely-large weights `*Inf` and `/0` are interpreted as mandatory -- always used if possible.
Infinitely-small weights `/Inf` and `*0` are interpreted as fallback -- only used if all others are impossible.
The math for infinite weights can break when other weights are absurdly large, like `*1e300`,
  so those kinds of weights cause a parsing error.

Rules can be conditional on a "guard", for example `Node(size(x) > 5) => production`
  only applies to areas that are more than 5 pixels wide on the X axis.
A guard comes before a weight, e.g. `Node(size(x) > 5) *3 => production`.

If no options fit a particular region, it's left alone (a.k.a. the `_` production rule).

## Production rules

The simplest rule is to replace a node with another node: `X => Y`.
This is pointless on its own, but makes sense when it's only one option among several for node `X`.
You can also make a fractal grammar by redirecting nodes to `ROOT`!

The next simplest rules are those which directly write to their region's pixels:

* The underscore leaves a region unchanged: `WIPArea => _`.
* A color character is used to fill the region: `Ground => 'N'`.
* A hard-coded block of pixels is spread across the region using Nearest sampling, with support for sets (random selection) and underscore:
````julia
GroundLevel => [
    # Stone below.
    S S S
    # Dirt above the stone.
    N N N
    # Grass/leaves on top.
    G {GL} G
]
````
* An Op can do arbitrary complex operations in the region. If you want outside biases to pass through to these ops,
  add `inherit_biases` to the grammar like `@split inherit_biases begin ... end`.
````julia
Maze => @sequence begin
    @rewrite 1 b => w
    @rewrite wbb => wgw
    @rewrite g => w
end
````

The remaining rules divide their region into smaller nodes in various ways, listed below.

> *The Underscore `_` is actually a built-in node name, so you can use it directly inside rules as a child node!*

> *Lists, such as `mirror()` axes, `inset()` amounts, and `place()` box values,*
> *can be written with brackets or parentheses: `[x, -y]` and `(x, -y)` are the same.*
> *However a paren-list of one element needs an extra comma at the end, `(2, )`,*
> *because `(2)` parses as just the number 2.*

### `slice()`

`slice(axis, children...)` slices a region along one axis into a specific sequence of children.

Each child may set a specific size along that axis `ChildA{3}`, or a size expression `ChildB{2:5}`.
Extra space left over is distributed among all children
  (unless there are weighted-size children; see next section).

If a child would have size <= 0 it is skipped,
  however if *all* children have size <= 0 then the production rule is not used.
Similarly if the children would be too large to fit the region, then the production rule is not used.

#### Weighted Size

Children may have a weight instead of an explicit size.
These children are sized dynamically after the others are accounted for.
When these children exist, no extra space is ever given to the other explicitly-sized children --
  instead if there is too much space to even fit the weighted children, the production rule is not used.

For example `slice(x, ChildA{3}, ChildB{w=0:4, max=10}, ChildC{len/6}, ChildD{w=1, min=3})`
  will use 3 pixels for A, 1/6 the region width for child C,
  then distribute the remaining width between B and D based on their relative weights.
Child D will be given at least 3 pixels; Child B will take no more than 10.
If there is not enough horizontal space to give Child D at least 3 pixels, this production rule is not used.
If all weighted children have a `max` and there is leftover space after maxing them all out,
  this production rule is not used.

If a child has no size at all, it implicitly has a weighted size of 1.

Note that if explicit children alread take the whole space,
  then weighted children get size 0 and are skipped.
This can also happen if the child has weight <=0.

If a child has weight<=0 but also a `min`, then it will get exactly the `min` in most cases.
If leftover space is available after everything else,
  those weight<=0 children all take it in equal portions.

### `repeat()`

`repeat(axis, Child{size})` splits along an axis and fits as many copies of `Child` as possible.
If the region isn't big enough to fit even a single child, this production rule is not used.

If you want each child to have a different size, use `each`: `repeat(z, Story{each(3:6)})`.
If you just do `repeat(z, Story{3:6})` then a single randomized size is reused for *all* children!

You can provide a second "separator" node that sits in-between each pair of children:
  `repeat(x, Room{6}, Wall{each(1:3)})`.

Often a bit of extra space is left over, not enough for another child,
  and you can control where it goes by adding `leftover=mode`.
The following modes are available:

* `stretch` **(the default)**: extra space is distributed to child nodes.
* `spread`: extra space is distributed to the separators (make sure to provide a separator!)
* `before(Symbol)`, `after(Symbol)`, and `around(Symbol)`:
  the space is given to one extra child node at the region start, end, or both.

### `inset()`

`inset(amount, Core, Shell)` splits the region into a Shell of pixel thickness `amount`,
  and a Core inside it.
If the shell is too large (the core would be empty), this rule is not available to this region.

The inset `amount` can be one value (used for every axis),
  or a list of amounts per-axis (`[1, 0]` insets along X but not along Y).

If using one amount, you can wrap it in `each(...)` to force it to be re-evaluated for every axis.
E.g. `inset(1:3, ...)` will pick a random value from 1-3 and then inset every axis by that single amount,
  while `inset(each(1:3), ...)` will pick a different inset amount between 1 and 3 for each axis.

You can also write one amount using the special per-axis variable `len`; for example
  `inset(len/3, Core, Shell)` will put Core in the inner third of the region along every axis.

Missing axes implicitly use 0, meaning a 2D inset on a 3D grid does not have shells on the Z faces.

The shell is divided into one node per face, for example a 2D `inset` has up to four shell nodes.
Shell priority goes to the lowest axes, meaning the X faces are largest and in 3D the Z faces are smallest.
You can change the shell node for specific faces by appending them to the end of the rule:
  `inset(1, Inside, Walls,   -z => Ground, z => Roof)`.

If using different inset amounts per-axis, you can go further and provide different values
  for each side of an axis: `[low, high]`.
For example `inset([1, [0, 2]], Core, Shell)` has 1-pixel shell on the sides, no shell on bottom,
  and 2-pixel shell on top.

### `place()`
  
`place(box, Inner, Outer)` is very similar to `inset`, adding a box within the region
  and assigning a different node to the shell around it.
However the box is placed using explicit coordinates, with the same syntax as [`@fill`](#fill).

````julia
# Place a house along the top of the area, surrounded by Yard:
place(uv(center=[0.2:0.8, 1], size=0.4),
      House, Yard)

# Place a square room that takes up most of the space, walled in:
place(pixel(min=2, size=size_min() - 2),
      Room, Wall)
````

The box's edges are rounded to the nearest pixel and clamped to the legal space.
If that leaves it empty, this rule is not available to this region.

A quick refresher on how the fill box syntax works:
* In `uv` space, values go from 0 (this region's low edge) to 1 (its high edge).
* In `pixel` space, values go from 1 to `len` (or for any specific axis `a`, `size(a)`).
* The box is defined with any pair of parameters `min`, `max`, `center`, and `size`.
* A parameter's value can be one number, shared for every axis (using `each(...)` to recompute it per-axis),
  or a list of per-axis expressions.
  * You can use the special per-axis variables `len`, `center`, and `texel`, in which case the expression is implicitly `each(...)`.
* If the box is lower-dimensional than the actual grid, it stretches all the way across those extra axes.

### `mirror()`

`mirror(axes, Source[, layout])` splits the region in half along each named axis,
  uses `Source` in the half-region, then flips the results into the other half.

`axes` is either a lone axis (`x`, `3`, etc.) or a list of them (`[x, z]`).
Normally the min-half is used as the source, and max-half as the destination,
  but you can flip this by negating particular axes (`-x`).

If you only want to mirror the node layout rather than individual pixels, add `layout` to the end.
This produces a symmetric overall structure, but with unique details wherever you sample blocks or execute Ops.
Blocks themselves are not mirrored, so they introduce a fundamental asymmetry.
You can manually introduce boundaries where the layout stops being mirrored any deeper,
  by using a nested `@split` Op for that region.
