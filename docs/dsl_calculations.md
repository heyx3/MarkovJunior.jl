# Calculator Expressions

Expressions are always `Bool`, `Int`, or `Float64`, and follow Julia's typing rules (`7 / 2` is `3.5` but `7 ÷ 2` is `3`).

You have access to standard math, bitwise, boolean ops (`+`, `/`, `&`, `!`, etc).
You also have many standard math functions like `min`, `clamp`, `lerp`, `log`.
See the full table below.

Specific colors are represented by their integer values (e.g. black is 0),
  but you can also refer to them with their char (`'b'` is equivalent to `0`).
Grid axes are similarly represented by integer values (where X is 1),
  but you can also use the four special constants `x`, `y`, `z`, `w`.

You have access to the following special built-in values almost everywhere:

* `size`: the resolution of the current grid, as an array (see below for how to use arrays).
* `area`: how many pixels/voxels are in the grid. Equivalent to `size_prod()`.
* `seed`: a random non-negative Int, picked at the start of the algorithm run.
It's mainly for noise, like `perlin(seed, x / 8, y / 8)`,
though you could also use it to fix a random axis `((seed%3)+1)`.
* `ncolors`: the number of colors in the palette,
for example pick a random color with `(1:ncolors)-1`.
* `cell_at(x, y, ...)` reads the color at the given grid cell (1-based coordinates as always).
If the coordinate is outside the grid, returns -1 or whatever default value you provide
(e.g. `cell_at(-1, -5, 'b')` on a 2D grid returns 0).
* `region_min`: the first cell of the current area of the grid being operated on, as an array.
  It's the origin (all 1's) unless you're [in a region](dsl.md#within_regions).

Array inputs (such as `size`) are accessed with [a suite of array-querying functions](#arrays).

Branching can be done with ternary (`a ? b : c`), conditionals (`if a b else c end`),
  and switch (`switch(x, 1=>0.5, 'b'=>1.5, 2.5)` -- last argument is the default fallback).

You can grab a random value with the inclusive range `a:b`,
  which is an integer range when *both* ends are integers, otherwise it's a continuous float range.
The ends don't have to be in order.
You can similarly represent a random boolean as `true:false` or `false:true`.
To bias the distribution, use an exponent curve `curve(a:b, p)`.
Values above 1 push towards `a` while values near 0 push towards `b`.

You can define your own functions (consts, parameters) with [`@calc`](dsl_md#calc).
Depending on where the expression is used, other values/functions may be provided.

If a calculation fails while running, the error is logged and a suitable fallback value is used instead.

## Table of Basics

Note that Julia editors like VSCode have shorthand for odd symbols, like `\div` for `÷`,
  however there is almost always an ASCII equivalent -- for `n÷d` it's `div(n, d)`.

| | |
|---|---|
| Arithmetic | `+ - * / ^`, `÷` (or `div`), `%` (or `rem`), `mod`, `fld`, `cld`, `abs`, `sign`, `min`, `max`, `clamp(x, lo, hi)` |
| Constants | `pi` (or `π`), `ℯ` (or `exp(1)` give or take float error), `Inf`, `true`, `false` |
| Aggregates | These take any number of arguments and combine them into one: `min`, `max`, `sum`, `prod`, `average`, `median`, `std` (standard deviation; needs at least 2), `spread` (`max - min`), `hypot` (the square root of the sum of squares, e.g. a distance), and `argmin`/`argmax` (the position of the first smallest/largest argument, starting from 1). Some of these functions always output a float value: `average`, `median`, `std`, and `hypot`. For processing an array variable (like the grid resolution `size`), use its [query functions](#arrays) instead. |
| Weighted average | `weighted_average(w1 => v1, w2 => v2, ...)` randomly returns one of the values, using the keys for weighting. It always returns a `Float64`. The weights must not add up to 0. |
| Blending | `smoothmin(k, a, b, ...)` and `smoothmax(k, a, b, ...)` are like `min` and `max`, but values within `k` of each other will blend smoothly instead of meeting at a sharp crease (handy for combining noise or distance fields). Values further apart than `k` are unaffected, and `k = 0` acts like a plain `min`/`max`. Always `Float64`. More than two values are blended one at a time from left to right (`smoothmin(k, a, b, c)` is `smoothmin(k, smoothmin(k, a, b), c)`), so when several values are close together their pull adds up, and their order can make a small difference. |
| Interpolation | `lerp(a, b, t)`, `inv_lerp(a, b, x)` |
| Rounding | `floor`, `ceil`, `round`, `trunc` (Put `Int` as the first argument to also cast -- `floor(Int, x)`) |
| Conversion | `Int`, `Float64`, `float`, `iseven`, `isodd` |
| Powers and logs | `sqrt` (or `√`), `exp`, `exp2`, `log` (or `log(base, x)`), `log2`, `log10` |
| Trigonometry | `sin`, `cos`, `tan` (in degrees), and `sinT(t)`/`cosT(t)` which take a number of full turns, so they repeat every 1 (handy with time or a `lerp` `t`) |
| Logic | `!`, `&&`, `\|\|`, `a ? b : c` (or `if`/`else`), and comparisons `== != < <= > >=` (also `≠ ≤ ≥`). These can be chained like `0 < x <= 10`. `count(a, b, ...)` gives how many arguments are `true`, and `any(a, b, ...)`/`all(a, b, ...)` check whether any/all of them are; unlike `&&` and `\|\|` they evaluate every argument, which must all be `Bool`. |
| Switch | `switch(value, key => result, ..., default)` gives the result of the first key equal to `value`, or `default` if none are. Keys can be any expression, not just constants. Only the matching result is evaluated |
| Gradient | `snap_gradient(t, first_value, stop1 => value1, ...)`: Returns the last value for which `t` is >= its key. If `t` is smaller than all keys, it returns the `first_value` instead. This is often used to make a gradient of output colors, like `snap_gradient(pos(x)/size(x), 'b', 0.2 => 'g', 0.8 => 'w')` is black below 0.2, gray from 0.2 to 0.8, and white from 0.8 up. |
| Bitwise | `&`, `\|`, `xor` (or `⊻`), `~`, `<<`, `>>`, `>>>`, on `Int`s (or on `Bool`s, as logic without short-circuiting) |
| Randomness | `a:b` is a uniform-random range (continuous float, unless both sides are integers in which case it's an integer range); `curve(a:b, p)` applies an exponent `p` to the distribution (p>1 pushes towards `a`; p<1 pushes towards `b`); `weighted_random(w1 => v1, w2 => v2, ...)` picks a random value given keyed weights >=0 which sum to >0. |
| Noise | `perlin(seed, x, ...)`: Perlin noise from 0 to 1 (averaging 0.5), in as many dimensions as you give coordinates. I recommend literally passing `seed` as the seed -- it's a constant int across one algorithm run -- but you may pass any integer you want. |
| MarkovJunior data | [See below](#markovjunior-built-ins). |

The trigonometry functions are accurate for any angle, and exact at every quarter turn
  (e.g. `sin(180)` and `cosT(0.25)` are exactly 0).
Other trigonometry, like `asin` or `atan`, isn't available yet as it's not easy to implement deterministically.

## MarkovJunior built-ins

Virtually every expression across every algorithm can reference the below:

* `size`: the resolution of the current grid, as an array (see below).
  A few places give a different size instead, such as `@split` giving the current region's size.
* `area`: how many pixels/voxels are being worked on.
  Usually that's `size_prod()`, but inside [`@within_regions`](dsl.md#within_regions)
    it only counts the region's own cells, not the dummy cells filling out its bounding box.
* `ndims`: the number of dimensions, i.e. `size_len()`.
* `seed`: a random non-negative `Int` picked at the start of the run.
  It's mainly for noise, e.g. `perlin(seed, x / 8, y / 8)`,
    though you could also use it to fix a random axis (`(seed%3)+1`).
* `ncolors`: the number of colors in the palette, so valid colors range from 0 to `ncolors - 1`.
* `cell_at(x, y, ...)`: the color of the current grid's cell at the given pixel coordinates (starting at 1),
    or -1 if it's outside the current grid.
  Pass one more argument to use as the outside value instead, e.g. `cell_at(1, 1, 'b')` on a 2D grid.
  It reads the grid as it is when the calculation runs.
* `region_min`: where the current region's bounding box starts within the current grid, as an array.
  It's all 1's except inside a region, such as in [`@within_regions`](dsl.md#within_regions),
    where a clipped border means the region doesn't always start at `1 + border`.
* User functions (`@calc`) can't reuse the name of a function like `cell_at` that Ops provide.

Many places that take a calc expression also offer more inputs specific to that context.

## Arrays

For a given array input, there is a group of functions used to query it.
Using `size` as an example, here are the functions you may call to query the array:

* `size(i)` retrieves the `i`th component. Feel free to use the axis names `x`, `y`, `z`, `w`.
* `size_len()` retrieves the number of elements.
  In the specific case of `size` you can instead use the constant `ndims`.
* `size_min()`/`size_max()` and `size_min_axis()`/`size_max_axis()` get the smallest/largest element, or its index, respectively.
* `size_sum()`, `size_prod()`, `size_average()`, and `size_median()`, calculate a value based on every element in `size`.
  In the specific case of `size` you can use the constant `area` in place of `size_prod()`.
