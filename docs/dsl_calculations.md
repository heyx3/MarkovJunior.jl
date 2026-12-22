# Calculator Expressions

First a high-level overview, then a full-detail version below.

Note that Julia editors like VSCode have shorthand for odd symbols, e.g. `\div[tab]` to make `÷`,
  however there is always an ASCII equivalent -- `n÷d == div(n, d)`.

## Overview

Expressions are always `Bool`, `Int64`, or `Float64`.
We follow Julia's typing rules (`7 / 2` is `3.5` but `7 ÷ 2` is `3`).
You can also use booleans in most places that take an int:
  array indexing, random ranges (`true:false` is a random bool), etc.

You have access to standard math/bool/bitwise ops and a wide variety
  of general and specialized math functions.

Available constants are `pi`, `exp(1)`, `Inf` (floating-point infinity),
  the first four axes `x==1` through `w==4`,
  and color char codes `'b'==0` through `'S'==15`.

Ubiquitous algorithm constants are `size` (array of grid resolution per-axis),
  `area` (total pixel count), `seed` (random non-negative int that's constant across one run),
  `ncolors` (16), `ndims` (grid dimensionality),
  `region_min` (array of the current grid view's first coordinate, usually all 1's),
  and `cell_at(x, y, ...)` (reads the grid color at a 1-based coordinate).

Arrays (like `size` mentioned above) come with a suite of functions,
  e.g. `size_prod()`, `size_max()`, `size(x)`, `size_min_axis()`.

Branching can be done with ternary (`a ? b : c`), conditionals (`if A b elseif C d else e end`),
  and switch (`switch(x, 1=>0.5, 'b'=>1.5, fallback)`).

Random values can be written with `a:b`, an inclusive range which is integer if *both* ends are integer
  (otherwise it's a continuous float).
To bias the distribution, supply a new median from 0 to 1 with `curve(a:b, m)`.
Weighted random choice can be done with `weighted_random(w1=>v1, ...)`.
Perlin noise can be done with `perlin(seed, x, y, ...)`.

You can define your own functions (consts, parameters) with [`@calc`](dsl.md#calc).
Depending on where the expression is used, other values/functions may be provided.

If a calculation fails while running, the error is logged and
  a suitable fallback value is used to keep the algorithm running.

## Full Spec

A calculator expression is a single statement;
  multiline syntax like `let` and `begin` blocks is not supported.

### Arithmetic

All values (ints, floats, bools) can use the basic math operators:

* `+`, `-`, `*`, `/`, `^` (exponentiation, not XOR)
* Integer division `div` (or `÷`)
* Remainder `rem` (or `%`), and modulo `mod`
  * You usually want to use `mod`, for example `mod(-1, 4) == 3`
  * It also works with floats: in general, `x == fld(x, n) * n  + mod(x, n)`
* One-based modulo `mod1(x, n) == mod(x-1, n) + 1`
  * Wraps around the range `1:n` rather than `0:(n-1)`
* `floor()`, `ceil()`, `round()`, `trunc()`
  * Put `Int` as the first argument to also cast, e.g. `floor(Int, x)`
* Rounded division, `fld(x, y)` (floored `x/y`) and `cld(x, y)` (ceiling `x/y`)
* `abs()`, `sign()`, `min()`, `max()`
* `clamp(x, lo, hi)`
* Convert to int/float with `Int(x)` and `Float(x)`
  * For the Julia developers, you can also use `Float64(x)`.
* `asint(f)` and `asfloat(i)` to reinterpret float bits as an integer and vice-versa.
  * If the value is already the desired type, it is passed through unchanged.
  * If the value is Bool, it is first cast to the opposite type.
* Powers and logs:
  * `sqrt` (or `√`)
  * `exp()` and `exp2()`
  * `log(x)`, `log(b, x)`, `log2(x)`, and `log10(x)`

Integers and bools both have access to bitwise operators:

* `&`, `|`, `~`
* `xor()` (or `⊻`)
  * Note that in Julia, `^` is exponentiation and not xor!
* `<<`, `>>`, `>>>`

You have a number of ways to produce bools:

* Comparisons `==`, `!=`, `<`, `<=`, `>`, `>=`
  * Alternative chars `≠`, `≤`, and `≥`
* Chained comparisons: `0 < x <= 10`
* `&&`/`all()`, and `||`/`any()`.
  * The operator versions are short-circuiting which can be used to improve performance.
* `!` to invert a bool.
* Bitwise operators, mentioned above, also work for bools.
* `count(a, b, ...)` returns how many of your bools are True.
* `iseven(i)` and `isodd(i)` tests integers, and floats with no fractional part.
  * Fractional values always return `false` for both functions.

You have a number of ways to make conditional statements on bools:

* Ternary `a ? b : c`
* Simple if statements: `if A b elseif C d else e end`
* Switch statement `switch(x, k1=>v1, k2=>v2, ..., fallback)`
  * Keys do not have to be constants; they can be expressions themselves.

### Constants

* `pi` (or `π`)
* `ℯ` (or `exp(1)` give or take float error)
* `Inf`
* `true` and `false`
* The four basic axes `x==1`, `y==2`, `z==3`, and `w==4`
* Character codes `'b'==0`, `'g'==1`, `'w'==2`, etc

### Aggregates

Functions which take any number of arguments and output one result: `f(x, y, z, ...)`.

Note that some of them always return as a float, however this usually doesn't matter
  since MarkovJunior will round+clamp+cast outputs as necessary.
It mainly matters when creating a random range, where one float value makes it a float range.
It's also worth thinking about when reading an [array element](#arrays)

* `min()` and `max()`
  * Also `smoothmin()` and `smoothmax()` (see below); be aware that argument order changes the result!
* `argmin()` and `argmax()`, returning 1-based index instead of the value
* `sum()` and `prod()`
* `average()` (specifically the mean), `median()`, and `weighted_average(w1 => v1, w2 => v2, w3 => v3, ...)`
  * All of them always return as a float
  * Weighted average requires that the weights are all non-negative and add up to more than 0.
* `std()` is standard-deviation; needs at least 2 inputs
  * Always returns as a float
* `spread()` is the difference between max arg and min arg
* `hypot()` squares each input, sums them, and takes the square root.
  E.g. get the length of a vector with `hypot(vX, vY, vZ)`.
  * Always returns as a float
* `count()` takes booleans and returns how many are `true`.

### Random Values

* The range expression `a:b` will pick a random value from `a` to `b`, inclusive,
  ends do not need to be sorted.
  * If both `a` and `b` are integers then it's an integer range with integer outputs.
  * Otherwise it's a continuous float range with float outputs.
* The special syntax `curve(a:b, m)` will change the median of the distribution to `m`, from 0 to 1.
  * `m==0.5` is a uniform distribution.
  * `m==0.1` is a strong bias towards `a`.
  * `m==0.6` is a weak bias towards `b`.
  * Extreme values: `m<=0` always outputs `a`, and `m>=1` always outputs `b`.
* A weighted-random choice can be made with `weighted_random(w1=>v1, w2=>v2, ...)`.
  * Weights must be non-negative and sum to a positive total.
* `perlin(seed, x, y, ...)` implements Perlin Noise in any number of dimensions,
  returning 0-1 with an average of 0.5.
  * Usually recommended that you literally pass the constant `seed` in for the first argument,
    an integer value that's constant for each individual run,
    however you can pass anything here (e.g. `xor(seed, 0x443344334433)` for a second layer of noise).

### Arrays

For a given array input, the Calculator provides a group of new functions to query it.
Using `size` as an example, here are the functions you may call to query that array:

* `size(i)` retrieves the `i`th component. For example `size(x)` is the horizontal resolution.
  * As with all other Julia indices, these are 1-based!
  * Out-of-bounds indices are clamped.
  * Fractional indices are floored.
  * NaN indices cause an error (in practice, usually a console log plus a default value for the whole output).
  * If indexing a boolean, `false` corresponds to 1 and `true` corresponds to 2 (equivalent to `size(b + 1)`).
* `size_len()` retrieves the number of elements.
  In the specific case of `size` you can also use the constant `ndims`.
* `size_min()`/`size_max()` and `size_min_axis()`/`size_max_axis()`
  get the smallest/largest element, or its index, respectively.
* `size_sum()`, `size_prod()`, `size_average()`, and `size_median()`,
  calculate a value based on every element in `size`.
  In the specific case of `size` you can use the constant `area` in place of `size_prod()`.

### Trigonometry

* `sin(d)`, `cos(d)`, and `tan(d)`
  * All are in degrees
  * All of them are exact at quarter-turns, e.g. `sin(180) == 0`
* `sinT(t)` and `cosT(t)` are alternatives with period 1
  * Again, they're accurate at every quarter turn: `cosT(0.25) == 0`

Other functions like `asin` or `atan` aren't available yet because they're trickier.

### Blending and Interpolation

* `lerp(a, b, t)` and `inv_lerp(a, b, x)` implement unclamped linear interpolation.
* `smoothmin(k, a, b, ...)` and `smoothmax(k, a, b, ...)` work like `min` and `max`,
  but once the values are within `k` of each other they blend smoothly rather than meeting at a sharp crease.
  * `k=0` produces the usual `min()` and `max()` behavior, give or take floating-point error.
  * When passing more than two values they are evaluated from left to right: `(((a, b), c), d)`.
* To interpolate along a precise `m(x^c) + f` curve using two control points,
  use `power_curve(x,  x1=>y1, x2=>y2,   [floor=F])`.
  * This is super useful when trying to adapt an algorithm to grid size: `power_curve(area, 64=>4, 1024=>10, floor=1)`
  outputs 4 when the grid is 8x8, 10 when the grid is 32x32, and 1 as the grid shrinks to 0x0.
  * The default floor is 0.
  * The direction of the curve is determined by whether the control points move towards or away from the floor as `x` increases.
    * If they move away then the curve starts at the Floor and diverges through the control points towards +/- `Inf`.
    * If they move towards then the curve starts at +/- `Inf` and approaches the floor through the control points as x increases.
  * Control point X coords must always be on the same side of the floor and not equal to each other. They can come in any order.
  * The input `x` must be >=0.
* `snap_gradient(t,  min_end,  stop1=>value1, stop2=>value2, ...)` is used to pick discrete values
  based on a continuous value, mainly to turn continuous math into pixel color palettes.
  * For example, a simple horizontal gradient is `@math snap_gradient(pos(x)/size(x),  'b',  0.2=>'g',  0.8=>'w')`.
  This gradient starts black, turns grey at 0.2, then turns white at 0.8.
  * Each stop is expected to be greater than the previous one.

### MarkovJunior data

Virtually every expression across every algorithm can reference the below:

* `size`: the resolution of the current grid, [as an array](#arrays).
  A few places give a different size instead, such as `@split` giving the current region's size.
* `area`: how many pixels/voxels are being worked on.
  Usually that's just shorthand for `size_prod()`, but there are exceptions
  (inside [`@within_regions`](dsl.md#within_regions) it only counts the region's own cells,
  not the dummy cells filling out its bounding box).
* `ndims`: the number of dimensions, i.e. `size_len()`.
* `seed`: a random non-negative `Int` picked at the start of the run.
  It's mainly for noise, e.g. `perlin(seed, x / 8, y / 8)`,
    though you could also use it to fix a random axis (`(seed%3)+1`).
* `ncolors`: the number of colors in the palette. You can pick a random color code with `0:(ncolors-1)`.
* `cell_at(x, y, ...)`: reads the color of the given grid cell, using 1-based coordinates as always.
  * Returns -1 if you read outside the boundaries.
  * To change the default "out-of-bounds" value, pass it as a final argument: `cell_at(1, 1, 'M')`.
  Note that it reads the grid as it is when the calculation runs,
  and this may be unintuitive during complex ops like `@split`.
* `region_min`: where the current region's bounding box starts within the current grid, as an array.
  It's all 1's except sometimes when running in a view of the real grid.

Many places that take a calc expression also offer more inputs specific to that context.
User functions (`@calc`) are forbidden from overriding these important built-in functions.