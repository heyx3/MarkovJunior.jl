# Biases

Biases are used to change the actions taken by an Op (mainly [`@rewrite`](dsl_rewrite.md)).
They can reprioritize the different possible actions, and even forbid them!

Specific Ops allow you to provide biases, usually at the end of their syntax,
  and in the case of nested ones like [`@sequence`](dsl.md#sequence)
  those biases are often inherited by every Op within them.

## Bias: Field

> *This is our answer to the original MarkovJunior's `<field>` node.*

A simple example scene for this bias is [*Fields*](../scenes/Fields.jl).

A bias of `field(A)` will first compute a **pathing field** outward from all `A` cells,
  storing integer distance from the nearest `A`.
Then all rewrites are biased to stay as low as possible in this field, close to the original `A` cells.
There are many ways to extend this behavior.

* Provide multiple colors for the source cells: `field(RGBwbg)`.
* Flip the bias to be *away* from source cells, using a minus sign: `field(-A)`.
* Force the field to be recomputed any time paths are affected (e.g. when source cells are rewritten)
  with a `live` parameter: `field(A, live)`.
  * Without this parameter the field is computed once when the rewrite op starts,
   which is much more performant.
  Don't recompute unless you really need it!
* Limit the cells in the pathing field by providing a "path": `field(A->BC)` will focus on paths
  from `A` cells through `B` and/or `C` cells;
  others are "outside" the pathing field and cannot be rewritten.
  * If you want outside cells to not be forbidden but merely have the lowest Bias,
  pass a `soft` parameter: `field(A->BC, soft)`.
    * If using randomness (see below), you may want to change how severe the penalty is for outside cells: `field(A->BC, soft=3.5)`. The default is 2.
  * When flipping the bias of a field with paths, like `field(-A->BC)`,
  a friendlier syntax is available: `field(A<-BC)`.
  Note that if a field is reversed, has paths, and is `soft`, then outside cells are rewritten *first*! And the randomization penalty (e.g. `soft=3.5`) becomes a bonus.
  * To flip the pathing so that only writes *outside* the path are allowed, pass `forbidden`:
  `field(A->BC, forbidden)`. Note that in this mode it makes no difference whether the path itself is flipped.
* A field that has paths, like `field(A->BC)`, can also be assigned an "anchor": `field(A->BC & DE)`.
  Cells are outside the pathing field if they don't have a connection to an anchor --
  in this case, to a `D` or `E` cell through `A`, `B`, and `C` cells.
  * With anchors, the distinction between source and path cells becomes important:
  an anchor connection doesn't pass through source cells unless they're also listed as path cells!
* To switch from deterministic Bias to weighted-random, pass `randomness=x` (or `random` which is equivalent to `randomness=0.5`).
  The value ranges from 0 to 1:
  * 0 is "not random", the default behavior.
  * 0.5 is linear weighted-randomness, where an option 3x farther along the path is 3x less likely to be chosen (or *more* likely if the path is flipped).
  * 1 is uniform-randomness, where distance along the path does not matter (and neither does being off the path if `soft` is true).
A value of exactly 1 is equivalent to disabling the bias.
  * When `soft` is true, options off the path are considered to have half as much weight
  as the worst options on the path.
* To help mix this bias with others, pass `scale=x` (default is 1).
Higher values make this bias more important.
* The final bias value for one potential rewrite is an average
of the individual biases for each affected pixel.
You can change the combination logic by passing `combo=X`.
These different modes are *roughly* normalized,
  so the bias always has about the same magnitude range of 0 to max-path-length:
  * `average` (**default**)
  * `max`
  * `min`
  * `first` (the min pixel of the rewrite rule)
  * `deviation` (the amount of variation between pixels in the rewrite)
  * `diff` (max bias - min bias)

  `deviation` and `diff` are tuned for the handful of pixels in a rewrite rule,
    and behave poorly for Ops that bias whole regions at once.
  `diff` saturates to the full range above roughly 6 pixels,
    and `deviation` tends to drown out other biases since large regions usually have a wide spread of distances.
  `min` and `max` also favor bigger regions, which have more chances to contain an extreme pixel;
    `average` is the safest choice there.

## Bias: Solve

A bias of `solve(b->w)` will try to turn each `b` pixel into `w`.
This is our version of original Markov Junior's "inference" node (a.k.a. `<observe>`).

**TODO: Finish**

## Bias: Temperature

This bias adds randomness to other biases, where `f` is the scale of the randomness.
More precisely, a uniform-random value from 0 to `f` is added to the total Bias for each rewrite choice.

Temperature works great for small-scale randomness, shuffling the most preferred moves
  with the almost-most-preferred moves.
It does not help for large-scale randomness, because low-bias moves cannot be chosen
  except by raising the temperature so high that the other biases are meaningless.
Instead, individual biases need to offer their own way of doing large-scale randomness.
