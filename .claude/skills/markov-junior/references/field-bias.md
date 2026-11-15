# Biases: `field(...)`, `temperature(...)`, `solve(...)`

Biases are appended to a `@rewrite` (or to a `@sequence`/`@within_regions`, where they're inherited by the Ops inside,
or choose which regions run). Give one expression, or a `begin ... end` block of several.
Full docs: `docs/dsl.md` (*Bias: Field*); the exact numbers behind `randomness`, `soft` and `combo`
are in `docs/field_bias_numerics.md`.

## `field(...)`

Answer to upstream MarkovJunior's `<field>` node. Computes a **pathing field**: integer distance
outward from all source cells; rewrites are then biased toward low values (close to the sources).

```julia
field(A)                 # bias toward A cells
field(RGBwbg)            # multiple source colors
field(-A)                # flip: bias away from sources
field(A, live)           # recompute whenever paths are affected (expensive; default is once, at Op start)
field(A->BC)             # path: only cells reachable from A through B/C; others are forbidden
field(A->BC, soft)       # ...instead of forbidden, off-path cells just get the worst bias
field(A->BC, soft=3.5)   # severity of the off-path penalty when randomized (default 2)
field(A<-BC)             # friendlier spelling of `field(-A->BC)`
field(A->BC, forbidden)  # invert the path: only writes OUTSIDE the path are allowed
field(A->BC & DE)        # anchor: cells are off-field unless connected to a D/E through A/B/C
field(A, randomness=0.2) # 0 = deterministic (default), 0.5 = linear weighting, 1 = uniform (bias disabled)
field(A, random)         # == randomness=0.5
field(A, scale=2)        # relative importance when mixing several biases (default 1)
field(A, combo=max)      # how per-pixel biases combine
```

* Reversed + pathed + `soft` = off-path cells are rewritten **first**, and the `soft=` penalty becomes a bonus.
* With anchors, source vs. path cells matter: an anchor connection does **not** pass through source cells
  unless they're also listed as path cells.
* With `soft` + randomness, off-path options get half the weight of the worst on-path option.
* `combo` modes (roughly normalized to the same 0..max-path-length range):
  `average` **(default)**, `max`, `min`, `first` (min pixel of the rule), `deviation` (spread), `diff` (max-min).
  `deviation`/`diff` are tuned for small rewrite rules and behave poorly on large areas (`diff` saturates above ~6
  cells, `deviation` drowns out other biases); `min`/`max` favor bigger areas. Prefer `average` for whole regions.
* In `@within_regions`, biases see each region (not its border) as a mask of cells.

## `temperature(f)`

Adds a uniform-random `0..f` to every candidate's total bias. Good for shuffling near-equal top choices;
useless for large-scale randomness (you'd have to drown out the other biases); use a bias's own
`randomness=` for that.

## `solve(b->w)`

Version of upstream's inference / `<observe>` node. **Documented as TODO; treat as incomplete.**
