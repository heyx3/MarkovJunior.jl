# `@markovjunior` DSL syntax

Below is a comprehensive reference for the syntax to define a MarkovJunior algorithm.
If you're starting out, I recommend reading the example scenes and only coming here to answer specific questions.

Our new Julia macro `@markovjunior [dims] [clear_value] begin ... end`
  evaluates into an instance of `MarkovAlgorithm`.
This represents a sequence of operations that generate a grid of colored pixels,
  in any dimension (most commonly 2 for images and 3 for voxel scenes).
You could also think of it as defining an *animation*,
  which transforms a blank grid into an image/scene.

## Table of Contents

- [`@markovjunior` DSL syntax](#markovjunior-dsl-syntax)
  - [Table of Contents](#table-of-contents)
  - [Notes about Julia](#notes-about-julia)
  - [Grid pixels](#grid-pixels)
  - [Parameters](#parameters)
  - [Main Sequence](#main-sequence)
  - [Calculations](#calculations)
  - [`@pragma`](#pragma)
  - [`@calc`](#calc)
  - [`@event`](#event)
  - [`@rewrite`](#rewrite)
    - [Examples](#examples)
    - [Syntax](#syntax)
    - [Details](#details)
  - [`@fill`](#fill)
    - [Examples](#examples-1)
    - [Syntax](#syntax-1)
  - [`@math`](#math)
  - [`@sequence`](#sequence)
    - [Examples](#examples-2)
    - [Syntax](#syntax-2)
  - [`@within_box`](#within_box)
    - [Examples](#examples-3)
    - [Details](#details-1)
  - [`@within_regions`](#within_regions)
    - [Examples](#examples-4)
    - [Syntax](#syntax-3)
    - [Args](#args)
    - [Color sets](#color-sets)
    - [Non-square regions](#non-square-regions)
  - [`@split`](#split)
    - [Examples](#examples-5)
  - [`@upscale`](#upscale)
    - [Examples](#examples-6)
    - [Syntax](#syntax-4)
  - [`@downscale`](#downscale)
    - [Examples](#examples-7)
    - [Syntax](#syntax-5)
  - [`@convolve`](#convolve)
  - [`@not_animated`](#not_animated)

## Notes about Julia

The DSL parser is written on top of Julia's own built-in ability to parse Julia code.
DSL statements do not have to be valid compilable Julia code,
  but they DO have to be made of parseable Julia syntax structures.
For example `4 = 5` is absurd code but totally valid to the parser,
  so it could in theory show up in our DSL.
Some operations, especially `@rewrite`, stretch this to the limit with pretty tortured syntax,
  but it's all parseable Julia at the end of the day.

For convenience, Julia allows macros (code statements with the `@` symbol) to be written two ways:

* Without parentheses and commas, to make statements shorter: `@my_macro a b c`
* With parentheses and commas, like a function call, to make multiline statements easier: `@my_macro(a, b, c)`.

If using the former we have a few inner expressions you *must* wrap in parentheses,
  which we will mention as they come up.

> ***Important note**: Julia uses 1-based indices, and so does our library! For example, the first axis is 1 and not 0.*

## Grid pixels 

Each pixel is a 1-byte uint storing a bitmapped color.
Types/names of colors are specified directly in the codebase.

Each color also has a single-char name which is used in this DSL, for example `R` stands for Red.

## Parameters

By default the grid starts with all pixels black, but you can change this initial color.
For example `@markovjunior 'M' begin ... end` starts with a Magenta fill.

> *You can also hard-code the initial state by passing an array when starting the algorithm.*

By default the grid can have any number of dimensions, but you can fix this with a number:
  `@markovjunior 2 begin ... end`.
It is also capped from below by the dimensions you explicitly mention in your logic --
  if a `@rewrite` Op mentions the Z axis, then you may not run on a 2D grid.

## Main Sequence

Inside the `begin ... end` block of `@markovjunior` should be a chronological sequence of operations,
  optionally preceded by `@pragma` notes.
For example:

````julia
@markovjunior 2 begin  # This algorithm only runs on 2D grids
    @pragma viz 2          # Special notes to the interpreter, no effect on the core algorithm
    @calc BorderSize() = 5 # Custom function definition, used below

    # Divide the region up at a high level.
    @split begin
        ROOT => inset(BorderSize(), Main, Border)
        Border => 'N' # Border area is brown

        Main => @sequence begin
            # Generate several areas, proportional to the grid's length along each axis.
            @sequence (size_average()/6) begin  # If the grid is 24x24, this'll run 4 times

                # Grow an organic area to operate in.
                @rewrite 1 b => P
                @rewrite (area/10) Pb => PP

                # Generate a maze within that area.
                @rewrite 1  P => B
                @rewrite BPP => BgB
                @rewrite g => B

                # Randomly remove some walls to form a more interesting floor-plan.
                @rewrite area/100  B=>P

                # Surround the area with Green to mark it as taken,
                #   then turn the inside back into plain black/white.
                @rewrite Bb => BG
                @rewrite [BP] => [bw]
            end
        end
    end

    # Next open some trivial connections between areas, if possible.
    # *Ensuring* there are connections requires more complex code which I won't bother with here.
    # Use Yellow to represent these hallways.
    @rewrite (area/50) begin  # If the grid is 24x24, this'll run up to 12 times
         wGGw  => _YY_  # Underscore means "wildcard" on left and "don't change" on right
        wG_Gw  => _YYY_ # Stomp over whatever was between the two walls, to make things interesting
        wG__Gw => _YYYY_ # Larger stomp
    end

    # Emit a "tagged event", which pauses the algorithm for users to view its current state.
    @event BeforeFinalSteps
    # If users need to *modify* the grid during a tagged event, prepend the name with '!'.
    # These are the ONLY time you may modify the grid state by hand!
    @event !BeforeFinalSteps

    # Pick an area to be the "player start" room, painting it with blue hues.
    @within_region 1 w => @sequence begin
        @fill 'I'
        @rewrite 1 I => B
    end

    # Clean up the various marker colors to be a plain floor.
    @rewrite [GY] => w

    # Wipe out everything we did previously and stick a noisy horizontal gradient in its place.
    @math snap_gradient(
        (pos(x)/size(x)) + lerp(-0.1, 0.1, cell_perlin(0.2)),
        'R', # Value at the min end of the input
        0.2 => 'G', # Switch to Green after input passes 0.2
        0.6 => 'B', # Switch to Blue after input passes 0.6
    )
end
````

## Calculations

Many number, boolean, and color values across the DSL can be arbitrary calculator expressions.
For example the number of times a `@rewrite` Op runs (its "threshold" -- `@rewrite 5 R=>G` is 5)
  may be relative to the grid size (`@rewrite (area/100) ...`),
  or randomized (`@rewrite (2:5) ...`),
  or anything else.

All calculator math is guaranteed to run deterministically across different machines
  (though not across different Julia versions),
  only at the cost of some performance and extremely small imprecision.

For a full rundown, see [this document](dsl_calculations.md).

## `@pragma`

This is [one of the standard ways](add_ons.md) to add external data to an algorithm or set algorithm-wide settings
**Note** that they are always specified at the top of the algorithm.
If you want something more like a live feature that can change during algorithm runs,
  implement a [custom Op](add_ons.md#custom-ops) that writes to [the live data-store](add_ons.md#data-store).

Our built-in GUI tool checks pragmas for the 3D materials of different cell types:

````julia
# Red should be desaturated stained-glass.
# The data format for glass is "opacity  roughness  albedo".
@pragma GuiMaterial R glass 0.5  0.2  (1.0, 0.5, 0.5)
# Blue should be empty space.
@pragma GuiMaterial B empty_space

# Green should be shiny, saturated plastic.
# The data format for non-metallic opaque surfaces is "roughness  albedo".
@pragma GuiMaterial G dielectric  0.2 (0.05, 1.0, 0.02)
#  (metal has the same format as dielectric)

# Yellow should be a bright light source.
# The data format for light sources is just the emissive HDR color.
@pragma GuiMaterial Y light_source  (5.0, 5.0, 1.0)
````

As another example, previous versions of the `@fill` Op looked for `@pragma fast_fills`
  and, if found, would always finish in a single tick.

## `@calc`

Defines a function, to be used in [various calculations throughout the algorithm](#calculations)

These definitions are scoped in an intuitive way -- calculator expressions can reference any
  `@calc` definition that came before them in the same or higher scope.
`@calc` can also shadow previous definitions, referencing that older one in their own definition.
For example:

````julia
@calc my_param() = 5
...
@sequence begin
    # Inside this sequence, `my_param()` is 6!
    @calc my_param() = my_param()+1
    ...
end
# Now it's 5 again.
````

You may not redefine built-in functions -- doing so causes a parse error.

For fun hacks, you may override the implementation of any `@calc` statement when parsing an algorithm.
Overriding a function replaces *all* `@calc` statements that try to define/redefine it.
You can also use this to define *new* calculations, and write an algorithm that assumes the override to exist.

````julia
markov_algo_parse(src; calc_overrides = [
    # Now my_param() is always 5.2 *everywhere* (the +1 redefinition has no effect):
    MarkovJunior.calc_macro_parse("my_param() = 5.2")
])
````

## `@event`

This is a no-op which inserts a "tagged event", sort of like a named tick.
It signals to users that the algorithm has reached a certain point,
   and those users may wish to read the grid state before the algorithm continues to modify it.

````julia
@event BeforeSpawnPlacement
````

When done this way, users should *not* modify the grid! Only read from it.
To support modification, prepend the event name with `!`:

````julia
@event !BeforeSpawnPlacement
````

The `!` stays part of the tag that users receive (e.g. `Symbol("!BeforeSpawnPlacement")`),
  so they can tell that the grid is writable.
When the algorithm resumes, it checks what users changed so that secondary state,
  like all active [Biases](dsl_biases.md), can update itself.
This costs a copy and scan of the whole grid each time, plus whatever the Biases need to do,
  so use it sparingly.

Read-only events are cosmetic, for example `@sequence repeat` does not count it as the first Op
  when deciding whether to repeat.
Mutable events are not cosmetic -- if a mutable event is the first Op of a `@sequence repeat`
  and the user doesn't actually change the grid, then the sequence will exit.

## `@rewrite`

The primary operation in this algorithm is `@rewrite`, which executes one or more "rewrite rules"
  until none are possible or some threshold is reached.
The rules are applied in a uniform-random order,
  though you can use weights and Biases to change that.

### Examples

* [*MazeRandomWalk*](../scenes/MazeRandomWalk.jl) and [*MazeShortPaths*](../scenes/MazeShortPaths.jl)
  generate mazes through a few simple rewrite rules.
  One way to generate 2D scenes is by starting with a maze and then tweaking it.
* [*LoopErasedWalk*](../scenes/LoopErasedWalk.jl) generates an endless random walk which backtracks upon intersecting itself.
  This is a simplistic way to generate random paths between two pixels.
* [*PureNoise*](../scenes/PureNoise.jl) generates a noisy grid using simple masked rewrites.
* [*Backrooms*](../scenes/Backrooms.jl) generates an interesting floor-plan,
  easily tiled out to infinity with some small tweaks, almost entirely through `@rewrite`.
  This is the basis for one of the Unreal 5 demos built on this library.
* [*Cave*](../scenes/Cave.jl) generates a cool 2D scene entirely through rewrite rules, starting from a single seed pixel.
* [*Tower3D.jl*](../scenes/Tower3D.jl) creates an office building mostly through rewrite rules,
  eschewing some other Ops that would have simplified the process,
  to demonstrate how higher-level structure can be built entirely through rewrites.
* [*Terrain.jl*](../scenes/Terrain.jl) builds a simple biome map using advanced rewrite rules --
  repeated sequences, the [`field()` bias](dsl_biases.md#bias-field),
  and [block rewrites](dsl_rewrite.md#multidimensional-matches).

### Syntax

The official syntax for this operation is `@rewrite [threshold] rules [bias]`;
  the rules can be a single rule or a `begin ... end` block of them;
  the syntax for one such rule is `source => dest [modifiers...]`.
We'll go into detail further below, but here is a quick cheat sheet of **all** the features:

````julia
@rewrite  ((size_average()/2):(area/50)) #= <-- a randomized Threshold (how many times to run) =#     begin
    # Rules go here.
    # If you only have one, you don't need to wrap it in this `begin end` block!

    # You may set a Priority for the rules.
    # These have higher precedence than anything else, including biases and weights.
    PRIORITIZE(earliest)

    R => b        # Basic rule, replace any Red pixel with black
    R => G   * 2  # Red with Green; twice as likely as other rules
    R => Y  %0.75 # Red with Yellow; forbidden in exactly 25% of grid pixels, randomly chosen when the @rewrite starts.

    # Replace Red with Magenta.
    # Only allowed in between 50% of grid pixels
    #   and (100/log(gridWidth*10)) % of grid pixels,
    #   randomly chosen when the @rewrite starts.
    R => M  %(0.5:(1/log(size(x)*10)))

    # Underscore means "wildcard" on source pixels and "don't change" on destination pixels.
    # This rule finds Red-anything-Blue, and replaces that Blue with Green.
    R_B => __G

    # Source pixels can be matched with a set of colors using square brackets.
    YY[Gb] => RYY     # Third source pixel may be Green or black
    # Destination pixels can be picked based on which source pixel was there.
    YY[Gb] => YY[bG]  # Third pixel swaps between Green and black
    # Destination pixels can also be chosen randomly.
    YY[Gb] => YY{Gb}  # Third pixel may or may not swap

    # Destination pixels can reference source pixels by index.
    # This rule swaps any pair of pixels next to a Yellow,
    #   and with 50% chance marks the Yellow as Orange to stop swaps from happening again.
    Y__    => {YO}[3][2]

    # Rules can restrict their "symmetry" -- which axes they may point along.
    # This rule only matches in the +X, -Y, and +Y directions.
    # Naming the Y axis means that this algorithm may not run on a 1D grid.
    RGB => UMb  \[+x, Y]
    # You can also write symmetries using numbers.
    # However to pick a single direction with an axis number, you must wrap it in parentheses.
    # Add 'a...' to the end to let the rule run along all axes from a onward,
    #    in both directions.
    RGB => YMb  \[+(1), 2, 4...]

    # Order of modifiers is important -- write the symmetry *after* the weighting!
    # You can also divide the weight instead of multiply.
    RGB => YMb  /2  \[+x]

    # Get ready: here's a wacky rule that uses all the features at once.
    R_[Bb]w => [2]_[bB]{wbR}  %(area/500)  *4   \[-(1), z...]

    # One last thing: multidimensional rewrite rules!
    # They can do everything the above rules can do, but I'm keeping it simple in this example.
    [
        R G B
        w b g ;;;
        # ^^ One Z-slice, 'RGB' is along the first axis and 'Rw' the second
        # vv Another Z-slice, 'RS' is along the third axis
        S T U
        O w w ;;;;
        # Now start a new 3D slice along the fourth dimension!
        # 'RL' is along the fourth axis.
        L R R
        R R R ;;;
        R R R
        R R R
    ] => [ # Above was the source, below is the destination:
        R R R
        R R R ;;; # New Z-slice
        G G G
        G G G ;;;; # New 3D slice
        B B B
        B B B ;;;
        b b b
        b b b
    ] \[ # Now the symmetry modifier (by default the block can be oriented and flipped any which way):
        # First we specify that block XY can only map to grid XY or grid YX.
        (x, y)[ (+x, +y), (+y, +x) ]
        # By elimination, the block Z must point along grid +/-Z (or +/-W, etc).
        # We use a "chirality" constraint linking block Z to block XY,
        #   preventing the three axes from flipping their handedness on the grid.
        {x, y, z}
    ]
end begin
    # If you have any biases (see below), they go after rules.
    # If you have more than one bias, they must go in a `begin ... end` block like this.
    field(G <- R, soft)
    field(G -> Y, recompute)
end
````

### Details

For all the details, [see the companion doc](dsl_rewrite.md).

For info on the Biases you can attach to rewrite rules, [see the companion doc](dsl_biases.md).

## `@fill`

Fills the grid with a particular color, optionally only affecting certain pixels
  or a certain box within the grid.

````julia
# Place a white seed pixel at the center of the scene.
@fill 'w' uv(center=0.5, size=texel)

# Draw a brown ground at the bottom of a 3D scene.
@fill 'N' uv(min=0, max=(1, 1, 0))

# Replace all Blue or Yellow pixels with Red.
@fill 'R' +BY
# Randomly replace one-fourth of all non-white pixels with black.
@fill 'b' -w  %0.25
````

### Examples

This is a very basic and ubiquitous Op;
  many scenes will use `@fill` to place a single "seed" pixel at the center of the scene,
  or to define a ground floor at the bottom of the scene.
For example, see [*Cave*](../scenes/Cave.jl).

### Syntax

**`@fill 'C' [S(A=N, B=M)] [rule] [mask]`**

This operation will fill a single color within a specific region of the grid.
If the region (`S(...)` above) isn't provided, it defaults to the entire grid.
A rule can optionally filter which color pixels are affected,
   so you can also think of it as a "replace" operation.

If this box's space is described with vectors, and not scalars,
  then the box can't be higher-dimensional than the grid!
However it can be lower-dimensional -- for additional grid dimensions the box stretches along the entire space.
For example a 2D box, when used in a 3D grid, implicitly stretches along the Z axis from top to bottom.

The parameters are as follows:
* `'C'` is the color to draw.
* `S` is the kind of space covered by the box, either:
  * `uv` for continuous space where 0 is the grid's min edge and 1 is the max edge.
For example on an 8-pixel axis, `uv(min=0, size=0.5)` covers pixels 1-4 and `uv(min=0.5, size=0.5)` covers 5-8.
  * `pixel` for pixel coordinates (starting at 1).
* `A` and `B` are the parameters defining the box, chosen among the following:
  * `min`
  * `max` (inclusive)
  * `size`
  * `center`
* `N` and `M` are the values for those parameters, either:
  * A single value, used for every axis
  * A vector like `[3, 20]` or `(3, 20)`, *which also forces the entire grid to have at least that many dimensions*.
* `[rule]` is an optional condition for which pixels are affected, using `+` to whitelist and `-` to blacklist.
For example `-RGB` means to affect every pixel in the box except Red Green and Blue;
`+RGB` means to affect *no* pixels in the box except Red Green and Blue.
* `[mask]` is an optional mask statement which randomly forbids some of the pixels in the same way as for [rewrite rules](#), for example `%0.75` forbids 25% of all pixels.

Each parameter value is a [calculation](#calculations), evaluated every time the Op runs.
This means it can be random(`pixel(min=3, size=1:10)`), use [`@calc`](#calc) functions,
  and reference the [usual inputs](#calculations) plus these ones:
* `len`: the length of the grid-axis being considered, always in pixels. For example `pixel(min=2, max=len-1)` covers everything but a one-pixel border.
* `center`: the exact middle of the grid along the axis being considered: 0.5 for `uv`, and `len/2.0` for `pixel`.
* `texel`: the size of one pixel, always in `uv` space -- `1/len`.
  For example `uv(center=0.5, size=texel)` perfectly covers the middle pixel, while `uv(min=(0, 1-texel), max=1)` covers the last row of a 2D grid.

A single value is normally evaluated once and shared by every axis,
  for example `pixel(min=3, size=1:10)` always generates a square from 1x1 to 10x10.
To instead evaluate it separately for each axis, wrap it in `each(...)`:
  `pixel(min=3, size=each(1:10))`.
This also happens automatically if you use one of the per-axis constants,
  `len` or `center` or `texel`.

The box's edges are rounded to the nearest pixel edge, then clamped to the grid.
If that leaves the box empty (for example `size=0`), nothing happens.

## `@math`

To fill or modify the grid based on a [calculator expression](#calculations), use `@math output_expr`.

A good sample scene for this Op is [*NoiseField*](../scenes/NoiseField.jl),
  which mixes Perlin Noise to create a cool fire-like gradient.

````julia
# Replace the grid with white.
@math 'w'

# Replace black cells with white.
@math (value == 'b') ? 'w' : value

# Fill the grid with a noisy horizontal gradient.
@calc horz_grad() = pos(x)/size(x)
@math round(Int, 2 * ((-0.1:0.1) + horz_grad()))
#   Remember 0 is black, 1 is grey, 2 is white

# Generate a more complex rippling gradient, using perlin noise.
@math snap_gradient(
    horz_grad() + lerp(-0.1, 0.1, cell_perlin(0.1)),
    'R', # Value at the min end of the input
    0.2 => 'G', # Switch to Green after input passes 0.2
    0.6 => 'B', # Switch to Blue after input passes 0.6
)

# Do different things based on the current pixel value.
@math switch(value,
    # Black pixels become that RGB gradient from above:
    'b' => snap_gradient(
        horz_grad() + lerp(-0.1, 0.1, cell_perlin(0.1)),
        'R',
        0.2 => 'G',
        0.6 => 'B',
    ),

    # White pixels become black:
    2 => 0,

    # switch() requires a fallback for the above cases.
    # We will have all other pixels take on a random color:
    (1:ncolors) - 1
)

# Copy the value at (1, 2) to the rest of the grid,
#    and then invert the original pixel.
@math (pos(x) == 1 && pos(y) == 2) ?
    (ncolors-1 - cell_at(1, 2)) :
    cell_at(1, 2)
````

The math expression is applied to every pixel.
All pixels are updated at the same time; in other words
  the [built-in function](dsl_calculations.md) `cell_at()` always reads the pixel's original value.

Along with those built-in variables and functions, you have access to the following:

* Integer `value` representing the current pixel's incoming value
* Array `pos` containing the pixel's index along each axis (e.g. `@math pos(x) / size(x)`).
* The function `cell_perlin(scale)` is shorthand for `perlin(seed, scale * (pos(x)+0.5), scale * (pos(y)+0.5), ...)`
* The overload `cell_perlin(scale, new_seed)` uses a custom noise seed.

## `@sequence`

The op `@sequence [threshold] begin ... end` describes a chronological sequence of actions,
  optionally done more than once.

````julia
@sequence (size_average()/10) begin
    # Redden 20% of the pixels in the top-left corner of the grid.
    @fill 'R' uv(min=0, size=0.5) %0.2
    # Turn one of them into green.
    @rewrite 1 R => G
    # Mark a direction pointing outward from the green pixel.
    @rewrite G_ => GB
end path(G<-R<-w) # Add a pathing bias
````

### Examples

`@sequence` is a ubiquitous and fairly simple Op.
Technically the entire `@markovjunior` algorithm is enclosed in a `@sequence begin ... end`!

### Syntax

The `threshold` is identical to [the Threshold for `@rewrite` statements](#threshold),
  determining how many times to run, but with an extra option:
 `repeat` makes the sequence repeat until its first non-cosmetic inner operation
  (i.e. ignoring things like read-only `@event`s) fails to do anything.
If every inner operation is cosmetic, it stops after one pass.
If no threshold is given, then (unlike `@rewrite`) the sequence runs exactly once --
  in this case it's simply a tool to group several operations, e.g. to apply a shared bias to all of them.

The optional last argument to a sequence is a bias statement or block of statements,
  identical to the Bias syntax for `@rewrite` statements.
These biases are inherited by all operations within it
  (primarily `@rewrite` but other ops may respect `bias` settings too).
For more info on biases, [see the companion doc](dsl_biases.md).

## `@within_box`

````julia
# Grow a maze in the middle half of the grid, leaving the rest alone.
@within_box uv(min=0.25, size=0.5) begin
    @fill 'w' uv(center=0.5, size=texel) # The center of the box, not the grid
    @rewrite wbb => wgw
    @rewrite g => w
end
````

The op `@within_box [inherit_biases] S(A=N, B=M) begin ... end` runs a sequence of operations
  on one box-shaped part of the grid, as if that part were the entire grid.
The box is written exactly like [the box for `@fill`](#fill).

### Examples

[*RegionalRules](../scenes/RegionalRules.jl) generates a cool cave scene,
  then builds a maze within a smaller central region of the cave.

### Details

Inner operations can't see or modify anything outside the box,
  and everything relative to the grid's size is now relative to the box:
  `uv` boxes, thresholds like `area/10`, and so on.
Operations can be nested, including other `@within_box` ops.

By default, biases from outside (e.g. on an enclosing `@sequence`) don't apply within the box,
  though they are updated afterwards with any changes the box made.
Biases attached to operations inside the box only see the box.
Add `inherit_biases` to apply the outside biases within the box too; separate copies of them are made
  which only see the box, while the originals are updated afterwards like normal.

The inner operations may not reallocate the grid, so `@upscale` and `@downscale` aren't allowed in there.

## `@within_regions`

The op `@within_regions [args] rules [bias]`
  splits the grid into separate connected regions by color,
  then runs some operations on each one.
Regions must connect orthogonally (diagonals are ignored).
Operations within a region may not reallocate the grid.

````julia
@within_regions 10 begin

    # In a solid-red region, generate a maze.
    R => @sequence begin
        @rewrite 1 _ => b
        @rewrite bRR => bgb
        @rewrite g => b
    end

    # In a solid Blue-and/or-Yellow region, fill with noisy gray.
    BY => @rewrite(BY => g  %0.5)

    # In a solid black-and/or-Yellow region, cut out the black.
    #
    # Any other nearby black/Yellow pixels should be masked out with Magenta,
    #   to prevent us from wasting CPU time on them.
    # The default mask color (used by the above regions) is black,
    #   but that doesn't work here.
    bY(M) => @rewrite b=>Y

    # Pure-yellow regions will be randomly assigned as a BY or bY region.

end field(-O) # Biases, listed at the end, decide which regions are chosen first.
              # Important since it can only pick 10!
````

### Examples

[*VariedRooms*](../scenes/VariedRooms.jl) throws out some rooms colored Red, Green, or Blue,
  then applies different logic to detail each kind.

### Syntax

Each region rule is formatted as a color set (e.g. `RGB`), then an arrow `=>`,
  then an operation to run within that region.
Remember that you can use `@sequence` to group several operations together.

If there are multiple region rules, you must enclose them in a `begin ... end` block.

### Args

Like many Ops, this one can have a Threshold limiting how many times to run
  (read: how many regions to operate in).
It's normally a plain [Calculator](#calculations) expression, like `10` or `sin(area^2)/10`,
  but to distinguish it from other params you can wrap it in `threshold(...)`.
By default the threshold is infinite (all regions are operated on);
  once you set a real threshold then [Biases](dsl_biases.md) become an important way
  to control which regions are selected at all.
Without any biases, regions are selected uniform-randomly.

By default each region includes a 1-pixel border of the surrounding area to help rewrite rules
  (see [Non-square regions](#non-square-regions)), but you can change this with e.g.
  `border(2)` or `border(0)`.
Note that this is not affected by the `along(...)` parameter mentioned below.

You can whitelist the axes a region may connect along, using `along(x, z)`.
Note that this does not restrict the `border(...)` param mentioned above --
  borders extend out along every axis.

Normally the biases that apply to this Op (both the ones it defines and the ones it inherits from outside)
  are not used *within* each region.
You can change this by adding `inherit_biases`, but be aware
  those inherited biases will "forget" about what's going on outside the region until you zoom back out.

This op's biases (both created and inherited) are only used to choose regions;
  they do not apply within them.
You can change this by adding the arg `inherit_biases`.

### Color sets

Region color-sets may share some colors as long as they each have at least one unique element;
  for example if you have Red and Blue rooms which both use Yellow inside them, you can name `BY` and `RY`.

If the grid contains a region with *only* these shared colors, not touching any of the unique ones,
  it goes to a random applicable ruleset.
In the above example, a block of disconnected Yellow can go to either `BY` or `RY`.

### Non-square regions

Many color-regions aren't shaped like boxes, so the smaller grid that a region operates within
  usually has "external" pixels in it.
You are allowed to read them, and even write to them,
  but those external writes are reverted once the region's operations are finished.

Any external pixels which share your region's colors are masked out,
  so that your ops don't waste time on them.
By default they are all set to black for the duration of the region work.
You can override that with a color character:
  `BY(R) => ...` temporarily replaces external Blue and Yellow pixels with Red.

Within these regions, the ubiquitous [Calculator value](#calculations) `size`
  includes the full bounds of the region plus its border
  (by default it'll have a [1-pixel border](#args)).

During a run within a region, the special [Calculator value](#calculations) `area` changes.
It's supposed to represent the total number of pixels being operated on,
  and usually that equals the product of the grid size along each axis (`size_prod()`),
  but inside regions it is different (and potentially much smaller!)

## `@split`

A "split grammar" which recursively divides the grid into named regions, forming a tree.
The leaf nodes of this tree fill their space with a single color, a block (using Nearest sampling),
  or a complex sequence of Ops!

````julia
# Sample grammar for a 2D sidescrolling space.
@split begin
    # Split the world vertically into ground, then floors, then roof.
    # Ground is always 3 pixels tall; roof is 15% of the total area height;
    #   floors take everything else.
    ROOT => slice(y, Ground{3}, Floors, Roof{0.15 * len})

    # The Floors area splits into floors of randomized height, at least 4 pixels each.
    Floors => repeat(y, Floor{each(4:6)})
    # Without the 'each(...)', a random height would be chosen once and re-used for every floor!

    # Each floor is an Interior surrounded on all sides by a 1-pixel wall.
    Floor => inset(1, Interior, Solid)

    # Define the colors used for different parts of the scene.
    Solid => 'N'
    Empty => 'b'
    Door => 'G'

    # Each interior is usually one room; large-enough interiors might be split into several.
    Interior                  => Room
    Interior(size(x) > 12) => slice(x,
        # This child node has a relative size of 1-3.
        # The below Interior has a relative size of 2,
        #   so this Room ranges from 1/3 to 3/5 of the interior space.
        Room{w=1:3},

        # Doorway takes up exactly one pixel of the interior space.
        # The other relatively-sized nodes do not include this 1 pixel.
        Doorway{1},

        # Interior takes up a relative size of 2,
        #   against the Room node's randomized 1-3.
        Interior{w=2}
    )

    # A doorway is at least 2 pixels tall, and ideally leaves some space above it for Solid.
    Doorway => slice(y,
        Door{
            # We define a random range of allowed heights,
            #   then curve its distribution downward with 'curve(range, 0.2)'.
            # The value '0.2' changes the new median of the distribution from 50% (range center) to 20% (near first edge);
            #   most doors will have the minimum height of 2.
            curve(2 : max(2, size(y)-1),
                  0.2)
        },
        Solid
    )

    # Rooms are usually filled with empty space.
    # If they are tall enough, they sometimes have stuff hanging from the ceiling.
    Room => 'b'
    Room(size(y) > 3) /3 => @sequence begin
        # Mark the walkable bottom area of the room with Yellow.
        @fill 'Y' pixel(min=1, size=(len, 2))
        # Fill the rest with some hanging details.
        @sequence ((size(x) / 4) + (0:3)) begin
            @rewrite 1 b => N
            @rewrite bN => NN \[ +y ]
        end
        # Undo the markings.
        @rewrite Y => b
    end

    # Ground consists of grass sitting on top of rock.
    # This hard-coded 1-wide 2-tall block is stretched across every Ground region.
    Ground => [ S ; G ]

    # Roof areas are left unchanged.
    Roof => _
end
````

For details, [see the companion doc](dsl_split.md).

### Examples

* Simple fractals are generated with a small `@split`, in [*SierpinskiCarpet](../scenes/SierpinskiCarpet.jl)
  and [*MengerSponge*](../scenes/MengerSponge.jl).
* A more complex building complex is generated with one big `@split` in [*SiblingOffices*](../scenes/SiblingOffices.jl).

## `@upscale`

````julia
# Simply convert each pixel into a 2x2 block of itself
@upscale (2, 2)

# Convert each pixel into a 3x2 block according to the following rules
@upscale (3, 2) begin
    R => [
        w b g
        M M M
    ]
    G => [ M;Y ;; M;Y ;; M;Y ] # Alternative Julia syntax for multidimensional arrays
    B => [
        # Each element that names multiple colors will pick a random one each time
        {wb} {wb} {wb}
        g  g  g
    ]
    # All other pixels become a 3x2 block of themselves
end
````

This increases the size of the grid by stretching each pixel a certain number of times along each axis.
You may also add rewrite rules that replace specific pixel colors with specific patterns.

### Examples

* [*VariedRooms*](../scenes/VariedRooms.jl) throws out some rooms colored Red, Green, or Blue,
  then upscales the grid in order to detail each room.
* [*GrowAPlanet*](../scenes/GrowAPlanet.jl) builds floating islands
  by successive upscales, adding new detail at each level.

### Syntax

The basic syntax is `@upscale (factors...) [rewrite rules]`.
Factors are the stretch amounts along each axis, for example `(2, 2)`.

The stretch factor for any extra grid axes defaults to 1, a.k.a. no change.
However if you add an ellipsis to the end, then those extra axes all take on the last factor.
For example `@upscale (2...)` will double the size along *all* axes.

The rewrite rules can be nothing, or a single rule, or a `begin ... end` block of rules.
If no rules match a source pixel, that pixel keeps its value during upscaling.
Rules are formatted as a source color, arrow, and destination block,
  with individual destination values being a single color OR a group whose value is picked randomly each time.
The source can be one color or a `{...}` set of colors; the first matching rule is used.
A wildcard `_` in a block copies the source pixel's color.
Each block must match the factor along each axis, or have size 1 there to be extruded.
For example:

````julia
# This rule only works in a grid of at least two dimensions,
#   on an `@upscale` op which uses a factor of 2 for the first two axes.
#
# For every grid dimension above 2D, the block is extruded along that dimension.
# We borrow the 'set' syntax from rewrite rules to allow random outcomes for certain pixels.
G => [
  R  {BG}
  G   M
]
````

For any grid dimensions which the block doesn't cover (or for which the block has size 1),
  it is extruded along those dimensions.
For example, in the above rule a 3D upscale would use that same 2D slice at each Z level.
And if you rewrote the block to use the YZ axes (`[ R;{BG} ;;; G;M ]`),
  it'd use that block at every X coordinate.

## `@downscale`

This Op decreases the size of the grid by splitting it into regular blocks,
  and shrinking each block to a single pixel.
By default the shrunken pixel chooses a random color from its block,
  but you may add rewrite rules to catch certain patterns and map to a specific color.

### Examples

[*MinimapGenerator*](../scenes/MinimapGenerator.jl) builds a little terrain scene,
  emits it to the user with an [`@event`](#event), then downscales it into a mini-map.

### Syntax

````julia
# Simply replace each 2x2 block of pixels with a single pixel,
#   chosen randomly from that block.
@downscale (2, 2)

# Replace each 2x2 block with its most common color.
@downscale (2, 2) common

# Replace each 3x2 block of pixels with a single pixel,
#   usually with random choice but certain blocks have more specific outcomes.
@downscale (3, 2) begin
  # A row of RGB, followed by a greyscale row bookended with white and black,
  #   becomes a Red pixel.
  R <= [
    R   G   B
    w  {wgb} b
  ]
  # A block of Magenta becomes either Green or Blue.
  {GB} <= [ M;M ;; M;M ;; M;M ]

  # Any other blocks fall back to the usual behavior of picking a random pixel.
  # If a grid has a size not evenly divisible by our factor (3x2),
  #    there are partial blocks at its ends which can only match `has()` rules (see below)
  #    and otherwise get the fallback behavior.
end

# Make a minimap that keeps small but important details.
@downscale (4, 4) begin
  # Any block containing a town becomes a town, then any block containing a road becomes a road.
  w <= has(w)
  N <= has(N)
  # Any other block with water in it becomes Blue or Teal.
  {BT} <= has(BT)
  # Everything else takes its most common color.
  common
end
````

The basic syntax is `@downscale (factors...) [rewrite rules]`.
The rules can be nothing, a single rule, or a `begin ... end` block of rules,
  optionally ending with a fallback (see below).
A fallback with no rules can be written on its own, for example `@downscale (2, 2) common`.
Factors are the box sizes (i.e. down-scale amounts) along each axis.

The factor for any unmentioned/unused grid axes defaults to 1, a.k.a. no change.
However if you add an ellipsis to the end of your list, then extra grid axes all take on the last factor.
For example `@downscale (2...)` will halve the size along *all* axes.

The rule syntax is destination, then left-arrow, then source block.
The source block must match the factor (e.g. downscaling by `(3,2)` requires that each rule have a 3x2 block).
For any grid dimensions which the block doesn't cover (or for which the block has size 1),
  it is extruded along those dimensions.

Both destination pixel and source pixels can use Set syntax, listing multiple colors at once.
In the destination this means a random choice among them, while in the source it means any of them will match.
A wildcard `_` in the source block matches any color; it isn't allowed as the destination.
If more than one rule can match a given part of the grid, the first match is taken.

Instead of a source block, a rule can use `has(colors)` to match any block containing at least one of those colors,
  for example `w <= has(w)` or `R <= has(MP)`.
Note that the colors are written without braces.
Unlike block rules, these can also match the partial blocks at the grid's far edges.
A list of them gives you a priority order, such as "any block with a town becomes a town,
  otherwise any block with a road becomes a road".

The fallback goes after all the rules, and decides the color of blocks that no rule matches:

* `random` (the default): a random pixel from the block.
* `common`: the block's most common color.
* `rare`: the block's least common color (among the colors it has).
* `first`: the block's first pixel (its minimum corner).
* `always(colors)`: randomly selects one of the given colors. E.g. `always(g)`; `always(gb)`.

Ties within the fallback are broken randomly.

## `@convolve`

Convolution is the technical term for processing an image
  by replacing each pixel with a particular blend of itself with its neighbors.
The specific blend being used is called the Kernel.
For example, blurs are defined this way and you get different kinds of blurs by using different Kernels.
It's also a popular way to implement Cellular Automata such as the Game of Life.

With MarkovJunior's extremely limited palette, convolution is defined in a simpler way:

* The Kernel is an array of which neighboring pixels to include, optionally only including particular colors at particular neighbor points.
* Different kernels can be used depending on the color of the central pixel. One color can even define multiple kernels, chosen randomly per pixel.
* For each pixel, a Kernel is chosen and all included neighbors are counted by their color. 
* A series of if-then statements is used to pick the new value based on integer math with the color counts (and with the color of the central pixel).

**TODO: syntax**

## `@not_animated`

This is a small helper to tweak rendered animations.

During normal algorithm runs, for optimization purposes, certain complex ops (`@rewrite`)
  may change the order in which things happen without affecting the final result.
However when rendering an algorithm to video,
  these optimizations are disabled so that the frame-by-frame behavior looks correct.

The nested operator `@not_animated [op]` re-enables those optmizations
  for the duration of the given op.