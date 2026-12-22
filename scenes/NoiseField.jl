@markovjunior begin
	# Generates a texture using pure math functions.
	# Works in any number of dimensions.
	@pragma GuiMaterial g glass 0.1 0.8  0.5
	@pragma GuiMaterial w glass 0.3 0.9  1.0
	@pragma GuiMaterial R glass 0.5 0.3  (1, 0, 0)
	@pragma GuiMaterial Y glass 0.5 0.3  (1, 1, 0)

	# The @calc syntax allows you to define functions, parameters, macros.

	# The @math Op fills the grid based on a math expression,
	#   with access to the current pixel `value`
	#   and helpers like `cell_perlin(scale) = perlin(seed, pos(x)*scale, ...)`

	# Define the basic noise:
    @calc nScale() = 0.2
    @calc p1(s) = cell_perlin(nScale() * s, seed ⊻ 0x0a46637728)
    @calc p2(s) = cell_perlin(nScale() * s, seed ⊻ 0x0addddddd3)
    @calc rawNoise() = max(
        p1(1.0) ^ p2(1.0),
        p1(0.5) ^ p2(0.25)
    )
    # Note that calling `p1`, `p2`, or `rawNoise` is only legal inside `@math` Ops
    #   because they assume `cell_perlin()` exists.

	# Define the gradient:
	@calc verticalUV() = if ndims==2
		# Flip the V coord to match the GUI tool.
		1.0 - (pos(y) / size(y))
	else
		# Otherwise just use the last axis (e.g. Z in 3D)
		pos(ndims) / size(ndims)
	end
    @calc colorize(t) = snap_gradient(t,
        'b',
        0.3 => 'g',
        0.6 => 'w',
        0.8 => 'Y',
        0.95 => 'R'
    )

	
	# Put it all together.
    @math colorize(rawNoise() ^ lerp(0.5, 5.0, verticalUV()))
end