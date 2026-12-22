# A popular square 3D fractal
#   which recursively splits a region into thirds and deletes the middle.
# For best results, use a power of 3 for the size (e.g. 243x27x81).
@markovjunior 3 'M' begin
	@pragma GuiMaterial N metal 0.76  (0.75,0.5,0.2)

	@split begin
		Empty => 'b'
		Solid => 'N'

		ROOT(size_min() < 3) => Solid
		ROOT(size_min() >= 3) => slice(x, YSide, YMid, YSide)

		YSide => slice(y, ZSide, ZMid, ZSide)
		YMid => slice(y, ZMid, Empty, ZMid)

		ZSide => slice(z, ROOT, ROOT, ROOT)
		ZMid => slice(z, ROOT, Empty, ROOT)
	end
end