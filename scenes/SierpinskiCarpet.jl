# A popular square 2D fractal
#   which recursively splits a region into thirds and deletes the middle.
# For best results, use a power of 3 for the size (e.g. 243x27).
@markovjunior 2 'M' begin
	@split begin
		Empty => 'E'
		Solid => 'N'

		ROOT(size_min() < 3) => Solid
		ROOT(size_min() >= 3) => slice(x, YSide, YMid, YSide)

		YSide => slice(y, ROOT, ROOT, ROOT)
		YMid => slice(y, ROOT, Empty, ROOT)
	end
end