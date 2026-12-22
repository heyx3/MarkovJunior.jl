@markovjunior 3 begin
	# Use the @split op to design high-level structures.
	# This is the opposite of @rewrite, which works at a very low level.
    #NOTE: this requires a pretty large scene, recommend 50x30x30!
	# Our chosen scene is a pair of buildings,
    #   separated along the X axis and connected by walkways.
	
	# First define some parameters.
	@calc WalkwayWallThickness() = 1
	@calc BuildingThickness() = size(x)*0.35
	#
	@calc BuildingFloorThickness() = 1
	@calc BuildingCeilingThickness() = 1
	@calc BuildingMinRoomHeight() = 2
	@calc BuildingMinStoryHeight() = +(
		BuildingFloorThickness(),
		BuildingCeilingThickness(),
		BuildingMinRoomHeight()
	)
	@calc BuildingStoryHeightVariance() = curve(0:3, 0.125)
    #
    @calc LobbyWingLengthCutoff() = 5

    @split begin
        # Each side needs some identical layout: floor heights and walkway entrances must line up.
        # The rest of each building may vary.
        # So we will mirror the sides, using "layout" mirroring of the leaf nodes rather than individual pixels.
        # Wherever the mirroring should stop we enter a nested @split,
        #   because it's an opaque "leaf node" to the outer @split.
        ROOT => mirror(x, LevelSide, layout)

        # Note that for the rest of this layout,
        #   we're in the min-X half and getting mirrored to max-X.

        LevelSide => slice(x, BuildingArea{BuildingThickness()*2}, WalkwayArea)
        #  (note: we double BuildingThickness() because we're inside a mirror() and only see half the space)
        BuildingArea => inset([0, 0, 1], BuildingMain, BuildingBRICK)
        SPACE => 'b'
        BuildingBRICK => 'g'
        BuildingWINDOW => 'B'
        BuildingSTORY_FLOOR => 'N'
        BuildingSTORY_CEIL => 'E'
        BuildingMain => repeat(z,
            BuildingStory{each(BuildingMinStoryHeight() + BuildingStoryHeightVariance())}
        )
        BuildingStory => slice(z,
            BuildingStoryFloor{BuildingFloorThickness()},
            BuildingStoryArea,
            BuildingStoryCeiling{BuildingCeilingThickness()}
        )
        BuildingStoryFloor => slice(x, BuildingSTORY_FLOOR, BuildingBRICK{1})
        BuildingStoryCeiling => slice(x, BuildingSTORY_CEIL, BuildingBRICK{1})

        # Each building story sections off its front area for mirrored layout.
        BuildingStoryArea => slice(x, BuildingStoryUnique, BuildingStoryFrontAndSpace{3})
        BuildingStoryFrontAndSpace => slice(x, SPACE, BuildingStoryFront{1})
        #   * A front area may be a window:
        BuildingStoryFront /3 => inset([0, 1, 0], BuildingWINDOW, BuildingBRICK)
        #   * A front area may be a solid block:
        BuildingStoryFront /100 => BuildingBRICK
        #   * A front area may be a solid wall between two smaller front areas:
        BuildingStoryFront(size(y) >= 5) => slice(y, BuildingStoryFront, BuildingBRICK{w=(0.1:2.0)}, BuildingStoryFront)
        #   * A front area may be a walkway entrance, if the front is wide enough:
        BuildingStoryFront(size(y) >= 5) /10 => place(
            pixel(center=len/2,
                  size=(size(x), max(size(y)/3, 3), size(z))),
            WalkwayEntrance,
            BuildingStoryFront
        )

        # Inside each floor of both buildings, behind where walkway entrances may exist,
        #    we stop mirroring the layout -- each side may do a different thing.
        # We do this by introducing a new scope, which is a "leaf node" to the outer @split.
        BuildingStoryUnique => @split begin
            # Sometimes it's a mazelike cubicle area.
            ROOT *5 => @sequence begin
                # Build the floorplan on the bottom Z-level.
                @within_box uv(min=0, size=(1, 1, texel)) @sequence begin
                    # Maze.
                    @rewrite 1 b=>w
                    @rewrite wbb=>wgw
                    @rewrite g=>w

                    # Delete walls randomly then clean it up.
                    @rewrite area/20 b=>w
                    @rewrite begin
                        # Delete most "pillars".
                        [
                            w w w
                            w b w
                            w w w
                        ] => [
                            _ _ _
                            _ w _
                            _ _ _
                        ]  %0.8

                        # Fill or delete corner-intersections.
                        [
                            w b
                            b w
                        ] => [
                            b b
                            b b
                        ] \[ (x, y)[ (+x, +y), (+y, +x) ] ]
                        [
                            w b
                            b w
                        ] => [
                            w w
                            w w
                        ] \[ (x, y)[ (+x, +y), (+y, +x) ] ]
                    end

                    # Split the walls into different contiguous kinds, RGB.
                    @sequence repeat begin
                        @rewrite 1 begin
                            bb => RY  *3
                            bb => GY  *3
                            bb => BY *1
                        end
                        @rewrite [RGB]Yb => _[1]Y
						@rewrite [RGB]Y => _[1]
                    end
                    @rewrite b[RGB] => [2]_
                    @rewrite b => B  # Lone pillars become the tallest kind of wall.
                end

                # Extend vertically; different types are different materials/heights.
                #  1. R represents half-height tables.
                @rewrite R => S
                #  2. G represents cubicle walls.
                @rewrite Gb => EE \[ +z ]
                #  3. B represents actual walls going up to the ceiling.
                @rewrite Bb => NB \[ +z ]
                @rewrite B => N
			
				# The original floor-plan maze used white for empty and black for solid.
				@rewrite w=>b
            end

            SPACE => 'b'

            # Sometimes it uses the symmetrical Lobby layout.
            ROOT(size(x) >= 8 && size(y) >= 16)  *1  => mirror(y, LobbyHalf)
            LobbyWALL => 'S'
            LobbyHalf => slice(x, LobbyMain, LobbyFront{5:7})
            LobbyFront => [
                b b b b b b
                b b b {bS} {bS} b
                S b b b b b
                S S b b b b
                S S S b b b
                S S S S b b
                S S S S b b
                b b b b b b
                b b b b b b
                b b b b b b 
            ]
            LobbyMain => slice(y,
                LobbySidePassage{w=3, max=4},
                LobbySidePassageWall{w=1, max=3},
                LobbyWing{w=7, min=4},
                LobbySpine{w=4, min=4}
            )
            LobbySidePassage /3 => 'b'
            LobbySidePassage => slice(x,
                LobbySidePassage,
                LobbySideWall{1:2}
            )
            LobbySidePassageWall => slice(x, SPACE{w=0.1, min=2}, LobbyWALL)
            LobbySideWall => slice(y,
                SPACE,
                LobbyWALL{1:2}
            )
            LobbyWing => slice(x,
                SPACE{min=1},
                LobbyWingActualStart{w=2:5}
            )
            LobbyWingActualStart => slice(y,
                LobbyWALL{1},
                LobbyWingActual
            )
            LobbyWingActual(size(x) > LobbyWingLengthCutoff()) => slice(x,
                SPACE{w=0.5:2, min=1},
                LobbyWingOuterWall{1},
                LobbyWingActual{min=1}
            )
            LobbyWingActual(size(x) <= LobbyWingLengthCutoff() && size(y) >= 3) =>
                LobbyWingVerticalEnd
            LobbyWingActual(size(x) <= LobbyWingLengthCutoff() && size(y) < 3) =>
                SPACE
            LobbyWingVerticalEnd => slice(y,
                SPACE{w=1:3, min=1},
                LobbyWingInnerWall{1},
                SPACE{w=1:3, min=1}
            )
            LobbyWingOuterWall => slice(y,
                SPACE{w=2, min=1},
                LobbyWALL{w=5, min=1}
            )
            LobbyWingOuterWall => slice(y,
                LobbyWALL{w=5, min=1},
                SPACE{w=2, min=1}
            )
            LobbyWingInnerWall => slice(x,
                SPACE{w=1:5, min=1},
                LobbyWALL{min=1}
            )
            LobbySpine => inset(
                [ [1:min(5, size(x)/3), 0], 0, 0 ],
                LobbySpineMain,
                SPACE
            )
            LobbySpineMain => slice(y,
                SPACE{w=2},
                LobbyWALL
            )

            # Sometimes it uses the asymmetrical Cafeteria layout.
            #TODO: Implement
            Cafeteria => SPACE
        end

        #TODO: WalkwayEntrance
        WalkwayEntrance => 'Y'

        # Walkways are connected further down, after this split-grammar Op.
        WalkwayArea => 'b'
    end

    #TODO: Build and collect walkways.
end