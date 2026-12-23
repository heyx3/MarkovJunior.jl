"
A reimplementation of [https://github.com/mxgmn/MarkovJunior](mxgmn/MarkovJunior).

To run the GUI editor/player, simply call `markovjunior_run_gui()`.

# Usage within Julia

An algorithm instance can be defined with the macro `@markovjunior [options] begin ... end`.
The specific syntax is already [documented elsewhere](docs/dsl.md).
To parse the algorithm from a string (or existing AST), call `markov_algo_parse(source)`.

The algorithm runs as a coroutine within its own Task.
Start the task with `commsChannel::AlgoCommsChannel = markov_algo_run(algo, initial_state_or_resolution, [tick_settings]; ...)`
The `MarkovTickSettings` struct allows you to control how the algorithm runs, and can even be changed during the run.
For example you can signal the algorithm to cancel itself with `ticking.cancel_algo = true`,
  or fast-forward to the end by setting `ticking.skip_tagged_events = SkipTaggedEvents.all_skippable` and
  `ticking.min_tick_priority = 99999999`.

The returned `Channel` is used to communicate with the coroutine;
  it's recommended to use `markov_algo_complete()` or `markov_algo_next()` to do that for you,
  but you can also control it manually through the protocol outlined in `markov_algo_run()`.
You can cancel the algorithm by simply closing the channel,
  or for a faster/cleaner finish (avoiding `catch` blocks) update its `MarkovTickSettings` as mentioned above.

In between some ticks are special tagged events.
There are a few important built-in events, and you can dispatch custom ones at certain points in your algorithm.
Built-in tags are stored in the following global variables:

* `TAG_ALGO_STARTING` for when the algorithm is about to start running.
* `TAG_PUSH_GRID` for when a new grid becomes the current one.
The first is the initial grid, immediately before `TAG_ALGO_STARTING`;
  after that it means an Op has started working in a temporary grid, separate from the current one.
* `TAG_NEW_GRID` for when an Op has reallocated (resized) the current grid.
* `TAG_POP_GRID` for when an Op is done with its temporary grid, and goes back to the previous one.
* `TAG_ALGO_COMPLETED` for when the algorithm completes successfully and is about to deallocate the grid.
* `TAG_ALGO_CANCELED` for when you canceled the algorithm and it's about to deallocate the grid.

# GUI runner Tool

Normally an OpenGL GUI tool is also available to test/debug the algorithm,
  which you can run with `markovjunior_run_gui()`.

To eliminate this tool and its assets and the use of folders at `pwd()`,
  set the environment variable `JMJ_BUILD_WITH_TOOL` to 0.

# IPC runner Tool

To let game engines and other tools use this library, run this package as its own process
  executing `markovjunior_run_ipc(...)`.
Then connect to its *named pipe* and implement the communication protocol outlined in the readme.
"
module MarkovJunior

using Random, Setfield, Profile, Printf, Sockets
const System = Base.Sys

using MacroTools, HybridStructs, NamedTupleTools, ConcurrentUtilities
using OrderedCollections, StaticArrays, DataStructures, Statistics, Combinatorics
using StructTypes, JSON3, ArgParse, PrecompileTools
using GLFW, CImGui, CSyntax
const LibCImGui = CImGui.LibCImGui

using Bplus; @using_bplus

include("compatibility.jl")


@make_toggleable_asserts markovjunior_
@decentralized_module_init
const BUILT_WITH_TOOL = parse(Bool, get(ENV, "JMJ_BUILD_WITH_TOOL", "1"))


# Custom dependencies:
include("DeterministicMath.jl")
include("CalcInterpreter.jl")
using .DeterministicMath, .CalcInterpreter

# Core library:
include("utils.jl")
include("cells.jl")
include("allocator.jl")
include("algo.jl")
include("dsl.jl")
include("thresholds.jl")
include("boxes.jl")
include("algo_interfaces.jl")
include("op_rewrite.jl")
include("op_math.jl")
include("op_fill.jl")
include("op_sequence.jl")
include("op_event.jl")
include("op_scale.jl")
include("op_within_box.jl")
include("op_within_regions.jl")
include("op_split.jl"); using .OpSplit
include("bias_temperature.jl")
include("bias_field.jl")
export @markovjunior, markov_algo_parse,
       MarkovAlgorithm, MarkovTickSettings,
       markov_algo_run, markov_algo_next, markov_algo_complete, markov_algo_cleanup,
       CalcMacro, calc_macro_parse
include("precompile_core.jl")

# Tooling:
if BUILT_WITH_TOOL
    include("tool_files.jl")
    include("tool_render_3D.jl")
    include("tool_gui.jl")
    include("tool_main.jl")
    export markovjunior_run_gui
end

# Library:
include("ipc_interface.jl")
export markovjunior_run_ipc

end # module