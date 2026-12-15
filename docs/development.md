# MarkovJunior.jl Development

Notes for working on this project.

## Setup

On the main branch, we work off the main branch of B+ (and its sub-packages).
So you should clone BplusCore, BplusApp, BplusTools, and Bplus,
  then run the following from the Julia REPL:

````julia
# Add local B+ sub-packages to B+
] activate ../Bplus.jl
] dev ../BplusCore.jl ../BplusApp.jl ../BplusTools.jl
# Add local B+ to MarkovJunior
] activate .
] dev ../Bplus.jl
````

### Skipping precompilation

We use *PrecompileTools.jl* to precompile significant amounts of algorithm code.
If you're developing this package then you'll make frequent changes and don't want precompilation.
You can disable compilation by adding the file *LocalPreferences.toml* to this project root:

````toml
[MarkovJunior]
precompile_workload = false
````

## Testing

Unit tests use the usual Julia convention of running *test/runtests.jl*.
This script invokes multiple other test scripts in the same folder.

Most features are tested through the sample scenes, but some are important to unit-test first.

## AI

A Claude skill for developing (and using) this package is built into the repo.

Code submissions are reviewed for quality regardless of AI involvement,
  but be aware I dislike the code that Opus puts out.

## Sub-packages

Occasionally I come across a real need for a feature which doesn't exist yet in Julia's package ecosystem,
  or for which the existing solutions dont fit.
In these cases I create a sub-module for it, usually in a single file,
  and let Claude agents do most of the work.
These sub-packages may be ripped out in the future.

* `DeterministicMath.jl` -- stable reimplementations of math functions,
  guaranteed to produce the same results across all machines.
  This ensures *MarkovJunior.jl* is consistent even for networked games.
* `CalcInterpreter.jl` -- a calculator parser/interpreter/precompiler, used in many Ops.
  Uses *DeterministicMath.jl* to ensure the same results on every machine.
  The precompilation feature is not recommended unless you're actually running these expressions per-pixel!

Work in these modules has relaxed code standards but still
  must expose a reasonable API to the rest of the project.

## Building standalone binaries

We use the standard Julia project *PackageCompiler.jl* to compile the three main products:

* Executable running the GUI tool
* ~~C-like DLL to use the core library features, plus a C/C++ header~~
* Executable exposing the DLL functionality through an IPC protocol, plus data files to provide important constants

The build pipeline is encapsulated in *scripts/compile_standalone.jl*.
Simply run that script with either `-exe` or `-dll` (both exe's are produced at once).

### `nvpatch` workaround

In the GUI tool, due to the use of *Bplus.jl*, we need to run on discrete GPU's instead of integrated ones.
The best way to ensure graphics drivers know this is to export specific constants in the compiled executable.
Unfortunately there's no way to do that through *PackageCompiler.jl*, so we use an external tool
  [called `nvpatch`](https://github.com/toptensoftware/nvpatch).

If you build this project into an executable without `nvpatch` installed, you'll get a stern warning.
Users of the GUI tool will have to force the discrete GPU themselves
    through Nvidia's Control Panel (or AMD's equivalent) to avoid errors on tool startup.

### Linking with the dll: `GenLibFromDll`

PackageCompiler generates a DLL for us, [but not the .lib file](https://github.com/JuliaLang/PackageCompiler.jl/issues/687) needed to link it to our headers!
Fortunately it is possible to *generate* a .lib by examining what's exposed in the dll and working backwards.
So, after compilation we use a tool which does exactly this: [GenLibFromDll](https://github.com/KHeresy/GenLibFromDll).
A specific version is directly embedded in this repo under the *scripts/* folder, to prevent link rot.

`GenLibFromDll` depends on Visual Studio Build Tools, so you need those installed.
If you don't have them (or are building for a different OS) you'll get a descriptive error message,
  warning you that there is no easy way for users to link with the DLL.

## Optimizing the standalone builds

As explained [in the main Readme](../README.md#quirks-of-this-library),
  Julia needs to keep a whole compiler in its runtime
  and pulls in very broad sub-packages which bloat the binaries.

To get around the need for a compile, make your own Julia package
  which takes ours (and any others) as a dependency.
Define and precompile your own algorithms as desired.
Finally, compile that library the same way we build ours.
At that point the door is potentially open to a static, only-AoT-compiled build (mobile-friendly)!
Unfortunately AoT Julia builds are uncommon and a bit of an open problem, AFAIK.

To get around the bloated size, cut out the GUI tool and its numerous dependencies.
In particular the `Bplus` dependency could be reduced to just `BplusCore`.
We have future plans to separate the GUI tool into its own project.

Another trick is, when building your library, pass `filter_stdlibs=true` in to *PackageCompiler.jl*.
It can shrink things even further, but look out for runtime crashes due to missing libs.
Those can be fixed by adding those libs as a direct dependency.
