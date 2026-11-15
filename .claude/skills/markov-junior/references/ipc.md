# IPC interface

The way to use MarkovJunior from another program (the C DLL is deprecated): Julia's dependency tree causes
DLL hell inside large codebases like Unreal Engine, so instead a separate **IPC process** runs Julia and the
host program talks to it over a **named pipe** (a two-way binary stream, like a local TCP socket but faster).

The source of truth is the README (*Through the IPC* and *IPC Protocol*) and the doc-strings in `src/ipc_interface.jl`
and `src_cpp/*.hpp`. This file is the condensed form.

> The protocol works but is **still subject to change**. The pipe name (`MarkovJunior.IPC_PIPE_NAME`, currently
> `jmj_ipc_2`) ends in a number that is incremented on every breaking change.
> There are no race checks: never let two connections update the same algorithm state at once.

## Integrating into another program

### 1. Build the products

```bash
julia scripts/compile_standalone.jl -exe     # PackageCompiler build; output goes to locals/build-exe/
julia scripts/compile_standalone.jl -data    # only the headers/assets, no compilation
```

| Output folder | Contents |
|---|---|
| `bin/` | `JMarkovJunior_IPC` (the IPC server) and `JMarkovJunior_GuiTool` |
| `include/` | generated `jmj_ipc.h` / `jmj_ipc.hpp` (pipe name, default size caps, stdout start/stop codes, mutable-event prefix), `jmj_consts.h` / `.hpp` / `.json` (cell colors/chars/names, tick priorities), plus the hand-written C++ headers `jmj_connection.hpp` and `jmj_process.hpp` |
| `src/` | `jmj_connection.cpp` and `jmj_process.cpp` (from `src_cpp/`) |

To develop without building an exe, run the server straight from source: `julia scripts/run_ipc.jl`, or call
`markovjunior_run_ipc(block_calling_thread::Bool; allow_kill_message, safety_caps, pipe_name, server_is_ready_callback)`
from a Julia REPL/script. A non-blocking call returns the server object; `close` it to refuse new clients.

### 2. Add the C++ client library (optional but recommended)

Put `include/` on the include path and compile the two `.cpp` files into your project (C++20). It works in plain C++
and in Unreal (auto-detected from the `UE_BUILD_*` macros: Unreal strings, logging and `checkf` are used instead).
Override `JMJ_ASSERT` / `JMJ_MODULE_EXPORT` before including if your build needs it.

* **`jmj::ipc::ProcessManager`** launches and watches the IPC exe on a background thread, and kills it when destroyed.
  `ProcessSettings`: `ExecutablePath`, `Arguments`, `Hidden` (no console window on Windows),
  `ReuseExistingServer` (default `true`: if the pipe already exists, e.g. a server running in a Julia REPL, connect to
  that instead of launching one) and `StderrLineHandler` (receives the server's log lines on a background thread).
  `GetState()` is `Booting` / `Ready` / `Dying` / `Dead`; `WaitUntilReady(timeout)` blocks until clients are accepted.
* **`jmj::ipc::PipeConnection`** is a **per-thread singleton**: `PipeConnection::GetOrMakeThreadLocal()`,
  and every call on it must stay on that thread. Before the first connection you may set the statics
  `ClientLoggingName()`, `UsedPipeName()` (must then also be passed to the exe as its positional argument) and
  `ErrorHandler()` (called on fatal IPC errors such as a dead server, after which the program aborts).
  Destroy the `ProcessManager` only after you're done with every connection.

```cpp
jmj::ipc::ProcessManager process({ .ExecutablePath = "path/to/JMarkovJunior_IPC.exe" });
process.WaitUntilReady();
const auto& pipe = jmj::ipc::PipeConnection::GetOrMakeThreadLocal();

auto algo = pipe.ParseAlgorithm(source);                  // variant<Handle_t, u8string error message>
auto state = pipe.StartAlgorithmRun(std::get<0>(algo), resolution /*e.g. {64, 64}*/, seedBytes);
std::u8string tag;
for (;;) {                                                // nullopt = run until the next @event or the end
    auto result = pipe.TickAlgorithm(*state, std::nullopt, tag);
    if (result == jmj::ipc::TickResult::AlgoCompleted) break;
    // TaggedEvent: `tag` is the event name; read (and for `!` events, write) the grid here
}
std::vector<int> res;   pipe.GetCurrentResolution(*state, res);   // may differ from what you started with
std::vector<jmj::ipc::Pixel_t> grid(/* product of res */);   pipe.ReadCurrentGrid(*state, grid);
pipe.CancelAlgorithmRun(*state);   pipe.DestroyAlgorithm(std::get<0>(algo));
```

`TickSettings` (passed at start): `MinPriorityLevel` (default `TickPriorityHigh`; use a low value for animation) and
`IsAnimationRender`. Grids are one byte per pixel, **first axis (X) innermost**; colors are the cell codes from SKILL.md.

### 3. Or write your own client

Any language with named-pipe access works: follow *Framing* and *Messages* below, and take the constants
(pipe name, start/stop codes, size caps, mutable-event prefix) from the generated `jmj_ipc.*` / `jmj_consts.json`.

### Process lifecycle and CLI

* The pipe path is `\\.\pipe\<name>` on Windows and `/tmp/<name>` elsewhere.
* The exe's `--help` lists its options: `--max-grid-dims`, `--max-grid` (bytes), `--max-algo` (source bytes),
  `--max-client-name`, `--allow-kill-msg` (enables message 7), `--debug` (verbose logging), and an optional
  positional pipe name.
* On stdout it writes two 4-byte uints: the **start** code (42) once the pipe accepts clients, and the **stop** code
  (999) once it doesn't any more. Everything else it logs goes to stderr.
  Once it has stopped accepting *and* all clients have disconnected, the process exits on its own.
* To shut it down: send message 7 (needs `--allow-kill-msg`), then disconnect. `ProcessManager` handles all of this.
* Servers started through `markovjunior_run_ipc` have default safety caps (grid dimensions/bytes, algorithm source
  size, client name size); requests over them fail.
* Client algo states and parsed algorithms are **not** cleaned up on disconnect, unless the client
  took ownership of them with message 8 / 9 (then they are destroyed when it disconnects).

Reference implementations: the C++ client in `src_cpp/` and the Julia client in `test/ipc.jl`.

## Framing

**Handshake** (once, on connect): send a cosmetic client name, UTF-8, used only for logging and not
required to be unique. Null terminator optional.

1. `UInt32` byte-length of the name
2. the name bytes

**Per message**, in a loop:

1. `UInt32` message type (the IDs below)
2. that message's parameters
3. read a `UInt8` bool: did it succeed?
4. on success, read the message's output
5. on failure, most messages write nothing more; a few write an **error string**:
   1. `UInt32` string length
   2. the string bytes, UTF-8 **with** a null terminator

Disconnect by simply closing your end.

## Messages

### 1: Parse a new algorithm

* Write `UInt32` length of the algorithm string, then its bytes (UTF-8, null terminator optional).
* Read success flag.
* Success: `UInt32` algorithm ID. Failure: an error string.

### 2: Destroy a parsed algorithm

* Write `UInt32` algorithm ID.
* Read success flag.

### 3: Start running an algorithm

No limit on simultaneous runs.

1. `UInt32` algorithm ID
2. `UInt32` number of grid dimensions
3. `UInt32` resolution per dimension
4. **Read** a success flag for whether a grid of that size is allowed; if not, stop here.
5. `UInt8` bool: am I supplying an initial grid state?
6. If so, the grid bytes (same memory order as a download, message 6)
7. `UInt32` byte-count of the RNG seed
8. the seed bytes
9. `UInt32` minimum tick priority that counts as a tick
   (1-2 for animation rendering, 3-4 for practical use)
10. `UInt8` flag: is this for animation? (encourages Ops to follow Biases even where it doesn't change
    the final state)
11. Read success flag.
12. Success: `UInt32` ID of the new algo state.

### 4: Destroy an algorithm run

* Write `UInt32` algo state ID.
* Read success flag.

### 5: Step a run forward

1. `UInt32` running state ID
2. How to step, one of:
   * **N ticks** (or until the first tagged event): `UInt8(0)`, `UInt32(lowest_tick_priority)`
     (capped below by the min priority given at start), `UInt32(n_ticks)`
   * **Until the first tagged event**: `UInt8(1)`
   * **Run to completion**: `UInt8(2)`
3. Read success flag; on failure your parameters were bad, stop here.
4. Read the result:
   1. `UInt8` bool: did the algorithm finish?
   2. If not finished, `UInt8` bool: did we hit a tagged event?
   3. If so, read the tag as an error-format string.

Built-in tagged events (algorithm started / new grid allocated / algorithm completed) are handled
internally and never surface here; you only see your own `@event` tags.

### 6: Download the current grid

1. Write `UInt32` running state ID.
2. Read success flag; failure means the state ID is invalid.
3. `UInt32` number of dimensions, which **may differ** from what you started with, depending on the algorithm.
4. `UInt32` resolution per dimension, likewise **may differ**.
5. The grid bytes: one byte per pixel, total = product of the resolutions,
   with the **first axis (X) innermost**.

### 7: Stop accepting new clients

The server must have been started with support for this (`allow_kill_message=true`, or the exe's `--allow-kill-msg`).

1. Read success flag. It only fails when unsupported; redundant calls always succeed.
2. On success, if running as the standalone exe, the process dies once all existing clients disconnect.

### 8: Take ownership of an algorithm

* Write `UInt32` algorithm ID. Read success flag (fails if the ID doesn't exist).
* On success, the algorithm is destroyed when this client disconnects.

### 9: Take ownership of a running state

* Write `UInt32` algo state ID. Read success flag (fails if the ID doesn't exist).
* On success, the state is destroyed when this client disconnects.

### 10: Upload a grid

Only valid while the run is paused at a mutable (`@event !Name`) tag.

1. Write `UInt32` running state ID.
2. Write `UInt32` byte-count; it must equal the current grid's size in bytes.
3. Read success flag; on failure (bad ID, not paused at a mutable event, wrong size), stop here.
4. Write the grid bytes (same layout as message 6).
5. Read a final success flag.

### 11: Query a grid's resolution

1. Write `UInt32` running state ID.
2. Read success flag.
3. `UInt32` number of dimensions, then `UInt32` resolution per dimension.
