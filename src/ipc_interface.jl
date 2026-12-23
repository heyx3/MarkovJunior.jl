# Exposes RPC calls through a named pipe.
# Everything here is prefixed "ipc_".

"
The number at the end indicates the version;
  if we make a breaking change to the protocol then it will be incremented.
"
const IPC_PIPE_NAME = "jmj_ipc_2"

ipc_pipe_path(name = IPC_PIPE_NAME) = if Sys.iswindows()
    "\\\\.\\pipe\\$name"
else
    "/tmp/$name"
end

const IPC_Handle = UInt32

# Parsed algorithms are stored in a global lookup by unique ID.
const IPC_ALGO_LOOKUP = Dict{IPC_Handle, MarkovAlgorithm}()
const IPC_ALGORITHM_LOCKER = ReadWriteLock()
IPC_NEXT_ALGO_ID::IPC_Handle = 1
ipc_get_algorithm(id::IPC_Handle)::Optional{MarkovAlgorithm} = lock_read(IPC_ALGORITHM_LOCKER) do
    return get(IPC_ALGO_LOOKUP, id, nothing)
end
ipc_add_algorithm(algo::MarkovAlgorithm)::IPC_Handle = lock_write(IPC_ALGORITHM_LOCKER) do
    global IPC_NEXT_ALGO_ID
    id = IPC_NEXT_ALGO_ID
    IPC_ALGO_LOOKUP[id] = algo

    IPC_NEXT_ALGO_ID += one(IPC_Handle)
    return id
end
ipc_remove_algorithm(id::IPC_Handle)::Optional{MarkovAlgorithm} = lock_write(IPC_ALGORITHM_LOCKER) do
    result = get(IPC_ALGO_LOOKUP, id, nothing)
    delete!(IPC_ALGO_LOOKUP, id)
    return result
end

# Running algorithms are managed in a similar way.
"A running algorithm, managed by the IPC server"
struct IpcState
    algo::MarkovAlgorithm
    grid::CellGrid
    channel::AlgoCommsChannel

    has_ended::Bool
    is_paused_at_mutable_event::Bool
end
const IPC_STATE_LOOKUP = Dict{IPC_Handle, IpcState}()
const IPC_STATE_LOCKER = ReadWriteLock()
IPC_NEXT_STATE_ID::IPC_Handle = 1
ipc_get_state(id::IPC_Handle)::Optional{IpcState} = lock_read(IPC_STATE_LOCKER) do
    return get(IPC_STATE_LOOKUP, id, nothing)
end
ipc_add_state(algo::MarkovAlgorithm, @nospecialize(grid::CellGrid), channel::AlgoCommsChannel)::IPC_Handle = lock_write(IPC_STATE_LOCKER) do
    global IPC_NEXT_STATE_ID
    id = IPC_NEXT_STATE_ID
    IPC_STATE_LOOKUP[id] = IpcState(algo, grid, channel, false, false)

    IPC_NEXT_STATE_ID += one(IPC_Handle)
    return id
end
"Replaces the given state with the output of your lambda; returns whether the state exists"
ipc_modify_state(modify, id::IPC_Handle)::Bool = lock_write(IPC_STATE_LOCKER) do
    state = get(IPC_STATE_LOOKUP, id, nothing)
    if isnothing(state)
        return false
    end

    IPC_STATE_LOOKUP[id] = modify(state)::IpcState
    return true
end
ipc_update_state_grid(id::IPC_Handle, @nospecialize(new_grid::CellGrid))::Bool = ipc_modify_state(id) do state
    @set! state.grid = new_grid
end
ipc_mark_state_has_ended(id::IPC_Handle)::Bool = ipc_modify_state(id) do state
    @set! state.has_ended = true
end
ipc_set_state_at_mutable_event(id::IPC_Handle, value::Bool)::Bool = ipc_modify_state(id) do state
    @set! state.is_paused_at_mutable_event = value
end
ipc_remove_state(id::IPC_Handle)::Optional{IpcState} = lock_write(IPC_STATE_LOCKER) do
    result = get(IPC_STATE_LOOKUP, id, nothing)
    delete!(IPC_STATE_LOOKUP, id)
    return result
end

@kwdef struct IpcSafetyCaps
    max_grid_dimensions::Int = 64
    max_grid_byte_size::Int = (1024 ^ 3) * 2
    max_algo_string_len::Int = 1024 ^ 2
    max_client_name_len::Int = 2048
end
const IPC_DEFAULT_SAFETY_CAPS = IpcSafetyCaps()


const IPC_MAIN_START_CODE = UInt32(42)
const IPC_MAIN_STOP_CODE = UInt32(999)


"Internal macro to help with debug logging."
macro ipc_debug_log(args...)
    return :(
        $(esc(:DebugMode)) && println(stderr,
            $(esc(:client_name)), "|",
            $(esc.(args)...)
        )
    )
end

function ipc_client_loop(client_name, channel, server,
                         safety_caps::IpcSafetyCaps, ::Val{DebugMode}
                        )::Nothing where {DebugMode}
    managed_algos = Set{IPC_Handle}()
    managed_states = Set{IPC_Handle}()
    try
        while true
            msg_idx = read(channel, UInt32)
            # Message 1: Parse a new Algorithm
            if msg_idx == 1
                @ipc_debug_log "M: Parsing new Algorithm..."
                str_len = read(channel, UInt32)
                @ipc_debug_log "    algo is " str_len " bytes"

                if str_len > safety_caps.max_algo_string_len
                    err_msg = "Algorithm source is longer than $(safety_caps.max_algo_string_len) chars!"
                    println(stderr, client_name, "|    ", err_msg, " Not allowed; parsing fails")

                    for i in 1:str_len
                        read(channel, UInt8)
                    end
                    write(channel, zero(UInt8))

                    err_str_bytes = codeunits(err_msg)
                    write(channel, convert(UInt32, length(err_str_bytes) + 1))
                    write(channel, err_str_bytes)
                    write(channel, zero(UInt8))
                else
                    str_bytes = Vector{UInt8}(undef, str_len)
                    read!(channel, str_bytes)

                    # Remove the null-terminator if necessary.
                    if !isempty(str_bytes) && iszero(str_bytes[end])
                        deleteat!(str_bytes, length(str_bytes))
                    end
                    algo_src = String(str_bytes)

                    # Execute the parser.
                    result = try
                        markov_algo_parse(algo_src)
                    catch e
                        "Failed to parse algorithm! $(sprint(showerror, e))"
                    end

                    # Send/log the results.
                    if result isa MarkovAlgorithm
                        @ipc_debug_log "        Parsing successful"
                        write(channel, one(UInt8))

                        handle = ipc_add_algorithm(result)
                        write(channel, handle)
                    else
                        @ipc_debug_log "        " result
                        write(channel, zero(UInt8))

                        # Write the error message with a null-terminator.
                        err_str_bytes = codeunits(result)
                        write(channel, convert(UInt32, length(err_str_bytes) + 1))
                        write(channel, err_str_bytes)
                        write(channel, zero(UInt8))
                    end
                end
            # Message 2: Close a parsed Algorithm (not affecting current runs)
            elseif msg_idx == 2
                @ipc_debug_log "M: Closing a parsed Algorithm..."
                algo_id = read(channel, IPC_Handle)
                @ipc_debug_log "    Algo " algo_id
                result = ipc_remove_algorithm(algo_id)
                @ipc_debug_log "    result: " exists(result)
                write(channel, convert(UInt8, exists(result)))
            # Message 3: Start an algorithm run
            elseif msg_idx == 3
                @ipc_debug_log "M: Start running an Algorithm..."

                algo_id = read(channel, IPC_Handle)
                @ipc_debug_log "    Algo " algo_id

                n_dims = read(channel, UInt32)
                # If given an absurd number of dimensions, we should avoid even allocating an array to hold the resolution.
                if n_dims > safety_caps.max_grid_dimensions
                    println(stderr, client_name,
                            "|   ERROR: Requested ", n_dims, " dimensions, over the cap of ", safety_caps.max_grid_dimensions)
                    dummy_resolution = Vector{UInt32}(undef, 1)
                    for i in 1:n_dims
                        read!(channel, dummy_resolution) # Discard each dimension
                    end
                    write(channel, zero(UInt8))
                else
                    a_size = Vector{UInt32}(undef, n_dims)
                    @ipc_debug_log "    Dims " n_dims
                    read!(channel, a_size)
                    @ipc_debug_log "    Size " Int.(Tuple(a_size))

                    if prod(convert.(Ref(UInt), a_size)) > safety_caps.max_grid_byte_size
                        println(stderr, client_name, "|    ERROR: requested too large a grid (",
                                        a_size, " == ", prod(a_size), ") and the request will fail")
                        write(channel, zero(UInt8))
                    else
                        write(channel, one(UInt8))

                        # Read initial grid state (if applicable).
                        has_initial_grid = !iszero(read(channel, UInt8))
                        initial_grid::Optional{Array{UInt8, convert(Int, n_dims)}} = if has_initial_grid
                            @ipc_debug_log "    Provided an initial grid; reading now"
                            #TODO: Re-use an allocation for this
                            a = Array{UInt8, convert(Int, n_dims)}(undef, a_size...)
                            read!(channel, a)
                            a
                        else
                            nothing
                        end

                        # Read RNG seeds.
                        n_seed_bytes = read(channel, UInt32)
                        @ipc_debug_log "    Seed bytes " n_seed_bytes
                        seed_bytes::Vector{UInt8} = if n_seed_bytes == 0
                            [ rand(UInt8), rand(UInt8), rand(UInt8), rand(UInt8) ]
                        else
                            read(channel, n_seed_bytes)
                        end
                        @ipc_debug_log "    Seed: " Tuple(seed_bytes)

                        # Set up tick settings.
                        min_tick_priority = read(channel, UInt32)
                        is_animated_u8 = read(channel, UInt8)
                        ticking = MarkovTickSettings(min_tick_priority)
                        if is_animated_u8 == 1
                            push!(ticking.animated, true)
                        elseif is_animated_u8 != 0
                            println(stderr, client_name, "|    ERROR: is_animated flag was not 0 or 1, but ",
                                            convert(Int, is_animated_u8), ". Treating it as 0...")
                        end

                        # Execute the start operation.
                        algo = ipc_get_algorithm(algo_id)
                        if !exists(algo)
                            println(stderr, client_name, "|    ERROR: Algorithm handle ", algo_id, " not found")
                            write(channel, zero(UInt8))
                        else
                            try
                                run_channel::AlgoCommsChannel = markov_algo_run(
                                    algo,
                                    has_initial_grid ? initial_grid : Tuple(a_size),
                                    ticking,
                                    seeds=seed_bytes
                                )
                                @ipc_debug_log "    Just started running!"

                                # Move the algorithm forward until we've got a reference to the initial grid.
                                grid::Optional{CellGrid} = nothing
                                while isnothing(grid)
                                    put!(run_channel, zero(Int))
                                    next_tick = take!(run_channel)
                                    @ipc_debug_log "    While looking for initial grid, got " next_tick
                                    if next_tick in CHANGING_GRID_TAGS
                                        grid = take!(run_channel)
                                    end
                                end

                                handle = ipc_add_state(algo, grid, run_channel)

                                @ipc_debug_log "    Run handle is " handle
                                write(channel, one(UInt8))
                                write(channel, handle)
                            catch e
                                println(stderr, client_name, "|    ERROR: ", sprint(showerror, e))
                                write(channel, zero(UInt8))
                            end
                        end
                    end
                end
            # Message 4: Destroy a running state
            elseif msg_idx == 4
                @ipc_debug_log "M: Destroy a running state..."
                state_id = read(channel, IPC_Handle)
                @ipc_debug_log "     State=" state_id

                result = ipc_remove_state(state_id)
                if exists(result)
                    @ipc_debug_log "     Successful"
                    write(channel, one(UInt8))
                    if result.has_ended
                        put!(result.channel, 0)
                    else
                        close(result.channel) # Will trigger an exception upon the algo's next tick,
                                             #    which is then handled appropriately
                    end
                else
                    println(stderr, client_name, "|    ERROR: state with that ID doesn't exist")
                    write(channel, zero(UInt8))
                end
            # Message 5: Advance the algorithm forward
            elseif msg_idx == 5
                @ipc_debug_log "M: Step forward..."
                state_id = read(channel, IPC_Handle)
                @ipc_debug_log "     state=" state_id

                # Get the type of tick logic to run.
                tick_type_code = read(channel, UInt8)
                (tag_cutoff::Symbol, tick_cutoff::Int, tick_count::Int) = if tick_type_code == 0 # Normal tick
                    cutoff_priority = read(channel, UInt32)
                    tick_count = read(channel, UInt32)
                    @ipc_debug_log "    $tick_count ticks of priority $cutoff_priority+"
                    (:all, cutoff_priority, tick_count)
                elseif tick_type_code == 1 # Tagged event
                    @ipc_debug_log "    tagged events"
                    (:all, typemax(Int), typemax(Int))
                elseif tick_type_code == 2 # Run to completion
                    @ipc_debug_log "    completion"
                    (:completion, typemax(Int), typemax(Int))
                else
                    println(stderr, client_name, "|    Invalid tick mode ", tick_type_code)
                    (:error, typemax(Int), typemax(Int))
                end

                # Execute the tick(s).
                state_query_result = ipc_get_state(state_id)
                if isnothing(state_query_result)
                    println(stderr, client_name, "|    Unknown state ID: ", state_id)
                    write(channel, zero(UInt8))
                elseif tag_cutoff == :error
                    write(channel, zero(UInt8))
                else
                    grid = state_query_result.grid
                    state_channel = state_query_result.channel
                    algo_finished::Bool = state_query_result.has_ended
                    user_request_finished::Bool = false
                    reported_tag::Optional{Symbol} = nothing
                    ipc_set_state_at_mutable_event(state_id, false)
                    if !algo_finished
                        (tick_count > 0) && while true
                            # Tick and accept the result.
                            put!(state_channel, zero(Int))
                            next_tick_data = take!(state_channel)

                            if next_tick_data isa Int
                                if next_tick_data >= tick_cutoff
                                    tick_count -= 1
                                    if tick_count <= 0
                                        @ipc_debug_log "    Hit tick limit!"
                                        user_request_finished = true
                                        break
                                    end
                                end
                            elseif next_tick_data isa Symbol
                                # If the algorithm was just emitting a 'start' tag, ignore it.
                                if next_tick_data != TAG_ALGO_STARTING
                                    # If the algorithm completed, we must finish the tick.
                                    if next_tick_data == TAG_ALGO_COMPLETED
                                        algo_finished = true
                                        user_request_finished = tag_cutoff in (:all, :completion)
                                        reported_tag = next_tick_data
                                        ipc_mark_state_has_ended(state_id)
                                        break
                                    end
                                    # If the algorithm switched to a different grid, store it.
                                    if next_tick_data in CHANGING_GRID_TAGS
                                        grid = take!(state_channel)
                                        ipc_update_state_grid(state_id, grid)
                                    end
                                    # Reallocations aren't reported to the user.
                                    if next_tick_data == TAG_NEW_GRID
                                        @ipc_debug_log "    Grid was reallocated"
                                    # If the user wanted any tagged event, then we're done.
                                    elseif tag_cutoff == :all
                                        user_request_finished = true
                                        reported_tag = next_tick_data
                                        break
                                    else
                                        @ipc_debug_log "    Skimming over tagged event '$next_tick_data'"
                                    end
                                end
                            else
                                error("Unhandled ", typeof(next_tick_data), ": ", next_tick_data)
                            end
                        end
                    end
                    ipc_set_state_at_mutable_event(
                        state_id,
                        exists(reported_tag) && is_mutable_event_tag(reported_tag)
                    )

                    # Report to the user what happened.
                    @ipc_debug_log "    Algo $((algo_finished ? "has finished!" : (exists(reported_tag) ? "hit tagged event '$reported_tag'" : "isn't done yet")))"
                    write(channel, one(UInt8))
                    write(channel, convert(UInt8, algo_finished))
                    if !algo_finished
                        write(channel, convert(UInt8, exists(reported_tag)))
                        if exists(reported_tag)
                            # Julia lets us write a Symbol's string representation directly to stream,
                            #    but without the null-terminator.
                            write(channel, convert(UInt32, sizeof(reported_tag) + 1))
                            write(channel, reported_tag)
                            write(channel, zero(UInt8))
                        end
                    end
                end
            # Message 6: Download the grid
            elseif msg_idx == 6
                @ipc_debug_log "M: Download the grid..."
                state_id = read(channel, UInt32)
                @ipc_debug_log "     State=" state_id

                result = ipc_get_state(state_id)
                if exists(result)
                    @ipc_debug_log "     Successful"
                    write(channel, one(UInt8))
                    (; grid) = result

                    write(channel, convert(UInt32, ndims(grid)))
                    for s in size(grid)
                        write(channel, convert(UInt32, s))
                    end
                    write(channel, grid)
                else
                    println(stderr, client_name, "|    ERROR: state with that ID doesn't exist")
                    write(channel, zero(UInt8))
                end
            # Message 7: Kill server thread
            elseif msg_idx == 7
                @ipc_debug_log "M: Kill server thread..."
                if isnothing(server)
                    println(stderr, "Client \"", client_name, "\" asked to kill the server thread but that's not allowed.")
                    write(channel, zero(UInt8))
                elseif isopen(server)
                    println(stderr, "Client \"", client_name, "\" killed the server thread! No more clients can connect.")
                    close(server)
                    write(channel, one(UInt8))
                else
                    println(stderr, "Client \"", client_name, "\" tried to kill the server thread but it's already dead")
                    write(channel, one(UInt8))
                end
            # Message 8: Take ownership of an algorithm
            elseif msg_idx == 8
                @ipc_debug_log "M: Take ownership of algorithm..."
                algo_id = read(channel, UInt32)
                @ipc_debug_log "     Algo=" algo_id

                result = ipc_get_algorithm(algo_id)
                if exists(result)
                    @ipc_debug_log "     Successful"
                    write(channel, one(UInt8))
                    push!(managed_algos, algo_id)
                else
                    println(stderr, client_name, "|    ERROR: algo with that ID doesn't exist")
                    write(channel, zero(UInt8))
                end
            # Message 9: Take ownership of a running algo-state
            elseif msg_idx == 9
                @ipc_debug_log "M: Take ownership of state..."
                state_id = read(channel, UInt32)
                @ipc_debug_log "     State=" state_id

                result = ipc_get_state(state_id)
                if exists(result)
                    @ipc_debug_log "     Successful"
                    write(channel, one(UInt8))
                    push!(managed_states, state_id)
                else
                    println(stderr, client_name, "|    ERROR: state with that ID doesn't exist")
                    write(channel, zero(UInt8))
                end
            # Message 10: write a new grid-state
            elseif msg_idx == 10
                @ipc_debug_log "M: Write to the grid (better be during a mutating tagged event...)"
                state_id = read(channel, UInt32)
                n_incoming_bytes = read(channel, UInt32)
                @ipc_debug_log "    State=" state_id ";  IncomingBytes=" n_incoming_bytes

                result = ipc_get_state(state_id)
                if isnothing(result)
                    println(stderr, client_name, "|    ERROR: state with that ID doesn't exist")
                    write(channel, zero(UInt8))
                elseif !result.is_paused_at_mutable_event
                    println(stderr, client_name, "|    ERROR: state isn't paused at a mutable event (one whose tag starts with '", MUTABLE_EVENT_TAG_PREFIX, "')")
                    write(channel, zero(UInt8))
                elseif length(result.grid) != n_incoming_bytes
                    println(stderr, client_name, "|    ERROR: grid is ", length(result.grid), " bytes but client is sending ", n_incoming_bytes)
                    write(channel, zero(UInt8))
                else
                    @ipc_debug_log "    Successful"
                    write(channel, one(UInt8))
                    read!(channel, result.grid)

                    @ipc_debug_log "    Done! Writing 'end' flag"
                    write(channel, one(UInt8))
                end
            # Message 11: query the resolution of a state's grid
            elseif msg_idx == 11
                @ipc_debug_log "M: Read the resolution of a state's grid..."
                state_id = read(channel, UInt32)
                @ipc_debug_log "    State=" state_id

                result = ipc_get_state(state_id)
                if exists(result)
                    @ipc_debug_log "     Successful"
                    write(channel, one(UInt8))
                    (; grid) = result

                    write(channel, convert(UInt32, ndims(grid)))
                    for s in size(grid)
                        write(channel, convert(UInt32, s))
                    end
                else
                    println(stderr, client_name, "|    ERROR: state with that ID doesn't exist")
                    write(channel, zero(UInt8))
                end
            else
                println(stderr, "Client \"", client_name, "\" sent invalid message index ", msg_idx,
                                "! Everything it does from now on is almost certainly garbage, ",
                                " so we're closing the connection.")
                break
            end
        end
    catch e
        if e isa EOFError
            println(stderr, "Client \"", client_name, "\" closed the connection.")
        else
            println(stderr, "Client \"", client_name,
                            "\" caused an exception! The communication protocol is broken so their connection will be cut off.")
            showerror(stderr, e, catch_backtrace())
            print(stderr, "\n\n")
        end
    finally
        for s in managed_states
            result = ipc_remove_state(s)
            exists(result) && close(result.channel)
        end

        for a in managed_algos
            ipc_remove_algorithm(a)
        end

        if isopen(channel)
            close(channel)
        end
    end

    return nothing
end

"
Starts the IPC server.
If not blocking, the server object is returned
  which you can `close` at any time to prevent new clients.

The protocol is described in the project readme, puposefully not duplicated in our doc-strings.

It has the following optional keyword arguments:

* `allow_kill_message=true` for an extra IPC handler that allows you to kill the server thread (existing clients aren't affected).
* `safety_caps=c` to change the cap on how big client/grid data can be.
* `server_is_ready_callback = () -> ...` to react to the moment the server is ready to accept clients on the named pipe.
This happens relatively quickly and is always invoked on the calling thread, before this function returns.
"
function markovjunior_run_ipc(blocking::Bool, ::Val{DebugMode} = Val(false)
                              ;
                              safety_caps::IpcSafetyCaps = IpcSafetyCaps(),
                              allow_kill_message::Bool = false,
                              pipe_name::String = IPC_PIPE_NAME,
                              server_is_ready_callback = () -> println(stderr, "\tNow open to clients!")
                             ) where {DebugMode}
    pipe_full_path = ipc_pipe_path(pipe_name)
    println(stderr, "Offering JMarkovJunior at ", pipe_full_path)
    server = listen(pipe_full_path)
    client_threads = Task[ ]
    server_is_ready_callback()

    server_loop = () -> while true
        # Note that clients can signal the entire server to end by simply closing it.
        channel = try
            accept(server)
        catch e
            if isopen(server)
                rethrow()
            else
                println(stderr, "Server noticed the kill signal; closing...")
                foreach(fetch, client_threads)
                break
            end
        end

        # Initiate the handshake.
        client_name = try
            client_name_len = read(channel, UInt32)
            if client_name_len > safety_caps.max_client_name_len
                println(stderr, "Client tried to send a name with ", client_name_len, " bytes in it!")
                error()
            else
                cn_array = Vector{UInt8}(undef, client_name_len)
                read!(channel, cn_array)

                # Trim the null-terminator.
                if !isempty(cn_array) && cn_array[end] == 0
                    pop!(cn_array)
                end
                cn = String(cn_array)

                println(stderr, "New client: \"", cn, "\"")
                cn
            end
        catch e
            println(stderr, "\nNew client failed their handshake and will be rejected.")
            println(stderr, "In case this was an internal bug, the exception will be logged below:")
            showerror(stderr, e)
            println(stderr, "\n")
            close(channel)
            nothing
        end

        # Start the client's message loop in a new task.
        exists(client_name) && push!(client_threads, Threads.@spawn(ipc_client_loop(
            $client_name, $channel,
            $allow_kill_message ? server : nothing,
            safety_caps, Val(DebugMode)
        )))
        filter!(!istaskdone, client_threads)
    end
    if blocking
        server_loop()
        return nothing
    else
        Threads.@spawn try
            server_loop()
        catch e
            @error "IPC Server error!" exception=(e, catch_backtrace())
        end
        return server
    end
end

function markovjunior_run_ipc_main()::Cint
    arg_settings = ArgParseSettings()
    @add_arg_table! arg_settings begin
        "--max-grid-dims", "-D"
            help = "The maximum number of dimensions allowed for a grid; default $(IPC_DEFAULT_SAFETY_CAPS.max_grid_dimensions)"
            arg_type = Int
            default = IPC_DEFAULT_SAFETY_CAPS.max_grid_dimensions
        "--max-grid", "-g"
            help = "The maximum number of bytes allowed for a single grid; default $(IPC_DEFAULT_SAFETY_CAPS.max_grid_byte_size)"
            arg_type = Int
            default = IPC_DEFAULT_SAFETY_CAPS.max_grid_byte_size
        "--max-algo", "-a"
            help = "The maximum number of bytes allowed for an algorithm source string; default $(IPC_DEFAULT_SAFETY_CAPS.max_algo_string_len)"
            arg_type = Int
            default = IPC_DEFAULT_SAFETY_CAPS.max_algo_string_len
        "--max-client-name", "-c"
            help = "The maximum number of bytes allowed for a client's cosmetic name; default $(IPC_DEFAULT_SAFETY_CAPS.max_client_name_len)"
            arg_type = Int
            default = IPC_DEFAULT_SAFETY_CAPS.max_client_name_len
        "--allow-kill-msg", "-k"
            help = "If true, any client may send a special message to kill the server thread (preventing new clients)"
            action = :store_true
        "--debug", "-d"
            help = "Verbose logging of server logic to pinpoint crashes"
            action = :store_true
        "pipe_name"
            help = "An alternative name for the named-pipe that other processes talk to (not including the OS-specific path)"
            default = IPC_PIPE_NAME
    end
    arg_table = parse_args(ARGS, arg_settings)

    try
        markovjunior_run_ipc(
            true, Val(arg_table["debug"]::Bool),
            allow_kill_message = arg_table["allow-kill-msg"],
            safety_caps=IpcSafetyCaps(
                max_grid_dimensions = arg_table["max-grid-dims"],
                max_grid_byte_size = arg_table["max-grid"],
                max_algo_string_len = arg_table["max-algo"],
                max_client_name_len = arg_table["max-client-name"]
            ),
            pipe_name = arg_table["pipe_name"],
            server_is_ready_callback = () -> begin
                print(stderr, "\tNow open to clients! ")
                write(stdout, IPC_MAIN_START_CODE)
                flush(stdout)
                println(stderr)
            end
        )
        println(stderr)
        write(stdout, IPC_MAIN_STOP_CODE)
        flush(stdout)
        println(stderr, "Just wrote the stop code")
        println(stderr)
        return 0
    catch e
        showerror(stderr, e, catch_backtrace())
        write(stdout, IPC_MAIN_STOP_CODE)
        println(stderr, "Just wrote the stop code")
        return 1
    end
end