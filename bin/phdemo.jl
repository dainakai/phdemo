#!/usr/bin/env julia

using PhDemo

function usage(io=stdout)
    println(io, "Usage: julia --project=. bin/phdemo.jl COMMAND [options]")
    println(io, "")
    println(io, "Commands: doctor, smoke, background, calibrate, process, track")
    println(io, "Options:")
    println(io, "  --config PATH       YAML config (default: configs/sample.yaml)")
    println(io, "  --backend NAME      cpu, metal, or cuda (default: cpu)")
    println(io, "  --limit N           limit frames/background samples")
    println(io, "  --verbose           save calibration diagnostics (requires Plots.jl)")
end

function option(args, name, default=nothing)
    index = findfirst(==(name), args)
    isnothing(index) && return default
    index < length(args) || error("$name requires a value")
    return args[index + 1]
end

function main(args)
    isempty(args) && (usage(stderr); return 2)
    args[1] in ("-h", "--help", "help") && (usage(); return 0)
    command = args[1]
    config_path = option(args, "--config", joinpath(@__DIR__, "..", "configs", "sample.yaml"))
    backend_name = option(args, "--backend", "cpu")
    limit_value = option(args, "--limit")
    limit = isnothing(limit_value) ? nothing : parse(Int, limit_value)
    verbose = "--verbose" in args
    config = load_config(config_path)

    if command == "doctor"
        doctor(config; backend_name)
    elseif command == "smoke"
        smoke(config; backend_name)
    elseif command == "background"
        background(config; limit)
    elseif command == "calibrate"
        calibrate(config; backend_name, verbose)
    elseif command == "process"
        process_frames(config; backend_name, limit)
    elseif command == "track"
        track(config)
    else
        println(stderr, "Unknown command: $command")
        usage(stderr)
        return 2
    end
    return 0
end

exit(main(ARGS))
