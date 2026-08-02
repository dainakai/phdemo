module PhDemo

using Colors: Gray
using DelimitedFiles
using FileIO
using ImageIO
using JSON
using ParticleHolography
using ProgressMeter
using Statistics
using UUIDs
using YAML

export DemoConfig, load_config, select_backend, doctor, smoke
export background, calibrate, process_frames, track

struct DemoConfig
    source::String
    dataset_root::String
    scene::Int
    calibration_scene::Int
    camera1_prefix::String
    camera2_prefix::String
    raw_stage::String
    background_stage::String
    use_background_removed::Bool
    wavelength::Float64
    pixel_pitch::Float64
    front_distance::Float64
    calibration_distance::Float64
    slice_spacing::Float64
    slices::Int
    phase_distance::Float64
    phase_iterations::Int
    threshold::Float64
    dilations::Int
    background_frames::Int
    calibration_slice_spacing::Float64
    calibration_slices::Int
    grid_size::Int
    interrogation_size::Int
    search_size::Int
    smoke_size::Int
    smoke_slices::Int
    tracking_max_distance::Float64
    tracking_dim3weight::Float64
    minimum_track_length::Int
end

function _required(mapping, key, section="root")
    haskey(mapping, key) || throw(ArgumentError("Missing `$key` in $section configuration."))
    return mapping[key]
end

function _section(mapping, key)
    value = get(mapping, key, Dict{Any,Any}())
    value isa AbstractDict || throw(ArgumentError("`$key` must be a YAML mapping."))
    return value
end

"""Load and validate a phdemo YAML configuration."""
function load_config(path::AbstractString)
    source = abspath(path)
    isfile(source) || throw(ArgumentError("Configuration file does not exist: $source"))
    raw = YAML.load_file(source)
    optical = _section(raw, "optical")
    processing = _section(raw, "processing")
    calibration = _section(raw, "calibration")
    smoke_config = _section(raw, "smoke")
    tracking = _section(raw, "tracking")
    root_value = String(_required(raw, "dataset_root"))
    dataset_root = isabspath(root_value) ? normpath(root_value) :
                   normpath(joinpath(dirname(source), root_value))

    threshold_8bit = Float64(get(processing, "threshold_8bit", 20))
    config = DemoConfig(
        source,
        dataset_root,
        Int(get(raw, "scene", 10)),
        Int(get(raw, "calibration_scene", 8)),
        String(get(raw, "camera1_prefix", "C002H001S")),
        String(get(raw, "camera2_prefix", "C001H001S")),
        String(get(raw, "raw_stage", "00_img")),
        String(get(raw, "background_stage", "01_bkgrem")),
        Bool(get(raw, "use_background_removed", true)),
        Float64(_required(optical, "wavelength", "optical")),
        Float64(_required(optical, "pixel_pitch", "optical")),
        Float64(_required(optical, "front_distance", "optical")),
        Float64(_required(optical, "calibration_distance", "optical")),
        Float64(_required(optical, "slice_spacing", "optical")),
        Int(_required(optical, "slices", "optical")),
        Float64(_required(optical, "phase_distance", "optical")),
        Int(get(processing, "phase_iterations", 6)),
        threshold_8bit / 255,
        Int(get(processing, "dilations", 2)),
        Int(get(processing, "background_frames", 100)),
        Float64(get(calibration, "slice_spacing", 10.0)),
        Int(get(calibration, "slices", 10)),
        Int(get(calibration, "grid_size", 128)),
        Int(get(calibration, "interrogation_size", 128)),
        Int(get(calibration, "search_size", 256)),
        Int(get(smoke_config, "image_size", 64)),
        Int(get(smoke_config, "slices", 4)),
        Float64(get(tracking, "max_distance", 50.0)),
        Float64(get(tracking, "dim3weight", 1.0)),
        Int(get(tracking, "minimum_length", 5)),
    )
    _validate(config)
    return config
end

function _validate(config::DemoConfig)
    config.wavelength > 0 || throw(ArgumentError("optical.wavelength must be positive."))
    config.pixel_pitch > 0 || throw(ArgumentError("optical.pixel_pitch must be positive."))
    config.slice_spacing > 0 || throw(ArgumentError("optical.slice_spacing must be positive."))
    config.slices > 0 || throw(ArgumentError("optical.slices must be positive."))
    config.phase_iterations >= 0 || throw(ArgumentError("processing.phase_iterations cannot be negative."))
    0 <= config.threshold <= 1 || throw(ArgumentError("processing.threshold_8bit must be between 0 and 255."))
    config.dilations >= 0 || throw(ArgumentError("processing.dilations cannot be negative."))
    config.background_frames > 0 || throw(ArgumentError("processing.background_frames must be positive."))
    config.smoke_size > 0 || throw(ArgumentError("smoke.image_size must be positive."))
    config.smoke_slices > 0 || throw(ArgumentError("smoke.slices must be positive."))
    return config
end

scene_name(prefix::AbstractString, scene::Integer) = prefix * lpad(scene, 4, '0')
output_scene(config::DemoConfig, scene=config.scene) = scene_name("C000H001S", scene)

function scene_directory(config::DemoConfig, camera::Int; scene=config.scene,
                         stage=config.use_background_removed ? config.background_stage : config.raw_stage)
    prefix = camera == 1 ? config.camera1_prefix :
             camera == 2 ? config.camera2_prefix :
             throw(ArgumentError("camera must be 1 or 2."))
    return joinpath(config.dataset_root, stage, scene_name(prefix, scene))
end

const IMAGE_EXTENSIONS = Set((".bmp", ".png", ".tif", ".tiff", ".jpg", ".jpeg"))

function image_files(directory::AbstractString)
    isdir(directory) || return String[]
    files = filter(path -> lowercase(splitext(path)[2]) in IMAGE_EXTENSIONS,
                   readdir(directory; join=true))
    return sort!(files)
end

function paired_images(config::DemoConfig; scene=config.scene,
                       stage=config.use_background_removed ? config.background_stage : config.raw_stage)
    files1 = image_files(scene_directory(config, 1; scene, stage))
    files2 = image_files(scene_directory(config, 2; scene, stage))
    isempty(files1) && throw(ArgumentError("No camera-1 images found for scene $scene in stage $stage."))
    isempty(files2) && throw(ArgumentError("No camera-2 images found for scene $scene in stage $stage."))
    length(files1) == length(files2) || throw(DimensionMismatch("Camera frame counts differ: $(length(files1)) and $(length(files2))."))
    return collect(zip(files1, files2))
end

"""Load the optional accelerator package and return a ParticleHolography backend."""
function select_backend(kind::Union{Symbol,AbstractString})
    selected = Symbol(lowercase(String(kind)))
    if selected === :cuda
        try
            Base.eval(Main, :(using CUDA))
        catch error
            throw(ArgumentError("CUDA backend requested, but CUDA.jl could not be loaded: $(sprint(showerror, error))"))
        end
    elseif selected === :metal
        try
            Base.eval(Main, :(using Metal))
        catch error
            throw(ArgumentError("Metal backend requested, but Metal.jl could not be loaded: $(sprint(showerror, error))"))
        end
    elseif selected !== :cpu
        throw(ArgumentError("Backend must be cpu, metal, or cuda. Got $kind."))
    end
    return ParticleHolography.backend(selected)
end

function _load_plots()
    try
        Base.eval(Main, :(using Plots))
    catch error
        throw(ArgumentError("Calibration diagnostics require Plots.jl. Install it in the phdemo environment with `using Pkg; Pkg.add(\"Plots\")`: $(sprint(showerror, error))"))
    end
    return nothing
end

function _center_crop(image::AbstractMatrix, side::Int)
    side <= min(size(image)...) || throw(DimensionMismatch("Cannot crop $(size(image)) to $side × $side."))
    row = fld(size(image, 1) - side, 2) + 1
    col = fld(size(image, 2) - side, 2) + 1
    return copy(@view image[row:row+side-1, col:col+side-1])
end

function _save_gray(path, image)
    mkpath(dirname(path))
    FileIO.save(path, Gray.(clamp.(Float32.(image), 0, 1)))
    return path
end

function coefficient_path(config::DemoConfig; scene=config.calibration_scene)
    return joinpath(config.dataset_root, "02_calibration", output_scene(config, scene),
                    "coeffs.txt")
end

function _load_coefficients(config::DemoConfig)
    path = coefficient_path(config)
    isfile(path) || throw(ArgumentError("Calibration coefficients are missing: $path. Run `calibrate` first."))
    coefficients = vec(Float64.(readdlm(path)))
    length(coefficients) == 12 || throw(ArgumentError("Expected 12 calibration coefficients in $path."))
    return coefficients
end

"""Validate config, data pairing, image shape, and the selected backend."""
function doctor(config::DemoConfig; backend_name=:cpu, io::IO=stdout)
    selected = select_backend(backend_name)
    stage = config.use_background_removed ? config.background_stage : config.raw_stage
    pairs = paired_images(config; stage)
    first1 = load_gray2float(first(pairs)[1])
    first2 = load_gray2float(first(pairs)[2])
    size(first1) == size(first2) || throw(DimensionMismatch("First camera pair has different shapes."))
    size(first1, 1) == size(first1, 2) || throw(DimensionMismatch("Holograms must be square."))
    println(io, "configuration: ", config.source)
    println(io, "dataset root:  ", config.dataset_root)
    println(io, "input stage:   ", stage)
    println(io, "paired frames: ", length(pairs))
    println(io, "image shape:   ", size(first1))
    println(io, "backend:       ", ParticleHolography.backend_name(selected))
    request = ReconstructionRequest(config.slices;
                                    volume=Float32,
                                    min_projection=N0f8)
    memory = memory_diagnostic(selected, size(first1), request)
    println(io, "memory check:  ", memory)
    println(io, "calibration:   ", isfile(coefficient_path(config)) ? "available" : "not generated")
    return (backend=selected, frame_count=length(pairs), image_size=size(first1),
            calibration=isfile(coefficient_path(config)), memory)
end

"""Run one cropped frame pair through phase retrieval and reconstruction."""
function smoke(config::DemoConfig; backend_name=:cpu)
    selected = select_backend(backend_name)
    stage = config.use_background_removed ? config.background_stage : config.raw_stage
    first_pair = first(paired_images(config; stage))
    image1 = _center_crop(load_gray2float(first_pair[1]), config.smoke_size)
    image2 = _center_crop(load_gray2float(first_pair[2]), config.smoke_size)
    n = size(image1, 1)
    grid = propagation_grid(n, config.wavelength, config.pixel_pitch)
    forward = propagation_kernel(config.phase_distance, config.wavelength, grid)
    backward = propagation_kernel(-config.phase_distance, config.wavelength, grid)
    front = propagation_kernel(-config.front_distance, config.wavelength, grid)
    step = propagation_kernel(-config.slice_spacing, config.wavelength, grid)
    retrieved = phase_retrieval(PhaseRetrievalPlan(forward, backward),
                                image1, image2; iterations=min(config.phase_iterations, 1))
    request = ReconstructionRequest(config.smoke_slices;
                                    volume=Float32,
                                    min_projection=N0f8)
    result = reconstruct(ReconstructionPlan(front, step; request), retrieved)
    volume, projection = result.volume, result.min_projection
    binary = volume .<= config.threshold
    for _ in 1:config.dilations
        binary = dilate(binary)
    end
    synchronize_backend()
    summary = (backend=ParticleHolography.backend_name(selected),
               input_size=size(image1), volume_size=size(volume),
               volume_type=eltype(volume), projection_type=eltype(projection),
               projection_extrema=extrema(to_host(projection)),
               foreground_voxels=count(to_host(binary)))
    println("smoke test passed: ", summary)
    return summary
end

"""Estimate and subtract per-camera background images."""
function background(config::DemoConfig; limit::Union{Nothing,Int}=nothing)
    raw_pairs = paired_images(config; stage=config.raw_stage)
    count_for_background = min(something(limit, config.background_frames), length(raw_pairs))
    camera1 = [load_grayimg(pair[1]) for pair in raw_pairs[1:count_for_background]]
    camera2 = [load_grayimg(pair[2]) for pair in raw_pairs[1:count_for_background]]
    background1 = make_background_mode(camera1)
    background2 = make_background_mode(camera2)
    output1 = scene_directory(config, 1; stage=config.background_stage)
    output2 = scene_directory(config, 2; stage=config.background_stage)
    mkpath.((output1, output2))

    @showprogress desc="Background removal" for (index, pair) in enumerate(raw_pairs)
        image1 = clamp.(load_gray2float(pair[1]) .- background1 .+ mean(background1), 0, 1)
        image2 = clamp.(load_gray2float(pair[2]) .- background2 .+ mean(background2), 0, 1)
        filename = lpad(index, 6, '0') * ".png"
        _save_gray(joinpath(output1, filename), image1)
        _save_gray(joinpath(output2, filename), image2)
    end
    return (output1, output2)
end

"""Reconstruct one calibration pair and estimate quadratic camera coefficients."""
function calibrate(config::DemoConfig; backend_name=:cpu, verbose::Bool=false)
    selected = select_backend(backend_name)
    verbose && _load_plots()
    pair = first(paired_images(config; scene=config.calibration_scene,
                              stage=config.raw_stage))
    image1 = load_gray2float(pair[1])
    image2 = load_gray2float(pair[2])
    n = size(image1, 1)
    grid = propagation_grid(n, config.wavelength, config.pixel_pitch)
    step = propagation_kernel(-config.calibration_slice_spacing,
                              config.wavelength, grid)
    front1 = propagation_kernel(-config.calibration_distance,
                                config.wavelength, grid)
    front2 = propagation_kernel(-(config.calibration_distance + config.phase_distance),
                                config.wavelength, grid)
    projection1 = xyprojection(ReconstructionPlan(front1, step),
                               gabor_wavefront(image1), config.calibration_slices)
    projection2 = xyprojection(ReconstructionPlan(front2, step),
                               gabor_wavefront(image2), config.calibration_slices)
    host1, host2 = to_host(projection1), to_host(projection2)
    directory = dirname(coefficient_path(config))
    mkpath(directory)
    _save_gray(joinpath(directory, "camera1_projection.png"), host1)
    _save_gray(joinpath(directory, "camera2_projection.png"), host2)
    coefficients = get_distortion_coefficients(host1, host2;
        verbose, save_dir=directory,
        grid_size=config.grid_size,
        interrogation_size=config.interrogation_size,
        search_size=config.search_size,
    )
    writedlm(coefficient_path(config), coefficients)
    return coefficients
end

function _processing_directories(config::DemoConfig)
    scene = output_scene(config)
    return (
        particles=joinpath(config.dataset_root, "03_particles", scene),
        binary=joinpath(config.dataset_root, "04_bin", scene),
        projection=joinpath(config.dataset_root, "05_xyproj", scene),
    )
end

"""Process paired holograms with plans reused across all frames."""
function process_frames(config::DemoConfig; backend_name=:cpu,
                        limit::Union{Nothing,Int}=nothing)
    selected = select_backend(backend_name)
    stage = config.use_background_removed ? config.background_stage : config.raw_stage
    pairs = paired_images(config; stage)
    !isnothing(limit) && (pairs = pairs[1:min(limit, length(pairs))])
    coefficients = _load_coefficients(config)
    first_image = load_gray2float(first(pairs)[1])
    n = size(first_image, 1)
    grid = propagation_grid(n, config.wavelength, config.pixel_pitch)
    phase_forward = propagation_kernel(config.phase_distance, config.wavelength, grid)
    phase_backward = propagation_kernel(-config.phase_distance, config.wavelength, grid)
    front = propagation_kernel(-config.front_distance, config.wavelength, grid)
    step = propagation_kernel(-config.slice_spacing, config.wavelength, grid)
    phase_plan = PhaseRetrievalPlan(phase_forward, phase_backward)
    request = ReconstructionRequest(config.slices;
                                    volume=Float32,
                                    min_projection=N0f8)
    reconstruction_plan = ReconstructionPlan(front, step; request)
    directories = _processing_directories(config)
    mkpath.(values(directories))

    @showprogress desc="Phase retrieval and detection" for (index, pair) in enumerate(pairs)
        image1 = load_gray2float(pair[1])
        image2 = quadratic_distortion_correction(load_gray2float(pair[2]), coefficients)
        wavefront = phase_retrieval!(phase_plan, image1, image2;
                                    iterations=config.phase_iterations)
        reconstruction = reconstruct(reconstruction_plan, wavefront)
        volume, projection = reconstruction.volume, reconstruction.min_projection
        binary = volume .<= config.threshold
        for _ in 1:config.dilations
            binary = dilate(binary)
        end
        boxes = particle_bounding_boxes(binary)
        particles = particle_coor_diams(boxes, volume)
        stem = splitext(basename(pair[1]))[1]
        dictsave(joinpath(directories.particles, stem * ".json"), particles)
        host_projection = to_host(projection)
        _save_gray(joinpath(directories.binary, lpad(index, 6, '0') * ".png"),
                   host_projection .<= config.threshold)
        _save_gray(joinpath(directories.projection, lpad(index, 6, '0') * ".png"),
                   host_projection)
    end
    return directories
end

"""Link detected particles and save UUID paths for the configured scene."""
function track(config::DemoConfig)
    particle_directory = _processing_directories(config).particles
    files = sort(filter(path -> lowercase(splitext(path)[2]) == ".json",
                        readdir(particle_directory; join=true)))
    length(files) >= 2 || throw(ArgumentError("At least two particle JSON files are required in $particle_directory."))
    frames = dictload.(files)
    graphs = [labonte(a, b; max_distance=config.tracking_max_distance,
                      dim3weight=config.tracking_dim3weight)
              for (a, b) in zip(frames[1:end-1], frames[2:end])]
    paths = enum_edge(first(graphs))
    for graph in Iterators.drop(graphs, 1)
        append_path!(paths, graph)
    end
    filter!(path -> length(path) >= config.minimum_track_length, paths)
    output = joinpath(config.dataset_root, "07_trajectories", output_scene(config))
    mkpath(output)
    open(joinpath(output, "trajectory_paths.json"), "w") do io
        JSON.print(io, [string.(path) for path in paths])
    end
    dictsave(joinpath(output, "all_particles.json"), gen_fulldict(frames))
    return paths
end

end
