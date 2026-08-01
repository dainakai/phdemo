using PhDemo
using ParticleHolography
using Test

@testset "phdemo v1" begin
    config = load_config(joinpath(@__DIR__, "..", "configs", "sample.yaml"))
    @test isdir(config.dataset_root)
    @test config.wavelength == 0.6328
    @test select_backend(:cpu) isa ParticleHolography.CPUBackend
    @test ParticleHolography.backend() isa ParticleHolography.CPUBackend

    report = doctor(config; backend_name=:cpu, io=devnull)
    @test report.frame_count == 100
    @test report.image_size == (1024, 1024)
    @test report.memory.backend === :cpu
    @test report.memory.safe === true

    result = smoke(config; backend_name=:cpu)
    @test result.backend === :cpu
    @test result.input_size == (64, 64)
    @test result.volume_size == (64, 64, 4)
    @test result.volume_type === Float32
    @test result.projection_type === N0f8
    @test all(isfinite, result.projection_extrema)
end
