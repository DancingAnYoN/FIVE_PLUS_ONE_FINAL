using Test
using MMIEF

# A run stopped by the wall-clock limit and resumed from its checkpoint must
# end bit-for-bit where the uninterrupted run ends.
@testset "Checkpoint and resume ($prec)" for prec in ("Float64", "Float128")
    p=test_config(dimension=6,rmax=30.0,dr=0.5,cfl=0.2,tmax=1.0,pulse_r0=10.0,
             pulse_amplitude=1e-4,output_dt=0.25,snapshot_dt=0.5,
             observers=[20.0],precision=prec)
    full=run_evolution(p;verbose=false)
    path=joinpath(mktempdir(),"ckpt.txt")
    part=run_evolution(p;verbose=false,wall_limit=0.0,checkpoint=path)
    @test isfile(path)
    @test part.times[end] < p.tmax
    t,f,u,step=MMIEF.Evolution.read_checkpoint(path,p)
    @test step >= 1
    rest=run_evolution(p;verbose=false,resume=path)
    @test rest.final_state == full.final_state
    @test rest.times[end] ≈ full.times[end]
    @test rest.signals[1][end] == full.signals[1][end]
    @test_throws ErrorException MMIEF.Evolution.read_checkpoint(path,
        test_config(dimension=6,rmax=31.0,dr=0.5,precision=prec))
end
