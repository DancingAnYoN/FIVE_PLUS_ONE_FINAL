# A lightweight allocation/time probe. Run after verifying correctness.
#   julia --project=. benchmarks/benchmark_rhs.jl
# Times one RHS evaluation and one constraint solve on vacuum initial data.
# The first calls compile; the measured calls should report zero allocations.
using MMIEF
const EV = MMIEF.Evolution
p=Config(rmax=80.0,dr=0.25,tmax=1.0,pulse_amplitude=0.0,precision="Float64")
r,u=MMIEF.InitialData.initial_data(p)
w=EV.Workspace(r)
EV.set_vacuum_balance!(p,w)
du=similar(u)
# Warm-up (compilation). As in the time loop, the RHS reuses the ∂_r B of the projection.
EV.project_constraints!(u,0.0,p,r,w.constraints)
EV.rhs!(du,u,0.0,p,w;reuse_dB=true)
println("RHS allocations (bytes): ",@allocated EV.rhs!(du,u,0.0,p,w;reuse_dB=true))
println("RHS elapsed time (seconds): ",@elapsed EV.rhs!(du,u,0.0,p,w;reuse_dB=true))
println("Constraint solve allocations (bytes): ",@allocated EV.project_constraints!(u,0.0,p,r,w.constraints))
println("Constraint solve elapsed time (seconds): ",@elapsed EV.project_constraints!(u,0.0,p,r,w.constraints))
