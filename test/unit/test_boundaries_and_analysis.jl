using Test
using MMIEF
# Reference values of the scripts (D = 4 and D = 6 modes, tails, run readers);
# included at top level so its functions are callable from the testsets.
isdefined(@__MODULE__,:ReferenceValues) ||
    include(joinpath(@__DIR__,"..","..","scripts","reference_values.jl"))
isdefined(@__MODULE__,:merge_parts) ||
    include(joinpath(@__DIR__,"..","..","scripts","merge_parts.jl"))

@testset "Outer scalar boundary projection, D = $D" for D in (4, 6)
    p=test_config(dimension=D,rmax=80.0,dr=0.5,tmax=1.0,pulse_amplitude=0.0)
    r,u=initial_data(p)
    u[end,3]=0.003
    u[end,5]=-0.002
    MMIEF.BoundaryConditions.outer_projection!(u,0.0,p,r)
    fd=MMIEF.Geometry.fdot_horizon(u,0.0,p)
    a=u[end,1]; B=u[end,2]; J=r[end]
    beta=(fd+a*J*B)/(1+a*J*B)
    c=1-2*beta
    # Sommerfeld condition on J^{(D-2)/2} φ
    residual=(1-beta)*(u[end,4]+u[end,3])+(D-2)/2*(fd+c)*u[end,5]/J
    @test abs(residual)<1e-14
end

@testset "Synthetic QNM and tail recovery" begin
    t=collect(0.0:0.5:125.0)
    gamma=0.094
    omega=0.111
    y=exp.(-gamma.*t).*cos.(omega.*t.+0.4)
    fit=fit_qnm(t,y;tlo=45.0,thi=100.0,mass=1.0)
    @test fit !== nothing
    if fit !== nothing
        @test abs(fit.omegaM-omega)<0.015
        @test abs(fit.gammaM-gamma)<0.015
    end
    t2=collect(100.0:1.0:500.0)
    y2=t2.^(-3)
    pidx=local_power_index(t2,y2;peak_halfwidth=0.0,
                            fit_halfwidth=30.0,tstart=120.0)
    kept=[x for x in pidx if isfinite(x)]
    @test length(kept)>50
    @test abs(kept[end]-3.0)<0.05
end

@testset "Local log-log slope of a tail" begin
    # Exact for a pure power law, including truncated windows at both ends.
    t=collect(0.5:0.5:600.0)
    y=-2.5e-6 .* t.^(-3)
    p=local_loglog_slope(t,y;halfwidth=25.0)
    @test all(isfinite,p)
    @test maximum(abs.(p .- 3.0))<1e-10
    # tstart: no estimate before it, and windows do not reach below it.
    p=local_loglog_slope(t,y;halfwidth=25.0,tstart=100.0)
    @test all(isnan,p[t .< 100.0]) && all(isfinite,p[t .>= 100.0])
    # Undefined in any window that contains a sign change of y.
    z=t.^(-3) .* (t .- 200.0)
    p=local_loglog_slope(t,z;halfwidth=10.0)
    @test all(isnan,p[abs.(t .- 200.0) .<= 10.0])
    @test all(isfinite,p[t .> 211.0])
    # The peak-envelope index is biased high by about t/(t-h) on this tail.
    q=local_power_index(t,abs.(y);peak_halfwidth=12.0,fit_halfwidth=24.0,tstart=100.0)
    i=findfirst(==(300.0),t)
    @test isapprox(q[i],3*300/(300-12);rtol=2e-3)
end

@testset "Tail model fit A t^-γ exp(b1/t + b2/t²)" begin
    t=collect(0.0:0.5:1000.0)
    model(A,g,b1,b2)=A .* t.^(-g) .* exp.(b1 ./ t .+ b2 ./ t.^2)
    # Exact recovery of all parameters, including a negative amplitude.
    y=model(-3.2e-4,3.0,95.0,1800.0)
    f=fit_tail_model(t,y;tmin=150.0)
    @test isapprox(f.gamma,3.0;atol=1e-8)
    @test isapprox(f.b1,95.0;rtol=1e-6) && isapprox(f.b2,1800.0;rtol=1e-5)
    @test isapprox(f.A,-3.2e-4;rtol=1e-7) && f.rms<1e-10
    @test f.n==count(x->150<=x<=1000,t) && f.tmin==150.0 && f.tmax==1000.0
    # Lower orders: a pure power law is recovered exactly with order 0 and 1.
    p=model(2.0,2.5,0.0,0.0)
    @test isapprox(fit_tail_model(t,p;tmin=150.0,order=0).gamma,2.5;atol=1e-10)
    f1=fit_tail_model(t,p;tmin=150.0,tmax=600.0,order=1)
    @test isapprox(f1.gamma,2.5;atol=1e-8) && abs(f1.b1)<1e-5 && f1.tmax==600.0
    # A sign change in the window is rejected.
    @test_throws ErrorException fit_tail_model(t,(t .- 300.0) .* t.^(-4);tmin=150.0)
end

@testset "MMIEF outgoing delay" begin
    # Direct Simpson integration of dT/dJ = (J+2M)/(J-2M) along an outgoing ray.
    M=1.3; J1=10.0; J2=50.0; n=20000; h=(J2-J1)/n
    g(J)=(J+2M)/(J-2M)
    integral=h/3*(g(J1)+g(J2)+4*sum(g(J1+(2k-1)*h) for k in 1:n÷2)+
                  2*sum(g(J1+2k*h) for k in 1:n÷2-1))
    @test isapprox(mmief_outgoing_delay(J2,J1,M),integral;rtol=1e-10)
    @test mmief_outgoing_delay(J1,J2,M) ≈ -integral
    # Larger than the Schwarzschild tortoise difference by 2M ln[(J2-2M)/(J1-2M)].
    rstar(J)=J+2M*log(J/(2M)-1)
    @test mmief_outgoing_delay(J2,J1,M)-(rstar(J2)-rstar(J1)) ≈ 2M*log((J2-2M)/(J1-2M))
    @test_throws ArgumentError mmief_outgoing_delay(2.0,30.0,1.0)
end

@testset "Joint ringdown + tail fit" begin
    # Fundamental scalar l=0 mode plus a tail template of comparable size late
    # in the window, as in a J = 30 run.
    t=collect(85.0:0.5:200.0); tau=t .- t[1]
    w,G=0.110455,0.104896
    mode=exp.(-G .* tau) .* (1.5e-6 .* cos.(w .* tau) .- 0.4e-6 .* sin.(w .* tau))
    template=0.054 .* t.^(-3) .* exp.(70.0 ./ t .+ 5900.0 ./ t.^2)
    y=mode .+ 0.8 .* template
    f=fit_qnm_tail(t,y;tlo=85.0,thi=200.0,tail=template)
    @test abs(f.omegaM-w)<1e-4 && abs(f.gammaM-G)<1e-4
    @test isapprox(f.kappa,0.8;rtol=1e-3) && isapprox(f.a,1.5e-6;rtol=1e-3)
    @test f.rel_rms<1e-3 && f.n==length(t)
    # Without the tail term the same data give a badly biased mode.
    f0=fit_qnm_tail(t,y;tlo=85.0,thi=200.0)
    @test isnan(f0.kappa) && abs(f0.gammaM/G-1)>0.05
    # Physical frequencies scale with the mass.
    fm=fit_qnm_tail(t .* 2,y;tlo=170.0,thi=400.0,tail=template,mass=2.0)
    @test abs(fm.omegaM-w)<1e-4 && abs(fm.gammaM-G)<1e-4
    @test fit_qnm_tail(t,y;tlo=85.0,thi=88.0) === nothing
end

@testset "Two-tail fit (D = 6: t^-6 + t^-10)" begin
    # Exact data of the model, with parameters close to the 5+1 run's fit.
    t=collect(300.0:0.5:1000.0)
    W1,C1,C2,W2,D1,D2=-1.5e-4,60.0,4400.0,-2.0e5,-150.0,3.0e4
    y=W1 .* t.^(-6) .* exp.(C1 ./ t .+ C2 ./ t.^2) .+ W2 .* t.^(-10) .* exp.(D1 ./ t .+ D2 ./ t.^2)
    f=fit_two_tails(t,y;tmin=300.0,tmax=1000.0,p1=6,p2=10)
    @test f.rms < 1e-10 && f.n == length(t)
    @test isapprox(f.W1,W1;rtol=1e-6) && isapprox(f.W2,W2;rtol=1e-4)
    @test isapprox(f.C1,C1;rtol=1e-4) && isapprox(f.D2,D2;rtol=1e-3)
    @test_throws ErrorException fit_two_tails(t,sin.(t);tmin=300.0,p1=6,p2=10)
    @test_throws ArgumentError fit_two_tails(t,y;tmin=300.0,p1=6,p2=6)
end

@testset "QNM fits around the D = 6 mode" begin
    ref=ReferenceValues.qnm_reference(6)
    w,G=ref.omegaM,ref.gammaM
    t=collect(40.0:0.5:140.0); tau=t .- 75.0
    y=exp.(-G .* tau) .* cos.(w .* tau .+ 0.3)
    # The default search box surrounds the D = 4 mode and misses this one.
    box=ReferenceValues.qnm_coarse_box(ref)
    f=fit_qnm(t,y;tlo=75.0,thi=110.0,mass=1.0,box=box)
    @test abs(f.omegaM/w-1) < 0.03 && abs(f.gammaM/G-1) < 0.03
    b=ReferenceValues.qnm_search_box(ref)
    template=-0.1 .* t.^(-6)       # comparable to the mode at the end of the window
    g=fit_qnm_tail(t,1e-9 .* y .+ template;tlo=75.0,thi=125.0,tail=template,
                   grange=(b[1],b[2]),wrange=(b[3],b[4]),refinements=3)
    @test abs(g.omegaM/w-1) < 1e-4 && abs(g.gammaM/G-1) < 1e-4 && isapprox(g.kappa,1.0;rtol=0.02)
    # D = 4 boxes reproduce the original search ranges.
    r4=ReferenceValues.qnm_reference(4)
    @test all(isapprox.(ReferenceValues.qnm_coarse_box(r4),(0.045,0.16,0.055,0.18);rtol=0.01))
    @test all(isapprox.(ReferenceValues.qnm_search_box(r4),(0.03,0.25,0.03,0.25);rtol=0.02))
end

@testset "Reference values and run files" begin
    RV=ReferenceValues
    @test RV.qnm_reference(5) === nothing
    @test [r.p for r in RV.tail_references(6)] == [6.0,10.0]
    @test [r.p for r in RV.tail_references(4)] == [3.0]
    @test RV.tail_references(8)[1].p == 16.0 && isempty(RV.tail_references(7))
    s=RV.parse_slopes("10@150, 9@150,6@end")
    @test [x.p for x in s] == [10.0,9.0,6.0] && s[1].anchor == 150.0 && s[3].anchor === :late
    @test s[1].label == "t⁻¹⁰" && RV.superscript(-6) == "⁻⁶"
    @test RV.default_ringdown_window(6) == (75.0,125.0) && RV.default_tail_tmin(6) == 300.0
    mktempdir() do dir
        p=test_config(dimension=6,rmax=40.0,dr=0.5,tmax=1.0,observers=[30.0],observers_r=[30.0,12.5])
        save_run(run_evolution(p;verbose=false),dir)
        @test RV.run_dimension(dir) == 6
        @test RV.run_config_value(dir,"precision","x") == "Float64"
        @test RV.run_config_value(dir,"observers_r",nothing) == [30.0,12.5]
        @test RV.run_config_value(dir,"missing_key",42) == 42
        w=RV.read_waveforms(dir)
        @test [RV.observer_label(x) for x in w] == ["J30","r12.5","r30"]
        @test RV.observer_name(w[2]) == "r = 12.5 M₀" && length(w[1].t) == length(w[1].phi)
        @test occursin("D = 6",RV.run_summary(dir))
    end
    @test RV.run_dimension(mktempdir()) == 4      # no config.toml: a run saved before the port
    # Log-axis helpers of the plots.
    t=collect(0.0:1.0:100.0); y=[x < 20 ? 1e-40*exp(x) : (x == 30 ? 1.0 : 1e-3*(30/x)^6) for x in t]
    tl,yl=RV.log_plot_window(t,y)
    @test yl ≈ 1e-3*(0.3)^6/3 && tl == t[findfirst(i -> y[i] >= yl, eachindex(t))]
    @test RV.log_ticks(38.0,440.0)[1] == [50.0,100.0,200.0] && RV.log_ticks(1.0,1100.0)[2] == ["1","10","100","1000"]
    v,l=RV.decade_ticks(1e-23,1e-4)
    @test l == ["10"*RV.superscript(k) for k in -21:3:-6] && v ≈ 10.0 .^ (-21:3:-6)
end

@testset "Joining the pieces of a long run" begin
    # A run to t = 1 and the same run to t = 2 overlap on [0, 1]: joined, they
    # must give exactly the files of the longer run.
    mktempdir() do dir
        p1=test_config(dimension=6,rmax=40.0,dr=0.5,tmax=1.0,observers=[30.0],observers_r=[30.0],snapshot_dt=0.5)
        p2=test_config(dimension=6,rmax=40.0,dr=0.5,tmax=2.0,observers=[30.0],observers_r=[30.0],snapshot_dt=0.5)
        a=save_run(run_evolution(p1;verbose=false),joinpath(dir,"a"))
        b=save_run(run_evolution(p2;verbose=false),joinpath(dir,"b"))
        out=joinpath(dir,"joined")
        merge_parts(out,[a,b])
        for name in ("phi_J30.csv","phi_r30.csv","observers.csv","diagnostics.csv","snapshots.csv")
            @test readlines(joinpath(out,name)) == readlines(joinpath(b,name))
        end
        @test readlines(joinpath(out,"final_state.csv")) == readlines(joinpath(b,"final_state.csv"))
        @test load_run(out).times == load_run(b).times
        @test_throws ErrorException merge_parts(a,[a,b])
    end
end
