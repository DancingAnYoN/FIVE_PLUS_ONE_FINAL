# Static four-panel summary for constraint-solved runs: observer waveforms
# (linear, over the ringdown, and log–log over the whole run), horizon-mass
# growth and constraint residuals. All observers are shown: fixed areal radii J
# and fixed grid coordinates r, against coordinate time t.
module ConstrainedHistory
using MMIEF: RunData
using GLMakie
using Printf
export plot_constraint_solved_history

"""Save a static four-panel observer/constraint history for a constraint-solved run."""
function plot_constraint_solved_history(data::RunData;
        outdir::AbstractString="results",show_window::Bool=false)
    GLMakie.activate!()
    mkpath(outdir)
    p=data.settings
    M=p.M0
    t=data.times ./ M
    fig=Figure(size=(1500,1040),fontsize=17)
    Label(fig[0,1:2],@sprintf("Constraint-solved Einstein–Klein–Gordon, D = %d | MMIEF | %s | ε = %g, r₀ = %g M₀, dr = %g, rmax = %g M₀",
                              p.dimension,p.precision,p.pulse_amplitude,p.pulse_r0/M,p.dr/M,p.rmax/M),
          fontsize=21,font=:bold)
    ax1=Axis(fig[1,1],xlabel="t / M₀",ylabel="φ",title="Observer waveforms (t ≤ 200 M₀)")
    ax2=Axis(fig[1,2],xscale=log10,yscale=log10,xlabel="t / M₀",ylabel="|φ|",
             title="Log–log amplitude, whole run")
    ax3=Axis(fig[2,1],xlabel="t / M₀",ylabel="(Mₕ − Mₕ(0)) / M₀",title="Horizon mass growth, Mₕ = Jₕ/2")
    ax4=Axis(fig[2,2],xlabel="t / M₀",ylabel="log₁₀|constraint|",title="Constraint diagnostics")
    palette=[:dodgerblue,:darkorange,:seagreen,:purple,:firebrick]
    series=[[(@sprintf("J = %g M₀",J/M),data.signals[i]) for (i,J) in enumerate(p.observers)];
            [(@sprintf("r = %g M₀",r/M),data.signals_r[i]) for (i,r) in enumerate(p.observers_r)]]
    early=findall(<=(200.0),t)
    # Log–log limits: down to a third of the smallest |φ| after the peak, from
    # the first time |φ| exceeds that (before it, φ is the exponentially small
    # Gaussian tail of the initial data); as log_plot_window in scripts/reference_values.jl.
    ylo=Inf; tlo=Inf
    for (i,(name,y)) in enumerate(series)
        color=palette[mod1(i,length(palette))]
        lines!(ax1,t[early],y[early];color=color,linewidth=2,label=name)
        keep=findall(k->t[k]>0 && y[k]!=0,eachindex(t))
        lines!(ax2,t[keep],abs.(y[keep]);color=color,linewidth=2,label=name)
        isempty(keep) && continue
        a=abs.(y); ip=argmax(a)
        late=filter(>(0),a[ip:end])
        yl=isempty(late) ? a[ip]*1e-12 : minimum(late)/3
        i0=something(findfirst(k->t[k]>0 && a[k]>=yl,eachindex(t)),keep[1])
        ylo=min(ylo,yl); tlo=min(tlo,t[i0])
    end
    if isfinite(ylo)
        xlims!(ax2,tlo,1.1*t[end])
        ylims!(ax2,ylo,nothing)
    end
    lines!(ax3,t,(data.masses_h .- data.masses_h[1]) ./ M;label="Horizon",linewidth=2.4,color=:firebrick)
    # "L₂" labels are RMS values from Diagnostics; 1e-25 avoids log10(0).
    lines!(ax4,t,log10.(abs.(data.ham_l2).+1e-25);
           label="Hamiltonian L₂",linewidth=2.0,color=:dodgerblue)
    lines!(ax4,t,log10.(abs.(data.scalar_constraint_l2).+1e-25);
           label="Φ−∂ᵣφ L₂",linewidth=2.0,color=:seagreen)
    lines!(ax4,t,log10.(abs.(data.horizon_error).+1e-25);
           label="Horizon residual",linewidth=2.0,color=:firebrick)
    axislegend(ax1,position=:rt)
    axislegend(ax2,position=:lb)
    axislegend(ax3,position=:rb)
    axislegend(ax4,position=:rt)
    Label(fig[3,1:2],"Constraint enforcement is not a proof of convergence; test multiple grids, boundary radii, and fit windows.",
          fontsize=14,tellwidth=false)
    path=joinpath(outdir,"constrained_history.png")
    save(path,fig)
    println("Saved full amplitude/constraint history: ",path)
    show_window && display(fig)
    return path
end
end # module ConstrainedHistory
