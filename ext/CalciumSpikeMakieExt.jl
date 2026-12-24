module CalciumSpikeMakieExt

using CalciumSpike
using CalciumSpike: run_comparison, s, ms, Hz
using Makie
using SNNModels: firing_rate
using Statistics: cor, mean, quantile
using UnPack: @unpack

function CalciumSpike.plot_comparison(params, input_rate, params_post=CaPostProcess())
    res = run_comparison(params, input_rate, params_post)
    @unpack double_exp, gcamp, fr, spikes = res

    fig = Figure(size=(900,800))
    exp_fig = fig[1, 1] = GridLayout()
    Deneux_fig = fig[2, 1] = GridLayout()

    plot_gCamp_and_deconvolution!(exp_fig, double_exp.r, spikes, double_exp.signal, double_exp.dec, "DoubleExp")
    plot_gCamp_and_deconvolution!(Deneux_fig, gcamp.r, spikes, gcamp.signal, gcamp.dec, "BioPhysical model")

    c = cor(double_exp.signal, gcamp.signal)
    ax = Axis(fig[3,1][1,1], xlabel="Time (s)", ylabel="ΔF/F", title="Correlation : $(round(c, digits=2))")
    plt1 = lines!(ax, double_exp.r ./s, double_exp.signal, color=:purple, label="simple (double exponential kernel)")
    ax = Axis(fig[3,1][1,1], xlabel="Time (s)", ylabel="ΔF/F", yaxisposition=:right)
    hidexdecorations!(ax)
    plt2 = lines!(ax, gcamp.r ./s, gcamp.signal, color=:orange, label="biophysical (Deneux et al. 2016)")
    Legend(fig[3,1][1,2], [plt1, plt2], ["simple (double exponential kernel)", "biophysical (Deneux et al. 2016)"], orientation=:vertical)


    sign_cor_plt = fig[4,1] = GridLayout()
    c = cor(double_exp.dec, gcamp.dec)
    ax = Axis(sign_cor_plt[1,1], xlabel="Time (s)", ylabel="Activity (a.u.)", title="Correlation : $(round(c, digits=2))", yaxisposition=:right)
    plt1 = lines!(ax, double_exp.r ./s , double_exp.dec, color=:purple, label="simple (double exponential kernel)")
    ax = Axis(sign_cor_plt[1,1], xlabel="Time (s)", yaxisposition=:right)
    hideydecorations!(ax)
    hidexdecorations!(ax)
    plt2 = lines!(ax, gcamp.r ./s, gcamp.dec, color=:orange, label="biophysical (Deneux et al. 2016)")
    ax = Axis(sign_cor_plt[1,1], ylabel="Firing Rate (Hz)", title="Correlation : $(round(c, digits=2))", yaxisposition=:left)
    hidexdecorations!(ax)
    plt3 = lines!(ax, fr.r ./s, fr.signal, color=:black, label="ground truth")
    axislegend(ax, position=:rt)

    conditions = [double_exp.dec, gcamp.dec, fr.signal]
    z = zeros(3,3)
    z .= NaN
    for i in 1:3
        for j in i+1:3
            z[i,j] = cor(conditions[i], conditions[j])
        end
    end
    ax = Axis(sign_cor_plt[1,2], xticks=(1:3, ["double exp", "BioPhysical model", "ground truth"]), yticks=(1:3, ["double exp", "BioPhysical model", "ground truth"]),title="Correlation Matrix", aspect = DataAspect(), xticklabelrotation=π/4)
    plt = heatmap!(ax, z, colorrange=(-1,1), colormap=:balance)
    Colorbar(sign_cor_plt[1,3], plt, label="Correlation", width=15)
    colsize!(sign_cor_plt, 2, 100)
    return fig
end

function CalciumSpike.plot_correlation_heatmaps(x_data, y_data, corr_calcium, corr_doubleexp, corr_cross;
                                   x_label::String, y_label::String, subtitle::String, 
                                   x_scale=log10, y_scale=log10)
    
    fig = Figure(size=(1200, 400))
    
    ax1 = Axis(fig[1, 1], xlabel=x_label, ylabel=y_label, 
               xscale=x_scale, yscale=y_scale,
               title="Ground Truth - Calcium Model\n$(subtitle)")
    ax2 = Axis(fig[1, 2], xlabel=x_label, ylabel=y_label, 
               xscale=x_scale, yscale=y_scale,
               title="Ground Truth - Double Exponential\n$(subtitle)")
    ax3 = Axis(fig[1, 3], xlabel=x_label, ylabel=y_label, 
               xscale=x_scale, yscale=y_scale,
               title="Double Exp - Calcium Model\n$(subtitle)")
    
    hm1 = heatmap!(ax1, x_data, y_data, colorrange=(0, 1), corr_calcium', colormap=:viridis)
    hm2 = heatmap!(ax2, x_data, y_data, colorrange=(0, 1), corr_doubleexp', colormap=:viridis)
    hm3 = heatmap!(ax3, x_data, y_data, colorrange=(0, 1), corr_cross', colormap=:viridis)
    
    Colorbar(fig[1, 4], hm1, label="Pearson correlation")
    
    return fig
end

function CalciumSpike.plot_gCamp_and_deconvolution!(layout, r, spikes, signal, dec_exp, title)
    dec_exp = dec_exp ./ Hz                       # from kHz to spikes/s
    ax = Axis(layout[1,1], xlabel="Time (s)", ylabel="Deconvolved activity (1/s)", title=title)
    right_ax = Axis(layout[1,1], xlabel="Time (s)", ylabel="ΔF/F",  yaxisposition = :right)
    spikes_ax = Axis(layout[1,1])
    xlims!(ax, extrema(r)./s)
    xlims!(right_ax, extrema(r)./s)
    xlims!(spikes_ax, extrema(r)./s)
    ylims!(spikes_ax, (0, 1))
    ylims!(ax, (minimum(dec_exp), quantile(dec_exp, 0.999)))
    hidespines!(spikes_ax)
    hidedecorations!(spikes_ax)
    plt1 = scatter!(spikes_ax, spikes./s, fill(0.1, length(spikes)), color=:black, label="Spikes")
    plt2 = lines!(right_ax, r./s, signal, color=:red, label="ΔF/F")
    plt3 = lines!(ax, r./s, dec_exp, color=:blue, label="Deconvolved Exp")
    Legend(layout[1,2], [plt1, plt2, plt3], ["Spikes", "ΔF/F", "Deconvolved Exp"], orientation=:vertical)
    return signal
end

function CalciumSpike.plot_spike_raster!(ax, spikes, estimate=nothing)
    neurons = length(spikes)
    for n in eachindex(spikes)
        ss = spikes[n]
        ps = Point2f.(ss./1000, fill(n, length(ss)))
        vs = Vec2f.(0, fill(0.4, length(ss)))
        arrows2d!(ax, ps, vs, minshaftlength = 0,  tiplength = 0)
    end
    if estimate !== nothing
        for n in eachindex(estimate)
            isempty(estimate[n]) && continue
            ss = estimate[n]
            ps = Point2f.(ss./1000, fill(n +0.5, length(ss)))
            vs = Vec2f.(0, fill(0.4, length(ss)))
            arrows2d!(ax, ps, vs, minshaftlength = 0,  tiplength = 0, color=:darkred)
        end
    end
    ylims!(ax, (1-0.5, neurons+1.5))
    ax.ylabel = "Neuron"
    ax.xlabel = "Time (s)"
    ax.yticks = (range(1 +0.5, length(spikes).+0.5, minimum([length(spikes), 5])),
                 string.(range(1, length(spikes), minimum([length(spikes), 5]))))
    hidedecorations!(ax,label = false, ticklabels = false, ticks = false)
    return ax
end

function CalciumSpike.plot_spike_detection(original, results; neuron_index=1, kwargs...)
    @unpack fluo, spikes, t = original
    @unpack dec_corr, dec = results.gcamp

    estimate = CalciumSpike.MLspike_estimate(fluo; kwargs...)
    fr_true, r = firing_rate(spikes, t, interpolate=false, τ=100ms)
    fr_est, _ = firing_rate(estimate.spikest, t, interpolate=false, τ=100ms)
    corr =  map(eachindex(estimate.spikest)) do i
        cor(fr_est[i, :], fr_true[i, :])
    end |> mean

    sim_time = maximum(t)
    fig = Figure(size=(1000, 800))
    ax = Axis(fig[1, 1], xlabel="Time (s)", ylabel="Fluorescence (a.u.)", title="MLSpike Spike with autocalibration", yaxisposition=:right)
    lines!(ax, original.t ./1000, original.fluo[neuron_index], label="Simulated Calcium Signal")

    ca_fit = estimate.fit[neuron_index]
    lines!(ax, original.t./1000, ca_fit, label="Simulated Calcium Signal", color=:red)
    ca_drift = estimate.drift[neuron_index]
    lines!(ax, original.t./1000, ca_drift, label="Simulated Calcium Signal", color=:red, linestyle=:dash)
    xlims!(ax, 20, sim_time/1000)
    # ax = Axis(fig[2, 1], xlabel="Time (s)", ylabel="Fluorescence (a.u.)", title="MLSpike Spike with autocalibration")
    # # lines!(ax, res.gcamp.r./1000, res.gcamp.signal, label="Experimental Data", color=:black)
    xlims!(ax, 20, sim_time/1000)

    ax = Axis(fig[2, 1], xlabel="Time (s)", ylabel="Neurons", title="Spike matched")
    plot_spike_raster!(ax, original.spikes, estimate.spikest)
    xlims!(ax, 20, sim_time/1000)


    ax = Axis(fig[3, 1], xlabel="Time (s)", ylabel="Firing Rate (Hz)", title="MLSpike Corr: $(round(corr, digits=2))")
    lines!(ax, r./s, fr_true[neuron_index, :], label="True firing rate", color=:black)
    lines!(ax,  r./s, fr_est[neuron_index, :], label="Estimated firing rate", color=:orange)
    xlims!(ax, 50, 80)

    ax = Axis(fig[4, 1], xlabel="Time (s)", ylabel="Firing Rate (Hz)", title="Deconvolution Corr: $(round(mean(dec_corr), digits=2))")
    lines!(ax, r./s, fr_true[neuron_index, :], label="True firing rate", color=:black)
    xlims!(ax, 50, 80)
    ax = Axis(fig[4, 1])
    lines!(ax,  r./s, dec[neuron_index], label="Estimated firing rate", color=:orange)
    xlims!(ax, 50, 80)
    axislegend(ax)
    fig
end

# rowsize!/colsize! act on a GridLayout, not on a Figure
_layout(fig::Makie.Figure) = fig.layout
_layout(layout) = layout

function CalciumSpike.spatial_map_plot!(
    fig, activity_dict, ordered_keys, x_range, y_range;
    row_labels      = string.(ordered_keys),
    col_labels      = nothing,
    x_axis_label    = "x",
    y_axis_label    = "y",
    row_group_label = nothing,
    last_row_xticks = nothing,
    colormap        = :balance,
    folder          = nothing,
    filename        = nothing,
    kwargs...,
)
    levels = range(-1, 1, 16)
    n_keys = length(ordered_keys)
    n_cols = size(activity_dict[ordered_keys[1]], 3)

    for (k, key) in enumerate(ordered_keys)
        result = activity_dict[key]
        for n in 1:n_cols
            ax = Axis(fig[k, n]; xlabel = "", ylabel = "")
            r  = result[:, :, n]
            contourf!(ax, x_range, y_range, r; levels, colormap)
            if k == n_keys
                !isnothing(last_row_xticks) && (ax.xticks = last_row_xticks)
                hideydecorations!(ax)
            else
                hidexdecorations!(ax)
                hideydecorations!(ax)
            end
        end
        Label(fig[k, n_cols, Right()], row_labels[k], rotation = -pi / 2, padding = (25, 25, 0, 0))
        rowsize!(_layout(fig), k, Fixed(50))
    end

    if !isnothing(col_labels)
        for (n, lbl) in enumerate(col_labels)
            Label(fig[0, n], lbl, padding = (0, 0, 15, 20))
        end
    end
    Label(fig[n_keys+1, 1:n_cols], x_axis_label, padding = (0, 0, 15, 15))
    Label(fig[1:n_keys, 0], y_axis_label, rotation = pi / 2, padding = (15, 15, 0, 0))
    !isnothing(row_group_label) &&
        Label(fig[1:n_keys, n_cols + 1], row_group_label, rotation = -pi / 2)
    [colsize!(_layout(fig), f, Relative(1 / n_cols)) for f in 1:n_cols]
    !isnothing(folder) && !isnothing(filename) &&
        Makie.save(joinpath(folder, filename), fig)
    return fig
end

end # module CalciumSpikeMakieExt
