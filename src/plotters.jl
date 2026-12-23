


mutable struct RSPlotter <: LivePlotter

    state::AbstractState
    catalog::AbstractCatalog
    stepper::AbstractStepper
    plot_every::Int
    eventn::Int
    fig::Figure
    axs::Vector{Axis}
    obs::Vector{Observable}
    label::Label
    outpath::String
    save_movie::Bool
    save_figure::Bool
    save_when::Vector
    io::VideoStream

    function RSPlotter(experiment::AbstractExperiment, algorithm::AbstractAlgorithm, plot_every::Int;
                       save_movie::Bool=false, show_figure::Bool=true, save_figure::Bool=false, save_when::Vector=[])


        set_theme!(theme_latexfonts())
        update_theme!(fontsize=25)
        fig = Figure(size=(1920,1080))
        ax1  = Axis(fig[1,1], title="Slip", aspect=DataAspect())
        ax2  = Axis(fig[1,3], title="Log10(τ)", aspect=DataAspect())
        ax3  = Axis(fig[2,1], title="Log10(V)", aspect=DataAspect())
        ax4  = Axis(fig[2,3], title="Log10(θ)", aspect=DataAspect())
        ax5  = Axis(fig[3,:], title="Catalog", xlabel = "Time [yrs]", ylabel="Magnitude")

        io = VideoStream(fig, visible=show_figure, framerate=24, compression=5)

        outpath = "$(experiment.outpath)/movie_and_figures"

        if (save_movie || save_figure) && ~isdir(outpath)
            mkpath(outpath)
        end



        state = experiment.state
        catalog = experiment.catalog
        stepper = algorithm.stepper
        x = experiment.domain.grid.X
        y = experiment.domain.grid.Y

        dx = state.dx
        tau = state.tau
        V = state.V
        theta = state.theta

        # This is very dumb. To display correctly the data we need to do the adjoint
        # If we do Observable(dx') then it defines an observable that looks at the adjoint
        # However if we then do log10.() then the output will be of type Matrix so we observe only dx as an adjoint
        # This however does not trigger the type warning for some reason..
        # Moreover when we update the observable it does not care if it is a matrix or adjoint it just considers them as martrices thus if
        # we don't do the following the plotting will not work

        obs1 = Observable(Matrix(dx)) # We use matrix so that we can save pdfs using CairoMakie
        obs1[] = dx'
        obs2 = Observable(Matrix(tau))
        obs2[] = log10.(tau')
        obs3 = Observable(Matrix(V))
        obs3[] = log10.(V')
        obs4 = Observable(Matrix(theta))
        obs4[] = log10.(theta')
        obs5 = Observable([NaN])
        obs6 = Observable([NaN])

        L = Label(fig[0,:], "Simulation time: 0.0sec\n Step: 0", fontsize=26)

        axs = [ax1,ax2,ax3,ax4,ax5]
        obs = [obs1,obs2,obs3,obs4,obs5,obs6]

        hm1 = heatmap!(ax1, x, y, obs1, rasterize=10)
        hm2 = heatmap!(ax2, x, y, obs2, rasterize=10)
        hm3 = heatmap!(ax3, x, y, obs3, rasterize=10)
        hm4 = heatmap!(ax4, x, y, obs4, rasterize=10)
        stem!(ax5, obs5, obs6)


        Colorbar(fig[1,2], hm1, tickformat=" {:.1f}",ticklabelspace=50)
        Colorbar(fig[1,4], hm2, tickformat=" {:.1f}",ticklabelspace=50)
        Colorbar(fig[2,2], hm3, tickformat=" {:.1f}",ticklabelspace=50)
        Colorbar(fig[2,4], hm4, tickformat=" {:.1f}",ticklabelspace=50)
        colsize!(fig.layout, 1, Aspect(1, 1.0))
        colsize!(fig.layout, 3, Aspect(1, 1.0))
        # colgap!(fig.layout, 2, Relative(0.05))
        # resize_to_layout!(fig)

        if show_figure
            display(fig)
        end

        new(state, catalog, stepper, plot_every, 0, fig, axs, obs, L, outpath, save_movie, save_figure, save_when, io)
    end


end


function (rsPlotter::RSPlotter)()
    step = rsPlotter.stepper.step

    dx = rsPlotter.state.dx
    tau = rsPlotter.state.tau
    V = rsPlotter.state.V
    theta = rsPlotter.state.theta
    catalog = rsPlotter.catalog
    nevents = rsPlotter.eventn
    event_n = catalog.n_events

    if step % rsPlotter.plot_every == 0

        rsPlotter.obs[1][] = dx'
        rsPlotter.obs[2][] = log10.(tau')
        rsPlotter.obs[3][] = log10.(V')
        rsPlotter.obs[4][] = log10.(theta)'
        if event_n > nevents
            time = catalog.t[catalog.n_events]/(365*24*60*60)
            mag = catalog.mag[catalog.n_events]
            rsPlotter.obs[5][] = push!(rsPlotter.obs[5][], time)
            rsPlotter.obs[6][] = push!(rsPlotter.obs[6][], mag)
            xlims!(rsPlotter.axs[5], -5, time+10)
            rsPlotter.eventn +=1
        end

        stepper_time = round(rsPlotter.stepper.time /(365*24*60*60), digits=3)
        rsPlotter.label.text = "Simulation time: $stepper_time years\n Step: $step"

        if rsPlotter.save_movie
            recordframe!(rsPlotter.io)
        end

        if rsPlotter.save_figure
            if !isempty(rsPlotter.save_when)
                if step in rsPlotter.save_when
                    start_time = string(now())
                    start_time = replace(start_time, ":"=>"_", "-"=>"_")
                    save("$(rsPlotter.outpath)/$start_time.pdf", rsPlotter.fig, backend=CairoMakie)
                end
            else
                start_time = string(now())
                start_time = replace(start_time, ":"=>"_", "-"=>"_")
                save("$(rsPlotter.outpath)/$start_time.pdf", rsPlotter.fig, backend=CairoMakie)
            end

        end


        yield()
    end

end


function plotPointSample(pointSampler::PointSampler, sampler_quantity::String, figdisplay=false; show_legend::Bool=true)

    point = pointSampler.sample_point_id
    pointx = pointSampler.sample_point_x
    pointy = pointSampler.sample_point_y

    fig = Figure(size=(1920,1080))


    ax = Axis(fig[1,1], title="Sample point $point comparison (x:$pointx, y:$pointy)", xlabel="Time [yr]", ylabel="$sampler_quantity")


    lines!(ax, pointSampler.times/(365*24*60*60), getproperty(pointSampler, Symbol(sampler_quantity)), label="highseas", color=:black, linewidth=5)

    ax.titlesize=40
    ax.xlabelsize = 40
    ax.ylabelsize = 40
    ax.xticklabelsize = 40
    ax.yticklabelsize = 40
    if show_legend
        axislegend(labelsize=40)
    end

    if figdisplay
        display(fig)
    end

    return fig, ax

end
function plotPointSample(pointSampler::PointSampler, sampler_quantity::String, scale::Function, figdisplay=false; show_legend::Bool=true)

    point = pointSampler.sample_point_id
    pointx = pointSampler.sample_point_x
    pointy = pointSampler.sample_point_y

    fig = Figure(size=(1920,1080))


    ax = Axis(fig[1,1], title="Sample point $point comparison (x:$pointx, y:$pointy)", xlabel="Time [yr]", ylabel="$(string(scale))($sampler_quantity)")


    lines!(ax, pointSampler.times/(365*24*60*60), scale.(getproperty(pointSampler, Symbol(sampler_quantity))), label="highseas", color=:black, linewidth=5)

    ax.titlesize=40
    ax.xlabelsize = 40
    ax.ylabelsize = 40
    ax.xticklabelsize = 40
    ax.yticklabelsize = 40
    if show_legend
        axislegend(labelsize=40)
    end

    if figdisplay
        display(fig)
    end

    return fig, ax

end
function plotPointSample(pointSampler::PointSampler, ref_path::String, quantity::String, sampler_quantity::String, figdisplay=false; show_legend::Bool=true)

    point = pointSampler.sample_point_id
    pointx = pointSampler.sample_point_x
    pointy = pointSampler.sample_point_y

    strk = format(pointx, width=4, zeropadding=true, signed=true, precision=0)
    dp = format(pointy, width=4, zeropadding=true, signed=true, precision=0)

    paths = glob("**/*strk$(strk)dp$(dp).csv", ref_path)
    data = Array{CSV.File, 1}(undef, length(paths))
    label = Array{String, 1}(undef, length(paths))
    fig = Figure(size=(1920,1080), figure_padding=30)


    ax = Axis(fig[1,1], title="Sample point $point comparison (x:$strk, y:$dp)", xlabel="Time [yr]", ylabel="$sampler_quantity")


    for i in eachindex(paths)
        path = paths[i]
        data = CSV.File(open(path))
        label = splitpath(path)[end-1]
        lines!(ax, data.t/(365*24*60*60), getproperty(data, Symbol(quantity)), label=label, linewidth=5)
    end

    lines!(ax, pointSampler.times/(365*24*60*60), getproperty(pointSampler, Symbol(sampler_quantity)), label="highseas", color=:black, linewidth=5)

    ax.titlesize=40
    ax.xlabelsize = 40
    ax.ylabelsize = 40
    ax.xticklabelsize = 40
    ax.yticklabelsize = 40

    if show_legend
        axislegend(labelsize=40)
    end


    if figdisplay
        display(fig)
    end
    return fig, ax

end
function plotPointSample(pointSampler::PointSampler, ref_path::String, quantity::String, sampler_quantity::String, scale::Function, figdisplay=false; show_legend::Bool=true)

    point = pointSampler.sample_point_id
    pointx = pointSampler.sample_point_x
    pointy = pointSampler.sample_point_y


    strk = format(pointx, width=4, zeropadding=true, signed=true, precision=0)
    dp = format(pointy, width=4, zeropadding=true, signed=true, precision=0)

    paths = glob("**/*strk$(strk)dp$(dp).csv", ref_path)
    data = Array{CSV.File, 1}(undef, length(paths))
    label = Array{String, 1}(undef, length(paths))
    fig = Figure(size=(1920,1080), figure_padding=30)


    ax = Axis(fig[1,1], title="Sample point $point comparison (x:$strk, y:$dp)", xlabel="Time [yr]", ylabel="$(string(scale))($sampler_quantity)")


    for i in eachindex(paths)
        path = paths[i]
        data = CSV.File(open(path))
        label = splitpath(path)[end-1]
        lines!(ax, data.t/(365*24*60*60), getproperty(data, Symbol(quantity)), label=label, linewidth=5)
    end

    lines!(ax, pointSampler.times/(365*24*60*60), scale.(getproperty(pointSampler, Symbol(sampler_quantity))), label="highseas", color=:black, linewidth=5)

    ax.titlesize=40
    ax.xlabelsize = 40
    ax.ylabelsize = 40
    ax.xticklabelsize = 40
    ax.yticklabelsize = 40

    if show_legend
        axislegend(labelsize=40)
    end


    if figdisplay
        display(fig)
    end

    return fig, ax

end

function plotSection(sectionSampler::SectionSampler, grid::AbstractGrid, s_slip_freq=50, as_slip_freq=50, figdisplay=false)


    X = grid.X
    Y = grid.Y
    section = sectionSampler.section
    seismic_slips = section[section[:,1] .> 1e-2, 2:end]
    aseismic_slips = section[section[:,1] .<= 1e-7, 2:end]

    fig = Figure(size=(480,1080))
    if sectionSampler.axis == "x"
        ax = Axis(fig[1,1], title="Along dip slip profile (x = $(sectionSampler.coord))",xlabel="Dip distance [Km]", ylabel="Cumulative slip")
        series!(ax, Y/1000, seismic_slips[1:s_slip_freq:end,:], solid_color=:red, linewidth=1)
        series!(ax, Y/1000, aseismic_slips[1:as_slip_freq:end,:], solid_color=:blue, linewidth=1)
    else
        ax = Axis(fig[1,1], title="Along strike slip profile (y = $(sectionSampler.coord))",xlabel="Strike distance [Km]", ylabel="Cumulative slip")
        series!(ax, X/1000, seismic_slips[1:s_slip_freq:end,:], solid_color=:red, linewidth=1)
        series!(ax, X/1000, aseismic_slips[1:as_slip_freq:end,:], solid_color=:blue, linewidth=1)
    end

    tightlimits!(ax)
    resize_to_layout!(fig)

    ax.titlesize=20
    ax.xlabelsize = 20
    ax.ylabelsize = 20
    ax.xticklabelsize = 20
    ax.yticklabelsize = 20

    legend_seismic = LineElement(color=:red, linewidth=1)
    legend_aseismic = LineElement(color=:blue, linewidth=1)

    axislegend(ax, [legend_seismic, legend_aseismic], ["Seismic", "Aseismic"])

    if figdisplay
        display(fig)
    end

    return fig, ax
end


function plotDomain(domain::AbstractDomain, dot_grid::Bool=false; figdisplay::Bool=false)
    fig = Figure(size=(480,480))
    ax = Axis(fig[1,1], aspect = DataAspect(), xlabel= "X [m]", ylabel= "Y [m]", title="Simulated domain")

    grid  = domain.grid
    fault = domain.fault
    patch = domain.patch
    nucleation = domain.nucleation


    heatmap!(ax, grid.X, grid.Y, Matrix(patch.dRS'),colormap=[(:black), :cyan], rasterize=10)

    heatmap!(ax, grid.X, grid.Y, Matrix(fault.dCR'),colormap=[(:white, 0.), :gray96], rasterize=10)
    # heatmap!(ax, grid.X, grid.Y, fault.dLO',colormap=[(:white, 0.), :cyan])


    heatmap!(ax, grid.X, grid.Y, Matrix(patch.dRW'),colormap=[(:white,0.), :springgreen1], rasterize=10)

    if patch.h > 0.0
        heatmap!(ax, grid.X, grid.Y, Matrix(patch.dTR'),colormap=[(:white,0.), :yellow], rasterize=10)
    end

    if ~(typeof(nucleation) <: EmptyNucleation)
        heatmap!(ax, grid.X, grid.Y, Matrix(nucleation.dNU'),colormap=[(:white,0.), :darkgreen], rasterize=10)
        # scatter!(ax, nucleation.xi, nucleation.yi, color=:black)
    end

    if dot_grid
        scatter!(ax, [(x, y) for x in grid.X for y in grid.Y], markersize=3,strokecolor=:white,strokewidth=0.5)
    end

    tightlimits!(ax)
    resize_to_layout!(fig)

    if figdisplay
        display(fig)
    end

    return fig, ax

end

function plotDomain(ax::Axis, domain::AbstractDomain, dot_grid::Bool=false)
    # fig = Figure(size=(480,480))
    # ax = Axis(fig[1,1], aspect = DataAspect(), xlabel= "X [m]", ylabel= "Y [m]", title="Simulated domain")

    grid  = domain.grid
    fault = domain.fault
    patch = domain.patch
    nucleation = domain.nucleation


    heatmap!(ax, grid.X, grid.Y, Matrix(patch.dRS'),colormap=[(:black), :cyan], rasterize=10)

    heatmap!(ax, grid.X, grid.Y, Matrix(fault.dCR'),colormap=[(:white, 0.), :gray96], rasterize=10)
    # heatmap!(ax, grid.X, grid.Y, fault.dLO',colormap=[(:white, 0.), :cyan])


    heatmap!(ax, grid.X, grid.Y, Matrix(patch.dRW'),colormap=[(:white,0.), :springgreen1], rasterize=10)

    if patch.h > 0.0
        heatmap!(ax, grid.X, grid.Y, Matrix(patch.dTR'),colormap=[(:white,0.), :yellow], rasterize=10)
    end

    if ~(typeof(nucleation) <: EmptyNucleation)
        heatmap!(ax, grid.X, grid.Y, Matrix(nucleation.dNU'),colormap=[(:white,0.), :darkgreen], rasterize=10)
        # scatter!(ax, nucleation.xi, nucleation.yi, color=:black)
    end

    if dot_grid
        scatter!(ax, [(x, y) for x in grid.X for y in grid.Y], markersize=3,strokecolor=:white,strokewidth=0.5)
    end

    tightlimits!(ax)

end

function plotDomain(domain::AbstractDomain, sample_point::PointSampler, sample_section::SectionSampler, dot_grid::Bool=false; figdisplay::Bool=false, sample_point_kwargs=(), sample_section_kwargs=())

    fig, ax = plotDomain(domain, dot_grid)


    scatter!(ax, sample_point.sample_point_x, sample_point.sample_point_y; sample_point_kwargs...)

    if sample_section.axis == "y"
        hlines!(ax, sample_section.coord; sample_section_kwargs...)
    else
        vlines!(ax, sample_section.coord; sample_section_kwargs...)
    end

    if figdisplay
        display(fig)
    end
    return fig, ax

end


function plotCatalog(catalog::AbstractCatalog, quantity::String; figdisplay::Bool=false, ax_kwargs=(), stem_kwargs=())

    n_events = catalog.n_events
    trimmed_catalog = Catalog(catalog.catalog[1:n_events, :])
    data = getfield(trimmed_catalog, Symbol(quantity))

    fig = Figure(size=(1920,1080), figure_padding=30)


    ax = Axis(fig[1,1], title="Simulated catalog", xlabel="Time [yrs]", ylabel=quantity; ax_kwargs...)

    stem!(ax, trimmed_catalog.t/(365*24*60*60), data; stem_kwargs...)

    ax.titlesize=30
    ax.xticklabelsize = 25
    ax.xlabelsize = 25
    ax.ylabelsize = 25
    ax.yticklabelsize = 25

    # axislegend(ax)

    if figdisplay
        display(fig)
    end

    return fig, ax
end
function plotCatalog(catalog::AbstractCatalog, quantity::String, ax::Axis; stem_kwargs=())

    n_events = catalog.n_events
    trimmed_catalog = Catalog(catalog.catalog[1:n_events, :])
    data = getfield(trimmed_catalog, Symbol(quantity))

    stem!(ax, trimmed_catalog.t/(365*24*60*60), data; stem_kwargs...)

    return ax
end


function plotGradient(domain::AbstractDomain, gradient::AbstractArray, alpha=0.5; figdisplay::Bool=false)

    fig, ax = plotDomain(domain)

    heatmap!(ax, domain.grid.X, domain.grid.Y, gradient', alpha=alpha)

    if figdisplay
        display(fig)
    end

    return fig, ax
end
