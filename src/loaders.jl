
"""
    LoadedStep <: AbstractLoadedObject

Loaded step

### Fields

+ `state::AbstractState` -- Saved state of the step
+ `step::Int` -- Step
+ `time::Float64` -- Time of the step


"""
struct LoadedStep <: AbstractLoadedObject
    state::AbstractState
    step::Int
    time::Float64

    function LoadedStep(state::AbstractState, step::Int, time::Float64)
        new(state, step, time)
    end
    function LoadedStep(input::Tuple)
        state, step, time = input
        new(state, step, time)
    end
end


"""
    LoadedSamplers <: AbstractLoadedObject

Loaded samplers

### Fields

+ `n_samplers::Int` -- Number of samples in the SamplerSaver
+ `info::Dict` -- Information of the saved samplers
+ `samplers::Vector` -- Samplers

"""
struct LoadedSamplers <: AbstractLoadedObject

    n_samplers::Int
    info::Dict
    samplers::Vector

    function LoadedSamplers(n_samplers::Int, info::Dict, samplers::Vector)
        new(n_samplers, info, samplers)
    end


    function LoadedSamplers(input::Vector{<:AbstractSampler})

        samplers = input
        n_samplers = length(input)
        info = Dict{String, Vector}([])

        names = @. String(nameof(typeof(samplers)))
        unames = unique(names)
        for n in unames
            info[n] = []
        end


        for i in eachindex(samplers)
            sampler = samplers[i]
            name = String(nameof(typeof(sampler)))

            if name == "PointSampler"
                append!(info[name], [(point_id=sampler.sample_point_id,)])
            elseif name == "SectionSampler"
                coord = sampler.coord
                axis  = sampler.axis
                append!(info[name], [(axis=axis, coord=coord)])
            else
            end
        end

        new(n_samplers, info, samplers)

    end
end

function loadObj(input::Tuple)
    return LoadedStep(input)
end

function loadObj(input::Union{AbstractCatalog, JLD2.ReconstructedMutable})
    return Catalog(input.catalog)
end

function loadObj(input::Union{AbstractCatalog, JLD2.ReconstructedMutable}, n_events::Int)
    catalog = input.catalog[1:n_events, :]

    return Catalog(catalog)
end

function loadObj(input::Vector{<:AbstractSampler})

    return LoadedSamplers(input)
end
function loadObj(input::AbstractSampler)

    return LoadedSamplers([input])
end


"""
    loadData(input::String)
    loadData(input::String, n_events::Int)

Load AbstractSaver data

### Input

- `input::String` -- Input path
- `n_events::Int` -- Number of events to load

### Notes

- n_events is used to load catalogs up to a certain row
"""
function loadData(input::String)
    data = load(input)["data"]
    return loadObj(data)
end

function loadData(input::String, n_events::Int)
    data = load(input)["data"]
    return loadObj(data, n_events)
end


function loadLog(input::String)
    log = SimulationLog(input)
    return log
end

"""
    loadSSH(url::String, username::String, private_file::String, public_file::String, path::String)

Load AbstracSaver data using SSH

### Input

- `url:String` -- ssh url
- `username:String` -- username
- `private_file:String` -- ssh private key
- `public_file:String` -- ssh pub key
- `path::String` -- Path of the data to read

"""
function loadSSH(url, username, private_file, public_file, path)
    # url = ENV["elja_url"]
    # username = ENV["elja_user"]
    # private_file = ENV["elja_private"]
    # public_file = ENV["elja_pub"]
    sftp = SFTP(url, username, public_file, private_file)

    ssh_data = SFTPClient.download(sftp, path)

    if occursin(".log", path)
        data = loadLog(ssh_data)
        return data

    else
        data  = loadData(ssh_data)
        return data

    end

end
