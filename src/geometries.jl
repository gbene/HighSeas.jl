function fractalsurface(n, H, seed)
    rand_gen = Xoshiro(seed)

    N = 2^n

    L = zeros(N+1,N+1)

    R = randn(rand_gen, 3,3)

    initial = [1,2^(n-1),2^n+1]

    for i in 1:3
        for j in 1:3
            L[initial[i], initial[j]]=R[i,j]
        end
    end

    idx = findall(!iszero, L)
    r = Int(sqrt(length(idx)))


    for l=1:n-1
        mid = zeros(Int, r-1)
        for i=1:r-1
            mid[i]=Int((idx[i][1]+idx[i+1][1])÷2);
            for j=1:r
                L[mid[i],idx[j][1]] = mean([L[idx[i][1],idx[j][1]], L[idx[i+1][1], idx[j][1]]]) + randn(rand_gen)*2^(-H*(l+1));
                L[idx[j][1], mid[i]] = mean([L[idx[j][1], idx[i][1]], L[idx[j][1], idx[i+1][1]]]) + randn(rand_gen)*2^(-H*(l+1));
            end
        end
        for i=1:r-1
            for j=1:r-1
                L[mid[i],mid[j]] = mean([L[idx[i][1],idx[j][1]], L[idx[i][1], idx[j+1][1]], L[idx[i+1][1], idx[j][1]], L[idx[i+1][1], idx[j+1][1]]])+randn(rand_gen)*2^(-H*(l+1));
            end
        end

        idx = findall(!iszero, L)

        r = Int(sqrt(length(idx)));

    end

    R = zeros(r,r)

    for i=1:r
        for j=1:r
            R[i,j] = L[idx[i][1],idx[j][1]];
        end
    end

    return R
end

function fractalasperity(n, H, seed)

    surf = fractalsurface(n, H, seed)
    fractal = Int8.(surf .< -1)
    return fractal
end



"""
    Grid <: AbstractGrid

Create a grid object.

### Fields

+ `cell_sizex::Float64` -- Size of the cell along x (m)
+ `cell_sizey::Float64` -- Size of the cell along y (m)
+ `cell_area::Float64` -- Area of the cell
+ `W::Float64` -- width of the entire domain
+ `L::Float64` -- length of the entire domain
+ `n_elementsx::Int` -- number of elements on the x dimension
+ `n_elementsy::Int` -- number of elements on the y dimension
+ `X::StepRangeLen` -- X range
+ `Y::StepRangeLen` -- Y range
+ `x::AbstractArray{Float64}` -- x coordinates array
+ `y::AbstractArray{Float64}` -- y coordinates array


### Examples

- `Grid(input_dict::Dict)` -- Create a grid from an input dict


"""
struct Grid{M<:AbstractArray{Float64}} <: AbstractGrid
    cell_sizex::Float64
    cell_sizey::Float64

    cell_area::Float64
    W::Float64    # width of the entire domain
    L::Float64    # length of the entire domain

    n_elementsx::Int # number of elements on the x dimension
    n_elementsy::Int # number of elements on the y dimension

    X::StepRangeLen  # X range
    Y::StepRangeLen  # Y range

    x::M # x coordinates mesh
    y::M # y coordinates mesh

    function Grid(input_dict::Dict)

        cell_sizex     = input_dict["cellsizex"]
        cell_sizey     = input_dict["cellsizey"]

        L             = input_dict["L"]
        W             = input_dict["W"]

        n_elementsx   = Int(L/cell_sizex)+1
        n_elementsy   = Int(W/cell_sizey)+1

        L_limits = L/2
        W_limits = W/2


        X = -L_limits:cell_sizex:L_limits
        Y = -W_limits:cell_sizey:W_limits

        x = X'.*ones(n_elementsy, n_elementsx) # The ys are the rows, xs are the columns
        y = Y.*ones(n_elementsy, n_elementsx)

        cell_area = cell_sizex*cell_sizey

        new{typeof(x)}(cell_sizex, cell_sizey, cell_area, L, W, n_elementsx, n_elementsy, X, Y, x, y)
    end

    function Grid{M}(cell_sizex, cell_sizey, cell_area, L, W, n_elementsx, n_elementsy, X, Y, x::M, y::M) where M
        new{M}(cell_sizex, cell_sizey, cell_area, L, W, n_elementsx, n_elementsy, X, Y, x, y)
    end


end


"""
    PowerGrid <: AbstractPowerGrid


Create a grid object in which cells are square and the number of elements in the grid is a power of 2.




### Fields

+ `cell_sizex::Float64` -- Size of the cell along x (m)
+ `cell_sizey::Float64` -- Size of the cell along y (m)
+ `cell_area::Float64`  -- Area of the cell (m2)
+ `W::Float64` -- width of the entire domain
+ `L::Float64` -- length of the entire domain
+ `domain_powerx::Int` -- Power of 2 along the x dimension
+ `domain_powery::Int` -- Power of 2 along the y dimension
+ `n_elementsx::Int` -- number of elements on the x dimension
+ `n_elementsy::Int` -- number of elements on the y dimension
+ `X::StepRangeLen` -- X range
+ `Y::StepRangeLen` -- Y range
+ `x::AbstractArray{Float64}` -- x coordinates array
+ `y::AbstractArray{Float64}` -- y coordinates array

### Notes

To define the closest power of 2 for x and y, a rounding operation is performed as follows: round(log2(L/cell_size)), round(log2(W/cell_size))

### Examples

-- `PowerGrid(input_dict::Dict)` -- Create a dictionary of input values

"""
struct PowerGrid{M<:AbstractArray{Float64}} <: AbstractPowerGrid

    cell_sizex::Float64
    cell_sizey::Float64

    cell_area::Float64

    W::Float64    # width of the entire domain
    L::Float64    # length of the entire domain


    domain_powerx::Int #Power of 2 along the x dimension
    domain_powery::Int #Power of 2 along the y dimension

    n_elementsx::Int # number of elements on the x dimension
    n_elementsy::Int # number of elements on the y dimension


    X::StepRangeLen  # X range
    Y::StepRangeLen  # Y range

    x::M # x coordinates mesh
    y::M # y coordinates mesh

    Lratio::Float64
    Wratio::Float64
    function PowerGrid(input_dict::Dict)

        L = 0.
        W = 0.
        cell_sizex = 0.
        cell_sizey = 0.
        domain_powerx = 0
        domain_powery = 0

        if "dpx" in keys(input_dict) && "cellsizex" in keys(input_dict)
            domain_powerx = Int(input_dict["dpx"])
            domain_powery = Int(input_dict["dpy"])
            cell_sizex     = input_dict["cellsizex"]
            cell_sizey     = input_dict["cellsizey"]

            L = cell_sizex*2^domain_powerx
            W = cell_sizey*2^domain_powery

            input_dict["L"] = L
            input_dict["W"] = W

            println("Fixed cell size and domain power will return a different domain size: $(cell_sizex*2^domain_powerx) x $(cell_sizey*2^domain_powery)")
        elseif "dpx" in keys(input_dict)
            domain_powerx = Int(input_dict["dpx"])
            domain_powery = Int(input_dict["dpy"])

            cell_sizex = input_dict["L"]/2^domain_powerx
            cell_sizey = input_dict["W"]/2^domain_powery

            input_dict["cellsizex"] = cell_sizex
            input_dict["cellsizey"] = cell_sizey

            println("Fixed domain power and domain size will return a different cellsize: $cell_sizex x $cell_sizey")

        elseif "cellsizex" in keys(input_dict)
            cell_sizex     = input_dict["cellsizex"]
            cell_sizey     = input_dict["cellsizey"]

            domain_powerx  = round(Int, log2(input_dict["L"]/cell_sizex))
            domain_powery  = round(Int, log2(input_dict["W"]/cell_sizey))

            input_dict["dpx"] = domain_powerx
            input_dict["dpy"] = domain_powery
            println("Fixed cell size will return a different domain size: $(cell_sizex*2^domain_powerx) x $(cell_sizey*2^domain_powery)")


        end

        n_elementsx   = 2^domain_powerx
        n_elementsy   = 2^domain_powery


        @assert cell_sizex === cell_sizey "Cell is not square!"

        L_domain = (cell_sizex*n_elementsx)
        W_domain = (cell_sizey*n_elementsy)

        Lratio = L_domain/L
        Wratio = W_domain/W

        L_limits = L_domain/2
        W_limits = W_domain/2


        X = -L_limits:cell_sizex:L_limits-1
        Y = -W_limits:cell_sizey:W_limits-1

        x = X'.*ones(n_elementsy, n_elementsx) # The ys are the rows, xs are the columns
        y = Y.*ones(n_elementsy, n_elementsx)

        cell_area = cell_sizex*cell_sizey

        new{typeof(x)}(cell_sizex, cell_sizey, cell_area, L_domain, W_domain, domain_powerx, domain_powery, n_elementsx, n_elementsy, X, Y, x, y, Lratio, Wratio)
    end

    function PowerGrid{M}(cell_sizex, cell_sizey, cell_area, L_domain, W_domain, domain_powerx, domain_powery, n_elementsx, n_elementsy, X, Y, x::M, y::M, Lratio, Wratio) where M
        new{M}(cell_sizex, cell_sizey, cell_area, L_domain, W_domain, domain_powerx, domain_powery, n_elementsx, n_elementsy, X, Y, x, y, Lratio, Wratio)
    end

end

"""
    RectangleFault <: AbstractFault

Create a rectangular fault

### Fields

+ `Wf::Float64` -- half width of the fault
+ `Lf::Float64` -- half length of the fault
+ `dLO::AbstractArray{Int8}` --  Mask indicating the loading area
+ `dCR::AbstractArray{Int8}` -- Mask indicating the creeping region

### Notes

- When using GPUs, it is possible to decide where the masks reside using `gpu_id`

### Examples

- `RectangleFault(input_dict::Dict, grid::AbstractGrid; gpu_id=0)` -- Create a rectangle fault from an `AbstractGrid`

"""
struct RectangleFault{M<:AbstractArray{Int8}} <: AbstractFault # Try if AbstractArray{Bool} works with FastBroadcasting

    Wf::Float64 # half width of the fault
    Lf::Float64 # half length of the fault

    dLO::M # Mask indicating inside the loading area
    dCR::M # Mask indicating the creeping region


    function RectangleFault(input_dict::Dict, grid::AbstractGrid; gpu_id::Int=0)

        Wf            = input_dict["Wf"]
        Lf            = input_dict["Lf"]


        x = grid.x
        y = grid.y


        dLO = @. Int8( (-Lf <= x <= Lf)*(-Wf <= y <= Wf));
        dCR = @. Int8(dLO == 0);

        if typeof(get_backend()) <: AbstractGPUBackend
            dLO = memcopy(dLO, gpu_id)
            dCR = memcopy(dCR, gpu_id)
        end

        new{typeof(dLO)}(Wf, Lf, dLO, dCR)
    end

    function RectangleFault{M}(Wf, Lf, dLO::M, dCR::M) where M
        new{M}(Wf, Lf, dLO, dCR)
    end

end


struct CircularFault{M<:AbstractArray{Int8}} <: AbstractFault # Try if AbstractArray{Bool} works with FastBroadcasting

    Wf::Float64 # half width of the fault
    Lf::Float64 # half length of the fault

    dLO::M # Mask indicating inside the loading area
    dCR::M # Mask indicating the creeping region


    function CircularFault(input_dict::Dict, grid::AbstractGrid; gpu_id::Int=0)

        Wf            = input_dict["Wf"]
        Lf            = input_dict["Lf"]

        @assert Wf == Lf "Width and length are not the same!"


        x = grid.x
        y = grid.y


        dLO = @. Int8( sqrt(x^2+y^2) < Wf);
        dCR = @. Int8(dLO == 0);

        if typeof(get_backend()) <: AbstractGPUBackend
            dLO = memcopy(dLO, gpu_id)
            dCR = memcopy(dCR, gpu_id)
        end

        new{typeof(dLO)}(Wf, Lf, dLO, dCR)
    end

    function CircularFault(input_dict::Dict, grid::AbstractGrid, ratio::Float64; gpu_id::Int=0)

        Lf = (input_dict["L"]*ratio)/2
        Wf = (input_dict["W"]*ratio)/2

        @assert Wf == Lf "Width and length are not the same!"

        input_dict["Wf"] = Wf
        input_dict["Lf"] = Lf



        x = grid.x
        y = grid.y


        dLO = @. Int8( sqrt(x^2+y^2) < Wf);
        dCR = @. Int8(dLO == 0);

        if typeof(get_backend()) <: AbstractGPUBackend
            dLO = memcopy(dLO, gpu_id)
            dCR = memcopy(dCR, gpu_id)
        end

        new{typeof(dLO)}(Wf, Lf, dLO, dCR)
    end

    function CircularFault{M}(Wf, Lf, dLO::M, dCR::M) where M
        new{M}(Wf, Lf, dLO, dCR)
    end

end


"""
    RectanglePatch(input_dict, grid) <: AbstractPatch

Create a rectangular slip patch

# Attributes

+ `w::Float64` -- half width of the rate weakening zone
+ `l::Float64` -- half length of the rate weakening zone
+ `h::Float64` -- Buffer between RW and RS
+ `dRW::AbstractArray{Int8}` -- Mask indicating the rate weakening zone
+ `dRS::AbstractArray{Int8}` -- Mask indicating the rate strengthening zone
+ `dTR::AbstractArray{Int8}` -- Mask indicating the transition between RS and RW

### Notes

- `h` can be set to 0, i.e. entails that there is no transition zone between RW and RS.
- When using GPUs, it is possible to decide where the masks reside using `gpu_id`


### Examples

- `RectanglePatch(input_dict::Dict, grid::AbstractGrid; gpu_id=0)` -- Create a rectangle fault from an `AbstractGrid`
"""
struct RectanglePatch{M<:AbstractArray{Int8}} <: AbstractPatch
    w::Float64  # half width of the rate weakening zone
    l::Float64  # half length of the rate weakening zone
    h::Float64  # Buffer between RW and RS

    dRW::M # Mask indicating inside the rate weakening zone
    dRS::M # Mask indicating inside the rate strengthening zone
    dTR::M # Mask indicating the transition between RS and RW


    function RectanglePatch(input_dict::Dict, grid::AbstractGrid; gpu_id::Int=0)
        w             = input_dict["w"]
        l             = input_dict["l"]
        h             = input_dict["h"]


        x = grid.x
        y = grid.y

        dRW = @. Int8((-l <= x <= l) * (-w <= y <= w)); #inside rate/velocity weakening area
        dRS = @. Int8(dRW==0); #inside rate/velocity strengthening area
        dTR = @. Int8(((( l <= abs(x) <= l+h)*(abs(y)<=w+h))+(( w <= abs(y) <= w+h)*(abs(x)<=l+h)))>=1); #Transition zone between RS and RW

        if typeof(get_backend()) <: AbstractGPUBackend
            dRW = memcopy(dRW, gpu_id)
            dRS = memcopy(dRS, gpu_id)
            dTR = memcopy(dTR, gpu_id)

        end

        new{typeof(dRW)}(w, l, h, dRW, dRS, dTR)

    end

    function RectanglePatch{M}(w, l, h, dRW::M, dRS::M, dTR::M) where M
        new{typeof(dRW)}(w, l, h, dRW, dRS, dTR)
    end

end



struct CircularPatch{M<:AbstractArray{Int8}} <: AbstractPatch
    w::Float64  # half width of the rate weakening zone
    l::Float64  # half length of the rate weakening zone
    h::Float64  # Buffer between RW and RS

    dRW::M # Mask indicating inside the rate weakening zone
    dRS::M # Mask indicating inside the rate strengthening zone
    dTR::M # Mask indicating the transition between RS and RW


    function CircularPatch(input_dict::Dict, grid::AbstractGrid; gpu_id::Int=0)
        w             = input_dict["w"]
        l             = input_dict["l"]
        h             = input_dict["h"]

        @assert w == l "Width and length of patch are not the same!!"


        x = grid.x
        y = grid.y

        dRW = @. Int8(sqrt(x^2+y^2) <= w); #inside rate/velocity weakening area
        dRS = @. Int8(dRW==0); #inside rate/velocity strengthening area
        dTR = @. Int8( (sqrt(x^2+y^2) >= w) * (sqrt(x^2+y^2) < w+h)); #Transition zone between RS and RW

        if typeof(get_backend()) <: AbstractGPUBackend
            dRW = memcopy(dRW, gpu_id)
            dRS = memcopy(dRS, gpu_id)
            dTR = memcopy(dTR, gpu_id)

        end

        new{typeof(dRW)}(w, l, h, dRW, dRS, dTR)

    end

    function CircularPatch(input_dict::Dict, grid::AbstractGrid, ratio::Float64; gpu_id::Int=0)
        w             = input_dict["Wf"] * ratio
        l             = input_dict["Lf"] * ratio
        h             = input_dict["h"]

        @assert w == l "Width and length of patch are not the same!!"

        input_dict["w"] = w
        input_dict["l"] = l



        x = grid.x
        y = grid.y

        dRW = @. Int8(sqrt(x^2+y^2) <= w); #inside rate/velocity weakening area
        dRS = @. Int8(dRW==0); #inside rate/velocity strengthening area
        dTR = @. Int8( (sqrt(x^2+y^2) >= w) * (sqrt(x^2+y^2) < w+h)); #Transition zone between RS and RW

        if typeof(get_backend()) <: AbstractGPUBackend
            dRW = memcopy(dRW, gpu_id)
            dRS = memcopy(dRS, gpu_id)
            dTR = memcopy(dTR, gpu_id)

        end

        new{typeof(dRW)}(w, l, h, dRW, dRS, dTR)

    end

    function CircularPatch{M}(w, l, h, dRW::M, dRS::M, dTR::M) where M
        new{typeof(dRW)}(w, l, h, dRW, dRS, dTR)
    end

end


"""
    CustomPatch <: AbstractPatch


Create a custom slip patch object using coordinates of a polygon.


### Fields

+ `w::Float64` -- half width of the rate weakening zone
+ `l::Float64` -- half length of the rate weakening zone
+ `h::Float64` -- Buffer between RW and RS
+ `dRW::AbstractArray{Int8}` -- Mask indicating the rate weakening zone
+ `dRS::AbstractArray{Int8}` -- Mask indicating the rate strengthening zone
+ `dTR::AbstractArray{Int8}` -- Mask indicating the transition between RS and RW

### Notes

- If no width or length are defined, then the bounding box of the polygon will be used
- If no buffer is defined, then no buffer will be used.
- If a buffer size, then it will be defined as the area between the polygon and a scaled up version of it such that the perpendicular distance between the same point in the two shapes is  = h
- If a buffer polygon is defined then it will be used to create the buffer and h will be calculated as the difference between the bounding box half-length of the buffer and custom patch.
- When using GPUs, it is possible to decide where the masks reside using `gpu_id`

### Examples

- `CustomPatch(points::AbstractMatrix{Float64}, grid::AbstractGrid)` -- Create patch from polygon, no buffer
- `CustomPatch(points::AbstractMatrix{Float64}, grid::AbstractGrid; w=w, l=l, h=h)` -- Create patch from polygon, specifying w, l and buffer
- `CustomPatch(points::AbstractMatrix{Float64}, grid::AbstractGrid, buffer_points::AbstractMatrix{Float64})` -- Create patch from polygon and buffer polygon
"""
struct CustomPatch{M<:AbstractArray{Int8}} <: AbstractPatch
    w::Float64  # half width of the rate weakening zone
    l::Float64  # half length of the rate weakening zone
    h::Float64  # Buffer between RW and RS

    dRW::M # Mask indicating inside the rate weakening zone
    dRS::M # Mask indicating inside the rate strengthening zone
    dTR::M # Mask indicating the transition between RS and RW


    function CustomPatch(points::AbstractMatrix{Float64}, grid::AbstractGrid; w::Float64=NaN, l::Float64=NaN, h::Float64=NaN, gpu_id::Int=0)


        x = grid.x
        y = grid.y

        g = [vec(x) vec(y)]
        shape = Fractalizer.ClosedShape(points)


        mask = inpoly2(g, shape.points, shape.edges)[:,1]
        dRW = map(Int8, reshape(mask, size(x)))


        if isnan(h)
            dTR = zeros(Int8, grid.n_elementsy, grid.n_elementsx); #Transition zone between RS and RW
        else
            s = [1+2*h/shape.l, 1+2*h/shape.w]
            buffer = shape*s
            maskb = inpoly2(g, buffer.points, buffer.edges)[:,1]
            dTR = map(Int8, reshape(maskb, size(x)))
            dTR .-= dRW
        end

        if isnan(w)
            w = shape.w/2
        end
        if isnan(l)
            l = shape.l/2
        end

        dRS = @. Int8(dRW==0); #inside rate/velocity strengthening area



        if typeof(get_backend()) <: AbstractGPUBackend
            dRW = memcopy(dRW, gpu_id)
            dRS = memcopy(dRS, gpu_id)
            dTR = memcopy(dTR, gpu_id)

        end

        new{typeof(dRW)}(w, l, h, dRW, dRS, dTR)

    end

    function CustomPatch(points::AbstractMatrix{Float64}, grid::AbstractGrid, buffer_points::AbstractMatrix{Float64}; w::Float64=NaN, l::Float64=NaN, gpu_id::Int=0)


        x = grid.x
        y = grid.y

        g = [vec(x) vec(y)]
        shape = ClosedShape(points)
        buffer = ClosedShape(buffer_points)


        mask = inpoly2(g, shape.points, shape.edges)[:,1]
        dRW = map(Int8, reshape(mask, size(x)))

        maskb = inpoly2(g, buffer.points, buffer.edges)[:,1]
        dTR = map(Int8, reshape(maskb, size(x)))
        dTR .-= dRW

        if isnan(w)
            w = shape.w/2
        end
        if isnan(l)
            l = shape.l/2
        end
        h = (buffer.l/2 - shape.l/2)

        dRS = @. Int8(dRW==0); #inside rate/velocity strengthening area



        if typeof(get_backend()) <: AbstractGPUBackend
            dRW = memcopy(dRW, gpu_id)
            dRS = memcopy(dRS, gpu_id)
            dTR = memcopy(dTR, gpu_id)

        end

        new{typeof(dRW)}(w, l, h, dRW, dRS, dTR)

    end

    function CustomPatch{M}(w, l, h, dRW::M, dRS::M, dTR::M) where M
        new{M}(w, l, h, dRW, dRS, dTR)
    end

end

"""
    EmptyNucleation <: AbstractNucleation


Create an empty nucleation object i.e. no nucleation patches in the domain.

### Fields

+ `xi::Float64` -- x center of the nucleation zone
+ `yi::Float64` -- y center of the nucleation zone
+ `wi::Float64` -- width of the nucleation zone
+ `li::Float64` -- length of the nucleation zone
+ `dNU::AbstractArray{Int8}` -- Mask indicating inside the nucleation zone
+ `dFD::AbstractArray{Int8}` -- Mask indicating everything outside the nucleation zone

"""
struct EmptyNucleation{M<:AbstractArray{Int8}} <: AbstractNucleation

    xi::Float64 # x center of the nucleation zone
    yi::Float64 # y center of the nucleation zone

    wi::Float64 # width of the nucleation zone
    li::Float64 # length of the nucleation zone

    dNU::M # Mask indicating inside the nucleation zone
    dFD::M # Mask indicationg everything outside the nucleation zone


    function EmptyNucleation(grid::AbstractGrid; gpu_id::Int=0)
        xi = NaN
        yi = NaN

        wi = NaN
        li = NaN

        x = grid.x

        dNU = zeros(Int8, size(x))
        dFD = @. Int8(dNU==0)

        if typeof(get_backend()) <: AbstractGPUBackend
            dNU = memcopy(dNU, gpu_id)
            dFD = memcopy(dFD, gpu_id)

        end

        new{typeof(dNU)}(xi, yi, wi, li, dNU, dFD)

    end

    function EmptyNucleation{M}(xi, yi, wi, li, dNU::M, dFD::M) where M
        new{M}(xi, yi, wi, li, dNU, dFD)
    end


end

"""
    RectangleNucleation <: AbstractNucleation

Create a rectangular nucleation object i.e. a rectangular (or square) nucleation patch in the domain.

### Fields


+ `xi::Float64` -- x center of the nucleation zone
+ `yi::Float64` -- y center of the nucleation zone
+ `wi::Float64` -- width of the nucleation zone
+ `li::Float64` -- length of the nucleation zone
+ `dNU::AbstractArray{Int8}` -- Mask indicating inside the nucleation zone
+ `dFD::AbstractArray{Int8}` -- Mask indicating everything outside the nucleation zone

### Notes

- When using GPUs, it is possible to decide where the masks reside using `gpu_id`


### Examples
- `RectangleNucleation(input_dict::Dict, grid::AbstractGrid; gpu_id::Int=0)` -- Create a nucleation patch using an input dict
"""
struct RectangleNucleation{M<:AbstractArray{Int8}} <: AbstractNucleation

    xi::Float64 # x center of the nucleation zone
    yi::Float64 # y center of the nucleation zone

    wi::Float64 # width of the nucleation zone
    li::Float64 # length of the nucleation zone

    dNU::M # Mask indicating inside the nucleation zone
    dFD::M # Mask indicationg everything outside the nucleation zone


    function RectangleNucleation(input_dict::Dict, grid::AbstractGrid; gpu_id::Int=0)
        xi = input_dict["xi"]
        yi = input_dict["yi"]

        wi = input_dict["wi"]
        li = input_dict["li"]

        x = grid.x
        y = grid.y

        x_rlim = xi+li/2
        x_llim = xi-li/2

        y_ulim = yi+wi/2
        y_llim = yi-wi/2


        dNU = @. Int8((x_llim <= x <= x_rlim)*(y_llim <= y <= y_ulim))

        dFD = @. Int8(dNU==0)

        if typeof(get_backend()) <: AbstractGPUBackend
            dNU = memcopy(dNU, gpu_id)
            dFD = memcopy(dFD, gpu_id)
        end

        new{typeof(dNU)}(xi, yi, wi, li, dNU, dFD)

    end

    function RectangleNucleation{M}(xi, yi, wi, li, dNU::M, dFD::M) where M
        new{M}(xi, yi, wi, li, dNU, dFD)
    end


end




struct FractalAsperity{M<:AbstractArray{Int8}} <:AbstractPatch

    w::Float64  # half width of the rate weakening zone
    l::Float64  # half length of the rate weakening zone
    h::Float64  # Buffer between RW and RS


    dRW::M # Mask indicating inside the rate weakening zone
    dRS::M # Mask indicating inside the rate strengthening zone
    dTR::M

    n::Integer
    H::Float64
    seed::Integer

    function FractalAsperity(input_dict::Dict, grid::AbstractGrid, ratio::Float64, H::Float64, seed::Integer; gpu_id::Int=0)

        w             = input_dict["Wf"] * ratio
        l             = input_dict["Lf"] * ratio

        @assert w == l "Width and length of patch are not the same!!"

        input_dict["w"] = w
        input_dict["l"] = l



        x = grid.x
        y = grid.y

        dRW_circle = @. Int8(sqrt(x^2+y^2) < w); #inside rate/velocity weakening area

        n = grid.domain_powerx
        dRW = fractalasperity(n, H, seed) .* dRW_circle
        dRS = @. Int8(dRW==0)
        dTR = zeros(Int8, grid.n_elementsx, grid.n_elementsy); #Transition zone between RS and RW

        if typeof(get_backend()) <: AbstractGPUBackend
            dRW = memcopy(dRW, gpu_id)
            dRS = memcopy(dRS, gpu_id)
            dTR = memcopy(dTR, gpu_id)

        end

        h = 0.0

        new{typeof(dRW)}(w, l, h, dRW, dRS, dTR, n, H, seed)

    end

    function FractalAsperity(grid::AbstractGrid, H::Float64; gpu_id::Int=0)

        seed = rand(Int16)
        n = grid.domain_powerx
        dRW = fractalasperity(n, H, seed)
        dRS = @. Int8(dRW==0)
        dTR = zeros(Int8, grid.n_elementsx, grid.n_elementsy); #Transition zone between RS and RW

        if typeof(get_backend()) <: AbstractGPUBackend
            dRW = memcopy(dRW, gpu_id)
            dRS = memcopy(dRS, gpu_id)
            dTR = memcopy(dTR, gpu_id)

        end

        h = 0.0

        new{typeof(dRW)}(w, l, h, dRW, dRS, dTR, n, H, seed)
    end


    function FractalAsperity{M}(w::Float64, l::Float64, h::Float64, dRW::M, dRS::M, dTR::M, n::Integer, H::Float64, seed::Integer) where M
        new{M}(w, l, h, dRW, dRS, dTR, n, H, seed)
    end



end

"""

    Domain <: AbstractDomain

Create the domain object.

### Attributes


- `grid::AbstractGrid` -- Grid object
- `fault::AbstractFault` -- Fault object
- `patch::AbstractPatch` -- Rate weakening patch object
- `nucleation::AbstractNucleation` -- Nucleation patch object

### Notes

-- If no nucleation object is given then it is assumed that there is no nucleation patch.


### Examples

- `Domain(grid, fault, patch)` -- Create a domain without a nucleation patch
- `Domain(grid, fault, patch, nucleation)` -- Create a domain with a nucleation patch
"""
struct Domain{G<:AbstractGrid, F<:AbstractFault, P<:AbstractPatch, N<:AbstractNucleation} <: AbstractDomain


    grid::G
    fault::F
    patch::P
    nucleation::N

    function Domain(grid::G, fault::F, patch::P) where {G, F, P}

        nucleation = EmptyNucleation(grid)

        new{typeof(grid), typeof(fault), typeof(patch), typeof(nucleation)}(grid, fault, patch, nucleation)
    end

    function Domain(grid::G, fault::F, patch::P, nucleation::N) where {G, F, P, N}

        new{typeof(grid), typeof(fault), typeof(patch), typeof(nucleation)}(grid, fault, patch, nucleation)
    end

    function Domain{G, F, P, N}(grid::G, fault::F, patch::P, nucleation::N) where {G, F, P, N}
        new{G, F, P, N}(grid, fault, patch, nucleation)
    end

end
