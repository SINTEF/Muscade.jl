# Interpolate displacements, accelerations and curvatures at any time and any location
# along a beam, from the result of a SweepX{2} (second-order in time) analysis.
#
# All field values are read back from the solver with getresult/getdof — nothing is
# re-derived from shape functions:
#   - Gauss-point positions/velocities/accelerations and curvatures via `@request gp(x, κgp)`
#     (the element field is cubic in the local coordinate ζ, so a cubic Lagrange
#      interpolation through the 4 Gauss points is exact; curvature is linear in ζ)
#   - nodal displacements via getdof(...; order=0,1,2), used verbatim at node locations
#   - time interpolation is linear, via Muscade.interpolator
#
# Usage (model defined as in LoadEstimationBeam.jl):
#   field          = beamfield(state, model, nodid, eleid)        # build once, after solve(SweepX{2}; ...)
#   u, a, κ        = field(s, t)                                   # displacement, acceleration, curvature
#   u, v, a, κ, κ̇, κ̈ = beamfield(state, model, nodid, eleid; full=true)(s, t)
#
#   s is the arc length along the as-meshed centroidal axis, 0 ≤ s ≤ L
#     (for a straight beam along x, s is simply the x-coordinate)
#   t is any time; values are linearly interpolated (and extrapolated) between load steps
#
# `eleid` may mix element types (e.g. EulerBeam3D and ElementCostAndConstraint wrapping
# EulerBeam3D, as in an inverse model with strain gauges); they are grouped internally.

using Muscade, StaticArrays, LinearAlgebra
using Muscade.Toolbox

"""
    field = beamfield(states, model, nodid, eleid; full=false)

Build an interpolator `field(s, t)` from the result `states` (a vector of `State`, as returned
by `solve(SweepX{2}; ...)`) of a beam meshed with `EulerBeam3D` elements. `nodid` are the node
IDs along the beam and `eleid` the element IDs returned by `addelement!(model, EulerBeam3D, ...)`
(wrapper elements such as `ElementCostAndConstraint` with `TargetElement=EulerBeam3D` are also
accepted; they are unwrapped internally).

`field(s, t)` returns `(u, a, κ)`:

- `u :: SVector{3}`  displacement of the centroidal axis, global coordinates
- `a :: SVector{3}`  acceleration of the centroidal axis (2nd time derivative of `u`), global coordinates
- `κ :: SVector{3}`  twist/curvatures, global coordinates, same convention as the element:
  `κ[i]` is the rate of rotation about local axis `i` mapped to global; `κ[3]>0` means the +2
  direction is inside the curve, `κ[2]>0` means the −3 direction is inside the curve.

With `full=true`, returns all time derivatives `(u, v, a, κ, κ̇, κ̈)`.

`states` must come from a second-order analysis (`SweepX{2}`, `DirectXUA{2,...}`, ...), so that
velocity (order 1) and acceleration (order 2) are available.
"""
function beamfield(states::Vector, model, nodid, eleid; full::Bool=false)
    isempty(states) && error("empty states vector")
    time = [s.time for s in states]

    # Gauss-point results from the elements themselves: elres[j][l,k].gp[igp].x[o] and .κgp[o],
    # o = 1,2,3 → value, 1st and 2nd time derivative; each an SVector{3} (x global, κgp local).
    # getresult requires homogeneous element types, so group eleid by ieletyp.
    req    = Muscade.@request gp(x, κgp)
    groups = Dict{Int,Vector{Int}}()
    for (j, e) in enumerate(eleid)
        push!(get!(groups, e.ieletyp, Int[]), j)
    end
    elres = Vector{Any}(undef, length(eleid))    # elres[j] : getresult matrix of j's type group
    jloc  = Vector{Int}(undef, length(eleid))    # local index of j within its group
    for (it, idx) in pairs(groups)
        M = getresult(states, req, eleid[idx])
        for (l, j) in enumerate(idx)
            elres[j] = M
            jloc[j]  = l
        end
    end

    # Nodal dof time series (exact at nodes), orders 0,1,2
    fields = (:t1, :t2, :t3, :r1, :r2, :r3)
    dofitp = [[interpolator(time, getdof(states; class=:X, field=f, nodID=nodid, order=o)) for o in 0:2] for f in fields]

    # Arc length of each node along the beam, following the order of nodid
    coord = [model.nod[n].coord for n in nodid]
    snod  = cumsum(vcat(0.0, [norm(coord[i+1] - coord[i]) for i in 1:length(coord)-1]))
    Ltot  = snod[end]

    # Element geometry, in the order of eleid (unwrap wrapper elements to reach the beam)
    geo = map(enumerate(eleid)) do (j, e)
        n1, n2 = model.ele[e.ieletyp][e.iele].nodID
        i1 = findfirst(==(n1), nodid)
        i2 = findfirst(==(n2), nodid)
        (i1 === nothing || i2 === nothing) && error("element nodes $n1, $n2 not found in nodid")
        o    = model.eleobj[e.ieletyp][e.iele]
        beam = o isa ElementCostAndConstraint ? o.eleobj : o
        ζgp  = beam.ζgp
        ngp  = length(ζgp)
        lagd = ntuple(igp -> prod(ζgp[igp] - ζgp[m] for m in 1:ngp if m != igp), ngp)
        (j=j, s1=min(snod[i1], snod[i2]), L=beam.L, rₘ=beam.rₘ, cₘ=beam.cₘ, tgₘ=beam.tgₘ, ζgp=ζgp, lagd=lagd, ngp=ngp)
    end
    geos  = geo[sortperm([g.s1 for g in geo])]   # sorted by arc length, to locate s
    s1vec = [g.s1 for g in geos]

    # Time interpolators for the Gauss-point data: gitp/kitp[j][o] : t ↦ SVector{3*ngp},
    # entries (igp-1)*3+c hold component c of Gauss point igp
    gitp = [[_gpinterp(time, elres[j], jloc[j], :x,   o, geo[j].ngp) for o in 1:3] for j in eachindex(eleid)]
    kitp = [[_gpinterp(time, elres[j], jloc[j], :κgp, o, geo[j].ngp) for o in 1:3] for j in eachindex(eleid)]

    function field(s, t)
        s  = clamp(s, 0.0, Ltot)
        g  = geos[clamp(searchsortedlast(s1vec, s), 1, length(geos))]
        ζ  = (s - g.s1) / g.L - 0.5                      # local coordinate ∈ [-1/2, 1/2]
        w  = ntuple(igp -> prod(ζ - g.ζgp[m] for m in 1:g.ngp if m != igp) / g.lagd[igp], g.ngp)

        pos = SVector{3}(sum(w[igp] * gitp[g.j][1](t)[(igp-1)*3+c] for igp in 1:g.ngp) for c in 1:3)
        vel = SVector{3}(sum(w[igp] * gitp[g.j][2](t)[(igp-1)*3+c] for igp in 1:g.ngp) for c in 1:3)
        acc = SVector{3}(sum(w[igp] * gitp[g.j][3](t)[(igp-1)*3+c] for igp in 1:g.ngp) for c in 1:3)
        κ   = ntuple(o -> g.rₘ * SVector{3}(sum(w[igp] * kitp[g.j][o](t)[(igp-1)*3+c] for igp in 1:g.ngp) for c in 1:3), 3)

        # at a node, use the exact nodal dofs from getdof
        i = findfirst(i -> abs(snod[i] - s) <= 1e-12 * Ltot, eachindex(snod))
        if i !== nothing
            pos = coord[i] + SVector(dofitp[1][1](t)[i], dofitp[2][1](t)[i], dofitp[3][1](t)[i])
            vel =           SVector(dofitp[1][2](t)[i], dofitp[2][2](t)[i], dofitp[3][2](t)[i])
            acc =           SVector(dofitp[1][3](t)[i], dofitp[2][3](t)[i], dofitp[3][3](t)[i])
        end

        u = pos - (g.cₘ + g.tgₘ * ζ)                    # displacement w.r.t. as-meshed position
        full ? (u, vel, acc, κ[1], κ[2], κ[3]) : (u, acc, κ[1])
    end

    return field
end

# Pack the ngp Gauss-point vectors (each an SVector{3}, with time derivatives in [o]) of all
# load steps into a 3*ngp × nsteps matrix and build a linear time interpolator over it.
function _gpinterp(time, elres, l::Int, name::Symbol, o::Int, ngp::Int)
    M = Matrix{Float64}(undef, 3 * ngp, length(time))
    for k in axes(elres, 2), igp in 1:ngp, c in 1:3
        M[(igp-1)*3+c, k] = getproperty(elres[l, k].gp[igp], name)[o][c]
    end
    return interpolator(time, M)
end
