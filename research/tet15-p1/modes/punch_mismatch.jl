# Stage 2 of research/tet15-p1/plan-concentrated-modes.md on Carina states: at
# every converged state dumped by run.jl --dump-states (or cube_flow.jl), the
# element-wise mismatch between the pointwise volume ratio J = det F at the
# quadrature points and exp(theta) with theta the projected (element-wise
# linear) volumetric strain.  A localized dilatational mode present in the
# converged field shows as a mismatch of order of the mode amplitude in a few
# elements.  Also the range of J - 1 for scale.
#
#   julia -t 32 --project=. research/tet15-p1/modes/punch_mismatch.jl <run dir> <deck.yaml> [states=all|k1,k2,...] [h]
# With h (element size) given, the mismatch is also binned by the distance of
# the element centroid from the punch edge circle r = a = 1e-3, z = H = 4e-3,
# in units of h, and the signed range of the pointwise J is printed.
using Carina, LinearAlgebra, Statistics, Printf
const FEC = Carina.FEC; const RFE = Carina.RFE
using Carina.FEC: ExodusDatabase, read_coordinates, read_sets, Block

function read_state(f)
    open(f) do io
        map(1:3) do _
            nd = read(io, Int64); dims = Tuple(read(io, Int64) for _ in 1:nd)
            a = Vector{Float64}(undef, prod(dims)); read!(io, a); reshape(a, dims)
        end
    end
end

function mismatch(p, asm)
    fspace = FEC.function_space(asm.dof); conns = fspace.elem_conns
    physics = first(values(p.physics)); ref_fe = first(values(fspace.ref_fes))
    PD = Val(Carina.projection_degree(physics))
    ne = FEC.num_elements(conns, 1); coff = FEC.block_offset(conns, 1); nq = RFE.num_cell_quadrature_points(ref_fe)
    mis = zeros(ne); jm1 = zeros(ne); cen = zeros(3, ne); jmin = fill(Inf, ne); jmax = fill(-Inf, ne)
    Threads.@threads for e in 1:ne
        conn = FEC.connectivity(ref_fe, conns.data, e, coff)
        x_el = FEC._element_level_fields_flat(p.coords, ref_fe, conn)
        u_el = FEC._element_level_fields_flat(p.field, ref_fe, conn)
        θ̄, _, _ = Carina._project(physics, ref_fe, x_el, u_el)
        xs = reshape(collect(x_el), 3, :); cen[:, e] .= vec(mean(xs[:, 1:4]; dims = 2))
        for q in 1:nq
            interps = FEC._cell_interpolants(ref_fe, q)
            cell = FEC.map_interpolants(interps, x_el)
            ∇u = Carina._gradient_at(physics, cell, u_el)
            J = det(I + ∇u)
            θ = dot(Carina._projection_basis(PD, interps.ξ), θ̄)
            mis[e] = max(mis[e], abs(J - exp(θ)))
            jm1[e] = max(jm1[e], abs(J - 1)); jmin[e] = min(jmin[e], J); jmax[e] = max(jmax[e], J)
        end
    end
    return mis, jm1, cen, jmin, jmax
end

function main(dir, deckfile, which, h)
    dir = abspath(dir)
    deck = Carina.YAML.load_file(deckfile; dicttype = Dict{String, Any})
    deck["output mesh file"] = joinpath(dir, "states", "mismatch.e")
    sim = Base.invokelatest(Carina.create_simulation, deck, joinpath(dir, "states"))
    p = sim.params; asm = sim.integrator.asm
    outint = get(deck, "output interval", nothing)
    files = filter(f -> occursin(r"^state_\d+\.bin$", f), readdir(joinpath(dir, "states")))
    sort!(files; by = f -> parse(Int, match(r"\d+", f).match))
    which == "all" || (sel = parse.(Int, split(which, ",")); filter!(f -> parse(Int, match(r"\d+", f).match) in sel, files))
    @printf("# %s: %d elements\n", basename(dir), FEC.num_elements(FEC.function_space(asm.dof).elem_conns, 1))
    println("# state t | max|J-exp(theta)| (element; centroid x y z) | mean | n > 1e-3 | n > 1e-2 | max|J-1| | share of the worst 10 elements in sum of mismatch")
    for f in files
        kk = parse(Int, match(r"\d+", f).match)
        field, sold, snew = read_state(joinpath(dir, "states", f))
        copyto!(p.field.data, field); copyto!(p.state_old.data, sold); copyto!(p.state_new.data, snew)
        t = outint === nothing ? NaN : outint * kk
        mis, jm1, cen, jmin, jmax = Base.invokelatest(mismatch, p, asm)
        m = argmax(mis); ord = sortperm(mis; rev = true)
        @printf("%2d %.3f | %.3e (%d; %.4f %.4f %.4f) | %.3e | %d | %d | %.3e | %.2f\n", kk, t, mis[m], m, cen[1, m], cen[2, m], cen[3, m],
                mean(mis), count(>(1e-3), mis), count(>(1e-2), mis), maximum(jm1), sum(mis[ord[1:10]]) / sum(mis))
        if h !== nothing
            a = 1e-3; H = 4e-3
            r = sqrt.(cen[1, :] .^ 2 .+ cen[2, :] .^ 2); d = sqrt.((r .- a) .^ 2 .+ (cen[3, :] .- H) .^ 2) ./ h
            @printf("   pointwise J range %.3f to %.3f (elements %d, %d)\n", minimum(jmin), maximum(jmax), argmin(jmin), argmax(jmax))
            for (lo, hi) in ((0, 1), (1, 2), (2, 4), (4, 8), (8, Inf))
                sel = findall(x -> lo <= x < hi, d)
                isempty(sel) && continue
                @printf("   d/h in [%g, %g): %5d elements, max mismatch %.3e, mean %.3e, n > 1e-2: %d\n", lo, hi, length(sel), maximum(mis[sel]), mean(mis[sel]), count(>(1e-2), mis[sel]))
            end
        end
        flush(stdout)
    end
end
main(ARGS[1], ARGS[2], length(ARGS) >= 3 ? ARGS[3] : "all", length(ARGS) >= 4 ? parse(Float64, ARGS[4]) : nothing)
