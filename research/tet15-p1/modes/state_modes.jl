# Lowest eigenpairs of the assembled TET15-P1 tangent at the converged states
# dumped by a Carina run (benchmark/tet15-p1/punch/run.jl --dump-states, or
# research/tet15-p1/modes/cube_flow.jl): Stage 1 of
# research/tet15-p1/plan-concentrated-modes.md.
#
# At every state file states/state_<k>.bin the tangent K of the free DOFs is
# reassembled as in prototype/punch_ellipticity.jl (algorithmic tangent of the
# step that ended at the output time) and its k lowest eigenpairs are computed
# by shift-invert subspace iteration (prototype/tangent_modes.jl).  For each
# mode v: the eigenvalue over the largest diagonal entry of K; zeta =
# v'Kv / (mu int |grad v|^2) in the reference configuration, the normalization
# of the stability section (zeta_infinity = 1/8 for uniaxial flow); r_v =
# int (div v)^2 / int |grad v|^2; the share of int (div v)^2 in the 3 and 10
# elements with the largest contributions; the share of int |grad v|^2 in 3
# elements; the node of largest amplitude; the three elements of largest
# int (div v)^2.  Lengths in the mesh units.
#
#   julia -t 32 --project=. research/tet15-p1/modes/state_modes.jl <run dir> <deck.yaml> [k=20] [states=all|k1,k2,...]
ENV["TM_NOMAIN"] = "1"
include(joinpath(@__DIR__, "..", "prototype", "tangent_modes.jl"))
using Carina, LinearAlgebra, SparseArrays, Printf, Random
const FEC = Carina.FEC

function read_state(f)
    open(f) do io
        arrays = map(1:3) do _
            nd = read(io, Int64); dims = Tuple(read(io, Int64) for _ in 1:nd)
            a = Vector{Float64}(undef, prod(dims)); read!(io, a); reshape(a, dims)
        end
        return arrays
    end
end

function main(dir, deckfile, k, which)
    dir = abspath(dir)
    deck = Carina.YAML.load_file(deckfile; dicttype = Dict{String, Any})
    deck["output mesh file"] = joinpath(dir, "states", "modes.e")
    sim = Base.invokelatest(Carina.create_simulation, deck, joinpath(dir, "states"))
    p = sim.params; asm = sim.integrator.asm
    free = collect(asm.dof.unknown_dofs)
    meshfile = deck["input mesh file"]
    exo = ExodusDatabase(meshfile, "r")
    X = Matrix{Float64}(read_coordinates(exo)); conn = Matrix{Int}(read_sets(exo, Block)[1].conn); close(exo)
    mat = first(values(deck["model"]["material"]))
    mat = mat isa AbstractDict && haskey(mat, "elastic modulus") ? mat :
          first(v for v in values(deck["model"]["material"]) if v isa AbstractDict && haskey(v, "elastic modulus"))
    E = mat["elastic modulus"]; nu = mat["Poisson's ratio"]; MU = E / (2 * (1 + nu))
    dtsec = deck["time integrator"]; outint = get(deck, "output interval", nothing)
    files = filter(f -> occursin(r"^state_\d+\.bin$", f), readdir(joinpath(dir, "states")))
    sort!(files; by = f -> parse(Int, match(r"\d+", f).match))
    which == "all" || (sel = parse.(Int, split(which, ",")); filter!(f -> parse(Int, match(r"\d+", f).match) in sel, files))
    @printf("# %s: %d free DOFs, mu = %.4e; %d lowest modes per state\n", basename(dir), length(free), MU, k)
    println("# state t | i lam/dmax zeta r_v div3 div10 grad3 | node of max amplitude (x y z) | elements of largest int(div v)^2")
    for f in files
        kk = parse(Int, match(r"\d+", f).match)
        field, sold, snew = read_state(joinpath(dir, "states", f))
        copyto!(p.field.data, field); copyto!(p.state_old.data, sold); copyto!(p.state_new.data, snew)
        t = outint === nothing ? NaN : outint * kk
        p.times.time_current = t
        FEC.update_bc_values!(p, asm)
        Uu = p.field.data[free]
        FEC.assemble_stiffness!(asm, FEC.stiffness, Uu, p)
        K = SparseMatrixCSC(FEC.stiffness(asm)); Ks = (K + K') / 2
        dmax = maximum(abs, diag(Ks))
        pd = issuccess(cholesky(Symmetric(Ks, :L); check = false))
        lam, V, it = nearest_modes(Ks, 0.0; k = k, b = 2k)
        @printf("state %d t %.3f chol %s (%d it)\n", kk, t, pd ? "yes" : "NO", it)
        for i in eachindex(lam)
            v = V[:, i]; vfull = zeros(3 * size(X, 2)); vfull[free] = v
            d2, g2 = element_measures(X, conn, vfull)
            pd2 = sortperm(d2, rev = true); pg = sortperm(g2, rev = true)[1:3]
            amp = [norm(vfull[3m-2:3m]) for m in 1:size(X, 2)]; m = argmax(amp)
            zeta = dot(v, Ks * v) / (MU * sum(g2))
            @printf("  %2d lam %+.3e zeta %.4f r_v %.3g div3 %.2f div10 %.2f grad3 %.2f | %.4f %.4f %.4f | %s\n",
                    i, lam[i] / dmax, zeta, sum(d2) / sum(g2), sum(d2[pd2[1:3]]) / sum(d2),
                    sum(d2[pd2[1:10]]) / sum(d2), sum(g2[pg]) / sum(g2), X[1, m], X[2, m], X[3, m], string(pd2[1:3]))
        end
        flush(stdout)
    end
end

main(ARGS[1], ARGS[2], length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 20, length(ARGS) >= 4 ? ARGS[4] : "all")
