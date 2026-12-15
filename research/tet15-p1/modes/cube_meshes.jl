# TETRA15 Exodus meshes of the unit cube for the concentrated-mode study
# (research/tet15-p1/plan-concentrated-modes.md, Stage 3):
#   perturbed Freudenthal meshes of jitter.jl (interior vertices moved by up to
#   delta h per component, MersenneTwister(seed)), and the Cubit tetmesh cubes of
#   cubit_cube.jl (cubit-cube/cube<n>.g).  Six face node sets x-, x+, y-, y+,
#   z-, z+ and one block "cube".  TETRA4 is written, then promoted with
#   Carina.tetra15_mesh.
#
#   julia --project=. research/tet15-p1/modes/cube_meshes.jl <outdir> jitter:<N>:<seed>:<delta> cubit:<n> ...
using Carina, Exodus, Random, LinearAlgebra
const PROTO = joinpath(@__DIR__, "..", "prototype")
include(joinpath(PROTO, "common.jl"))

function jittered_tet4(N, delta, seed)
    coords, conn = tet4_mesh(N)
    rng = MersenneTwister(seed); X = copy(coords); h = 1 / N
    for i in axes(coords, 2)
        x = coords[:, i]
        any(t -> t < 1e-12 || t > 1 - 1e-12, x) && continue
        X[:, i] = x .+ delta * h .* (2 .* rand(rng, 3) .- 1)
    end
    return X, conn
end

function cubit_tet4(n)
    exo = ExodusDatabase(joinpath(PROTO, "cubit-cube", "cube$n.g"), "r")
    X = Matrix{Float64}(read_coordinates(exo)); conn = Matrix{Int}(read_sets(exo, Block)[1].conn)
    close(exo)
    return X, conn
end

function write_tet4(out, X, conn)
    nn = size(X, 2)
    sets = [("x-", 1, 0.0), ("x+", 1, 1.0), ("y-", 2, 0.0), ("y+", 2, 1.0), ("z-", 3, 0.0), ("z+", 3, 1.0)]
    nodes = [findall(i -> abs(X[c, i] - v) < 1e-9, 1:nn) for (_, c, v) in sets]
    minq = minimum(axes(conn, 2)) do e
        P = X[:, conn[:, e]]; V = abs(det(P[:, 2:4] .- P[:, 1])) / 6
        l2 = sum(sum(abs2, P[:, a] - P[:, b]) for a in 1:4 for b in a+1:4)
        12 * (3V)^(2 / 3) / l2
    end
    isfile(out) && rm(out)
    init = Initialization{Int32}(3, nn, size(conn, 2), 1, length(sets), 0)
    o = ExodusDatabase{Int32, Int32, Int32, Float64}(out, "w", init)
    try
        write_coordinates(o, X)
        write_names(o, Block, ["cube"])
        write_block(o, 1, "TETRA4", Int32.(conn))
        for (i, ns) in enumerate(nodes)
            write_set(o, NodeSet(Int32(i), Int32.(ns)))
        end
        write_names(o, NodeSet, first.(sets))
    finally
        close(o)
    end
    return nn, size(conn, 2), length.(nodes), minq
end

outdir = ARGS[1]; mkpath(outdir)
for spec in ARGS[2:end]
    parts = split(spec, ":")
    if parts[1] == "jitter"
        N, seed, delta = parse(Int, parts[2]), parse(Int, parts[3]), parse(Float64, parts[4])
        X, conn = jittered_tet4(N, delta, seed); name = "jitter-N$(N)-s$(seed)-d$(delta)"
    elseif parts[1] == "cubit"
        X, conn = cubit_tet4(parse(Int, parts[2])); name = "cubit-$(parts[2])"
    elseif parts[1] == "freudenthal"
        X, conn = tet4_mesh(parse(Int, parts[2])); name = "freudenthal-N$(parts[2])"
    else
        error("unknown spec $spec")
    end
    t4 = joinpath(outdir, name * "-tet4.g"); t15 = joinpath(outdir, name * "-tet15.g")
    nn, ne, ns, minq = write_tet4(t4, X, conn)
    isfile(t15) && rm(t15)
    n15 = Carina.tetra15_mesh(t4, t15)
    println("$name: $ne elements, $nn vertices, TETRA15 nodes $n15, face set sizes $ns, min shape quality $(round(minq, digits = 3))")
end
