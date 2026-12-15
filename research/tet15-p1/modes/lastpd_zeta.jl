# Lowest 20 eigenpairs of the last positive definite dumped tangent (punch B, a/4),
# with zeta = v'Kv / (mu * int |grad v|^2) in the H1 seminorm of the stability section.
ENV["TM_NOMAIN"] = "1"
include("/home/amota/Repos/Carina.jl/research/tet15-p1/prototype/tangent_modes.jl")
using Printf
dir = ARGS[1]; meshfile = ARGS[2]; MU = 1.0e9   # mu = E / (2 (1 + nu)) = 2.9999e9 / 2.9999 = 1e9 Pa
exo = ExodusDatabase(meshfile, "r")
X = Matrix{Float64}(read_coordinates(exo)); conn = Matrix{Int}(read_sets(exo, Block)[1].conn); close(exo)
a = 1.0e-3
K, free, U = read_dump(joinpath(dir, "last_pd.bin")); Ks = (K + K') / 2
dmax = maximum(abs, diag(Ks))
lam, V, it = nearest_modes(Ks, 0.0; k = 20, b = 40)
@printf("last_pd.bin: %d free DOFs; %d lowest modes (%d it). lam/dmax, zeta = v'Kv/(mu int|grad v|^2), r_v, div share top3/top10, grad share top3, location\n", size(K,1), length(lam), it)
for i in eachindex(lam)
    v = V[:, i]; vfull = zeros(3 * size(X, 2)); vfull[free] = v
    d2, g2 = element_measures(X, conn, vfull)
    p = sortperm(d2, rev = true); pg = sortperm(g2, rev = true)[1:3]
    amp = [norm(vfull[3m-2:3m]) for m in 1:size(X, 2)]; m = argmax(amp)
    zeta = dot(v, Ks * v) / (MU * sum(g2))
    @printf("%2d lam %+.3e zeta %.4f r_v %.3g div3 %.2f div10 %.2f grad3 %.2f  r = %.3f a z = %.3f a  elems %s\n",
            i, lam[i] / dmax, zeta, sum(d2) / sum(g2), sum(d2[p[1:3]]) / sum(d2), sum(d2[p[1:10]]) / sum(d2),
            sum(g2[pg]) / sum(g2), hypot(X[1, m], X[2, m]) / a, X[3, m] / a, string(p[1:3]))
end
