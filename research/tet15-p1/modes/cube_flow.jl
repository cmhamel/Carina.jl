# Stage 3 of research/tet15-p1/plan-concentrated-modes.md: uniaxial compression
# of the unit cube into perfectly plastic J2 flow with TET15-P1, on the meshes
# of cube_meshes.jl.  Symmetry planes x = 0, y = 0, z = 0 (normal displacement
# zero), z = 1 pressed down by U t, lateral faces x = 1 and y = 1 free.  The
# exact solution is homogeneous: u = (-ex x, -ey y, -U t z) with the lateral
# strains fixed by the plastic flow, so every deviation from a homogeneous
# field is a discretization effect.  The driver advances the quasi-static run
# stop by stop as benchmark/tet15-p1/punch/run.jl does, writes the converged
# state at every stop (states/state_<k>.bin, for state_modes.jl), and after
# every stop reports the reaction on z = 1, the deviation of the displacement
# from the best homogeneous field (max over nodes, over the prescribed
# displacement U t), and the element-wise mismatch between the pointwise volume
# change J and the projected volumetric strain exp(theta) at the quadrature
# points (max over elements of max_q |J - exp(theta)|).
#
# Seeding: with --seed-mode <file> <amp> <stop>, the vector in <file> (Float64,
# 3 x nnodes, the full-DOF layout of tangent_modes.jl) scaled so that its
# largest nodal amplitude is <amp> times the mesh size h is added to the
# displacement field before the first solve of stop <stop>.  With
# --seed-random <amp> <stop> a uniformly random perturbation of the free DOFs
# with that amplitude is added instead.  The report then shows whether the
# converged state retains the perturbation.
#
#   julia -t 16 --project=. research/tet15-p1/modes/cube_flow.jl <mesh.g> <run dir>
#        [--U 0.2] [--stops 20] [--kappa-mu 1.0e4] [--seed-mode f amp stop | --seed-random amp stop]
using Carina, Exodus, LinearAlgebra, Printf, Random, Statistics
const FEC = Carina.FEC; const RFE = Carina.RFE; const CM = Carina.CM

function parse_opts(args)
    o = Dict{String, Any}("U" => 0.2, "stops" => 20, "kappa-mu" => 1.0e4, "seed" => nothing)
    mesh, dir = args[1], args[2]; i = 3
    while i <= length(args)
        a = args[i]
        if a == "--U"; o["U"] = parse(Float64, args[i+1]); i += 2
        elseif a == "--stops"; o["stops"] = parse(Int, args[i+1]); i += 2
        elseif a == "--kappa-mu"; o["kappa-mu"] = parse(Float64, args[i+1]); i += 2
        elseif a == "--seed-mode"; o["seed"] = (:mode, args[i+1], parse(Float64, args[i+2]), parse(Int, args[i+3])); i += 4
        elseif a == "--seed-random"; o["seed"] = (:random, "", parse(Float64, args[i+1]), parse(Int, args[i+2])); i += 3
        else error("unknown option $a") end
    end
    return mesh, dir, o
end

# mu = 1e9 Pa and yield 1e6 Pa as in the punch problem; nu from kappa/mu.
function deck(mesh, out, U, stops, kappa_mu)
    mu = 1.0e9; nu = (3kappa_mu - 2) / (2 * (3kappa_mu + 1)); E = 2mu * (1 + nu)
    dt = 1.0 / stops
    return """
type: single
device: cpu
input mesh file: $mesh
output mesh file: $out
output interval: $(repr(dt))
output:
  stress: true
  internal variables: true
  recovery: lumped
model:
  type: solid mechanics
  volumetric projection: linear
  material:
    blocks:
      cube: j2 plasticity
    j2 plasticity:
      elastic modulus: $(repr(E))
      Poisson's ratio: $(repr(nu))
      density: 8930.0
      yield stress: 1.0e6
      hardening modulus: 0.0
time integrator:
  type: quasi static
  initial time: 0.0
  final time: 1.0
  time step: $(repr(dt / 8))
  minimum time step: $(repr(dt / 1024))
  maximum time step: $(repr(dt))
  decrease factor: 0.5
  increase factor: 2.0
  predictor: tangent
boundary conditions:
  dirichlet:
    - node set: x-
      component: x
      function: "0.0"
    - node set: y-
      component: y
      function: "0.0"
    - node set: z-
      component: z
      function: "0.0"
    - node set: z+
      component: z
      function: "$(repr(-U)) * t"
solver:
  type: newton
  termination:
    fail when any:
      - maximum iterations: 30
    converge when any:
      - absolute residual: 1.0e-6
      - relative residual: 1.0e-8
  linear solver:
    type: direct
"""
end

function node_set(file, name)
    exo = ExodusDatabase(file, "r")
    i = findfirst(==(name), read_names(exo, NodeSet))
    nodes = Int.(read_sets(exo, NodeSet)[i].nodes); close(exo)
    return nodes
end

function subcycle!(sim, target, growth, step_start)
    (; params, integrator) = sim; ig = integrator
    steps = cuts = 0
    while true
        t = FEC.current_time(params.times)
        dt = Carina._adjusted_step(t, ig.time_step, target)
        params.times.Δt = dt
        ig.increase_factor = 1.0; ts0 = ig.time_step
        step_start[] = Array(params.state_old.data)
        Carina._advance_one_step!(sim); steps += 1
        if ig.time_step < ts0 * (1 - 1.0e-12); cuts += 1; growth[] = 1.5; end
        ig.time_step = min(ig.time_step * growth[], ig.max_time_step)
        isapprox(FEC.current_time(params.times), target; rtol = 1e-6, atol = 1e-12) && break
    end
    return steps, cuts
end

function dump_state(params, dir, k, step_start)
    mkpath(joinpath(dir, "states"))
    open(joinpath(dir, "states", "state_$k.bin"), "w") do io
        for a in (Array(params.field.data), step_start[], Array(params.state_new.data))
            write(io, Int64(ndims(a)), Int64.(collect(size(a))), Float64.(vec(a)))
        end
    end
end

function internal_force(sim)
    ig, p = sim.integrator, sim.params
    FEC.assemble_vector!(ig.asm, FEC.residual, ig.U, p)
    return reshape(Array(ig.asm.residual_storage.data), 3, :)
end

# Best homogeneous field u = A x (A diagonal, least squares over all nodes) and
# the largest nodal deviation from it.
function inhomogeneity(X, Ufield)
    A = [dot(X[c, :], Ufield[c, :]) / dot(X[c, :], X[c, :]) for c in 1:3]
    dev = maximum(norm(Ufield[:, n] .- A .* X[:, n]) for n in axes(X, 2))
    return A, dev
end

# max over elements of max over quadrature points of |J - exp(theta)|, with
# theta the projected volumetric strain (log J form), and its element.
function volume_mismatch(sim)
    p = sim.params; asm = sim.integrator.asm
    fspace = FEC.function_space(asm.dof); conns = fspace.elem_conns
    physics = first(values(p.physics)); ref_fe = first(values(fspace.ref_fes))
    PD = Val(Carina.projection_degree(physics))
    ne = FEC.num_elements(conns, 1); coff = FEC.block_offset(conns, 1); nq = RFE.num_cell_quadrature_points(ref_fe)
    mis = zeros(ne)
    Threads.@threads for e in 1:ne
        conn = FEC.connectivity(ref_fe, conns.data, e, coff)
        x_el = FEC._element_level_fields_flat(p.coords, ref_fe, conn)
        u_el = FEC._element_level_fields_flat(p.field, ref_fe, conn)
        θ̄, _, _ = Carina._project(physics, ref_fe, x_el, u_el)
        for q in 1:nq
            interps = FEC._cell_interpolants(ref_fe, q)
            cell = FEC.map_interpolants(interps, x_el)
            ∇u = Carina._gradient_at(physics, cell, u_el)
            J = det(I + ∇u)
            θ = dot(Carina._projection_basis(PD, interps.ξ), θ̄)
            mis[e] = max(mis[e], abs(J - exp(θ)))
        end
    end
    m = argmax(mis)
    return mis[m], m, mean(mis)
end

function main(args)
    mesh, dir, o = parse_opts(args)
    mesh = abspath(mesh); dir = abspath(dir); mkpath(dir)
    deckfile = joinpath(dir, "cube.yaml")
    open(io -> write(io, deck(mesh, joinpath(dir, "cube.e"), o["U"], o["stops"], o["kappa-mu"])), deckfile, "w")
    Carina.open_log_file(deckfile)
    sim = Base.invokelatest(Carina.create_simulation, Carina.YAML.load_file(deckfile; dicttype = Dict{String, Any}), dir)
    (; params, controller) = sim
    exo = ExodusDatabase(mesh, "r"); X = Matrix{Float64}(read_coordinates(exo)); close(exo)
    top = node_set(mesh, "z+")
    nn = size(X, 2); h = 1 / cbrt(FEC.num_elements(FEC.function_space(sim.integrator.asm.dof).elem_conns, 1) / 6)
    growth = Ref(2.0); step_start = Ref(Array(params.state_old.data))
    n_steps = controller.num_stops - 1
    println("# $(basename(mesh)): $nn nodes, h ≈ $(round(h, sigdigits = 3)), U = $(o["U"]), kappa/mu = $(o["kappa-mu"]), seed = $(o["seed"])")
    println("# stop t | steps cuts | force_z | A_x A_y A_z (best homogeneous) | max nodal deviation / (U t) | max |J - exp(theta)| (element) | mean")
    for k in 1:n_steps
        Base.invokelatest(Carina._advance_controller!, controller)
        params.times.time_current = controller.prev_time
        s = o["seed"]
        if s !== nothing && s[4] == k
            kind, file, amp, _ = s
            if kind == :mode
                v = reshape(reinterpret(Float64, read(file)), 3, nn)
            else
                v = 2 .* rand(MersenneTwister(1), 3, nn) .- 1
            end
            # The solver starts every step from the free-DOF vector ig.U and
            # rewrites the field from it, so the perturbation goes into ig.U.
            ig = sim.integrator; free = collect(ig.asm.dof.unknown_dofs)
            vf = zeros(3, nn); vf[free] .= vec(v)[free]
            vf .*= amp * h / maximum(norm(vf[:, n]) for n in 1:nn)
            ig.U .+= vec(vf)[free]
            FEC._update_for_assembly!(params, ig.asm.dof, ig.U)
            println("# seeded $(kind) perturbation, amplitude $(amp) h, at stop $k")
        end
        steps, cuts = Base.invokelatest(subcycle!, sim, controller.time, growth, step_start)
        Base.invokelatest(Carina.write_output!, sim, k + 1)
        dump_state(params, dir, k, step_start)
        F = Base.invokelatest(internal_force, sim)
        fz = sum(F[3, n] for n in top)
        A, dev = inhomogeneity(X, reshape(Array(params.field.data), 3, :))
        mism, me, mmean = Base.invokelatest(volume_mismatch, sim)
        @printf("%2d %.3f | %3d %2d | %+.6e | %+.5f %+.5f %+.5f | %.3e | %.3e (%d) | %.3e\n",
                k, controller.time, steps, cuts, fz, A[1], A[2], A[3], dev / (o["U"] * controller.time), mism, me, mmean)
        flush(stdout)
    end
end

main(ARGS)
