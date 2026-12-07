using JuBiC, JuMP

A  = [1, 2, 3]
d  = [1, 1, 1]        # opening costs
r  = [5, 1, 4]        # service costs
c1 = [1, 2, 3]        # preference costs of customer 1
c2 = [3, 2, 1]        # preference costs of customer 2

function build_facility_instance()
    solver = GurobiSolver()
    optimizer = () -> get_next_optimizer(solver)

    # master: the leader's variables, constraints and objective
    master_model = Model(optimizer)
    @variable(master_model, x[A], Bin)
    @constraint(master_model, sum(x[a] for a in A) >= 2)
    @objective(master_model, Min, sum(d[a] * x[a] for a in A))
    xdict = Dict(a => x[a] for a in A)
    master = Master(master_model, A, xdict, ["Customer1", "Customer2"])

    # one subsolver per customer
    function customer(name, c)
        follower_model = Model(optimizer)
        set_silent(follower_model)
        @variable(follower_model, y[A], Bin)
        @constraint(follower_model, sum(y[a] for a in A) == 1)
        follower_obj = @expression(follower_model, sum(c[a] * y[a] for a in A))
        @objective(follower_model, Min, follower_obj)
        leader_term = @expression(follower_model, sum(r[a] * y[a] for a in A))
        return SubSolverJuMP(name, follower_model, A, y, leader_term, follower_obj)
    end

    subs = [customer("Customer1", c1), customer("Customer2", c2)]
    return Instance(master, subs), solver
end

instance, solver = build_facility_instance()

gbc_out = JuBiC.repo_local_tempdir("docs", "expert_api"; prefix = "gbc")
gbc_param = GBCparam(
    solver,
    false,
    gbc_out,
    "lp",
    PARETO_OPTIMALITY_ONLY,
    60.0,
)
gbc_param.stats.data["enable_output_logs"] = false

gbc_stats = solve_instance!(instance, gbc_param)

println("GBC status: ", gbc_stats.data["Opt_status"])
println("GBC objective: ", gbc_stats.data["Opt"])

result = gbc_stats
