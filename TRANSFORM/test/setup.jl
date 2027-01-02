using Test
using TRANSFORM, ModelingToolkit, OrdinaryDiffEqBDF, SciMLBase
using ModelingToolkit: t_nounits as t, D_nounits as D

# Runs the model. FBDF with 1e-6 or tighter: at 1e-3, usual in Dymola, it was 1 K off in a pipe with a wall.
function simulate(model, t_end; tol = 1.0e-8, changes = [], options...)
    sys = mtkcompile(model)
    sol = solve(ODEProblem(sys, changes, (0.0, t_end)), FBDF(); initializealg = newton_start(), reltol = tol, abstol = tol, options...)
    @test SciMLBase.successful_retcode(sol)
    return sys, sol
end
final(sol, x) = sol[x][end]
