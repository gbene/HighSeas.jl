using HighSeas
using CairoMakie

function RateLin(V, tau, theta, si, a, b, Dc, eta, fr, Vr)

        # alpha = (tau - eta * V) / (si * a);
        # beta  = (fr + b * log(Vr * theta / Dc)) / a;
        # BB    = eta / si / a;

        # dV = (Vr * (exp(alpha - beta) - exp(-alpha - beta)) - V)/(BB * Vr * (exp(alpha - beta) + exp(-alpha - beta)) + 1.);

        # return V+dV

        alpha = (tau - eta * V) / (si * a);
        beta  = (fr + b * log(Vr * theta / Dc)) / a;
        # BB    = eta / si / a;
        BB = eta/(si*a)

        C = 2Vr/exp(beta)
        g = V-C*sinh(alpha)
        dg=1+BB*C*cosh(alpha)

        # dV = (Vr * (exp(alpha - beta) - exp(-alpha - beta)) - V)/(BB * Vr * (exp(alpha - beta) + exp(-alpha - beta)) + 1.);

        return max(V-g/dg, 0.0)

end

function RateReg(V, tau, theta, si, a, b, Dc, eta, fr, Vr)

    # alpha = (tau - eta * V) / (si * a);
    # beta  = (fr + b * log(Vr * theta / Dc)) / a;
    # return Vr * (exp(alpha - beta) - exp(-alpha - beta));
    alpha = (tau - eta * V) / (si * a);
    beta  = (fr + b * log(Vr * theta / Dc)) / a;
    # return Vr * (exp(alpha - beta) - exp(-alpha - beta));
    return max(2Vr*sinh(alpha)/exp(beta), 0.0)

end

input_dict = readSheet("../GPU_CUDA/BP4input.txt")

# Define the domain

grid = PowerGrid(input_dict)
fault = RectangleFault(input_dict, grid)

patch = RectanglePatch(input_dict, grid)
nucleation = RectangleNucleation(input_dict, grid)

domain = Domain(grid, fault, patch, nucleation)

# Define the material

material = SimpleMaterial(input_dict)


# Define the experiment

experiment = BP4QDExp(input_dict, material, domain, 10, "BP4QD_out")

Vs = [10.0^(-x) for x in 20:-1:2]

reg_vals = RateReg.(Vs, experiment.state.tau[1], experiment.state.theta[1], experiment.si0[1], experiment.a[1], experiment.b[1], material.Dc, material.eta, material.fr, experiment.Vr)
lin_vals = RateLin.(Vs, experiment.state.tau[1], experiment.state.theta[1], experiment.si0[1], experiment.a[1], experiment.b[1], material.Dc, material.eta, material.fr, experiment.Vr)


fig = Figure()
ax = Axis(fig[1,1])

lines!(ax, log10.(Vs), reg_vals)
lines!(ax, log10.(Vs), lin_vals)

save("fig.png", fig)
