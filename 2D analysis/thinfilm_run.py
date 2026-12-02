"""Time simulation starting from a stationary state picked in the bifurcation GUI,
with a modified thin-film equation (sinusoidal wettability forcing switched on by a time ramp).

In the GUI: click a point on the diagram, press 1..9 to tag it, then use
File > "Output the tagged points". Each tagged point is copied to  output/tagNN/state.dump
(NN = the tag number); adjust STATE below if your folder is named differently.
"""
import numpy as np
from pyoomph import *                  # Equations, ...
from pyoomph.expressions import *      # var, var_and_test, weak, grad, partial_t, sin, pi, ...
from thinfilm_bifgui import ThinFilmProblem, ha, A, dwetting_pot

try:
    cont_step
except NameError:
    cont_step = '01'

STATE = f"thinfilm_bifgui/_bifurcation_gui_data/output/tag{cont_step}/state.dump"      # state written by the GUI
OUTDIR = f"run_from_tag{cont_step}"              # separate output directory, so the GUI diagram is untouched
PERTURB = False                          # e.g. 1e-3: random perturbation of the dofs to kick an unstable state

# ---- forcing parameters
c = 0.1                               # forcing amplitude
eps = 0.01                             # wavenumber factor; eps*L must be an integer (periodic domain!)
T_RELAX = 1e5                            # time at which the forcing is switched on. The GUI state is already
                                       # relaxed, so 0 is usually enough (your 1e5 was for a relaxation run)
RAMP_TIME = 0.1                         # width of the tanh ramp
T_END = T_RELAX + 10                       # end time of the simulation (after the forcing is fully on)

def theta(x, x0, sigma=0.1):
    return 0.5 * (1 + np.tanh((x - x0) / sigma))


class ThinFilmEquation(Equations):     # same fields as in the GUI script, only the residuals differ
    def __init__(self, mu=1):
        super().__init__()
        self.mu = mu

    def define_fields(self):
        self.define_scalar_field("h", "C2")
        self.define_scalar_field("p", "C2")

    def define_residuals(self):
        h, v = var_and_test("h")
        p, eta = var_and_test("p")
        x = var("coordinate_x")
        t = var("time")
        ramp = theta(t, T_RELAX+1, RAMP_TIME)

        Q = h**3 / (3 * self.mu)                                        # mobility
        dW = A * dwetting_pot(h, ha) + c * ramp * sin(2 * pi * eps * x)

        self.add_residual(weak(partial_t(h), v) + weak(Q * grad(p), grad(v)))
        self.add_residual(weak(p, eta) - weak(grad(h), grad(eta)) - weak(dW, eta))


class ForcedThinFilmProblem(ThinFilmProblem):
    def bulk_equations(self):
        eqs = ThinFilmEquation()       # the forced version defined above
        # Measured drop position (NOT the parameters xCOM, yCOM, which are just constants of the
        # continuation constraint and print as 0 in the log). Circular mean of the excess height, so it
        # stays correct if the drop crosses the periodic boundary. Written to domain_IntObsv.txt.
        L_ = self.L
        X, Y = 2 * pi * var("coordinate_x") / L_, 2 * pi * var("coordinate_y") / L_
        dh = var("h") - ha
        eqs += IntegralObservables(_sx=dh * sin(X), _cx=dh * cos(X), _sy=dh * sin(Y), _cy=dh * cos(Y),
                                   xdrop=lambda _sx, _cx: atan2(_sx, _cx) * L_ / (2 * pi),
                                   ydrop=lambda _sy, _cy: atan2(_sy, _cy) * L_ / (2 * pi))
        return eqs


def main(state=STATE, outdir=OUTDIR, perturb=PERTURB):
    problem = ForcedThinFilmProblem()
    problem.temporal_error_estimator = True
    # The forcing is fixed in the lab frame, so the co-moving frame of the continuation must not be used:
    # Ux = Uy = 0. The dofs Ux, Uy are kept, since a state file only loads into a problem with the
    # same structure (same meshes, same global dofs). The equations themselves may differ freely.
    problem.com_mode = "frozen"
    problem.set_output_directory(outdir)
    problem.initialise()
    problem.load_state(state, ignore_continuation_data=True)

    if perturb:
        # Optional kick for unstable states. All dofs get a small random perturbation; the first
        # implicit time step restores consistency of the algebraic ones (p, constraints).
        dofs, _ = problem.get_current_dofs()
        rng = np.random.default_rng(1)
        problem.set_current_dofs(dofs + perturb * rng.standard_normal(len(dofs)))

    # Relax
    problem.max_refinement_level = 3
    problem.run(T_RELAX, startstep=0.1, outstep=1e4, maxstep=1e4,
                temporal_error=1)
    problem.max_refinement_level = 5
    problem.run(T_END, startstep=0.01, outstep=True, maxstep=0.1,
                temporal_error=1e-1)
    return problem


if __name__ == "__main__":
    main()
