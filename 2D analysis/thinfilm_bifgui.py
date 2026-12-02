from pyoomph import *
from pyoomph.expressions import *
from pyoomph.utils.bifurcation_gui import BifurcationGUI
from pyoomph.output.plotting import MatplotlibPlotter
from scipy.optimize import root_scalar
import numpy as np

# ------------------------------------------------------------------ user settings
ha = 1            # precursor height
A = 1             # strength of the wetting potential
BASE_N = 100      # N x N elements (C2). Lower it (e.g. 60) if the GUI is too slow
L = 100           # domain size
h_center = 8      # initial drop height (only the initial guess)

PRE_RELAX = False # True: relax the initial guess by time stepping before the first stationary solve
T_RELAX = 1e5


# ------------------------------------------------------------------ potentials (as in your script)
def dwetting_pot(h, ha):
    return (-ha**3 * h**(-6) + h**(-3))

def wetting_pot(h):
    return (ha**3 / 5 * h**(-5) - 1 / 2 * h**(-2))

def domega(H):
    return (-H**(-6) + H**(-3))

def omega(H):
    return (1 / 5 * H**(-5) - 1 / 2 * H**(-2))


def equilibrium_hout(ha, hmax, R):
    f = lambda x: domega(x) - 4 * hmax * ha**3 / R**2
    return root_scalar(f, bracket=[1, 2**(1 / 3)], method='brentq').root * ha


def initial_guess(hc):
    """Parabolic cap radius R and film height h_out, iterated to self-consistency (your loop)."""
    h_out = ha
    tanTheta = np.sqrt(-2 * omega(h_out / ha))
    R = 2 * hc * ha / tanTheta * (1 - ha / hc)**0.5
    for _ in range(100):
        h_out = equilibrium_hout(ha, hc, R)
        tanTheta = np.sqrt(-2 * omega(h_out / ha))
        R = 2 * hc * ha / tanTheta * (1 - ha / hc)**0.5
    return R, h_out


def initial_excess_volume(hc):
    """Excess volume  int (h - ha) dA  of the initial guess max(cap, h_out) -> starting value of V1."""
    R, h_out = initial_guess(hc)
    r0sq = R**2 * (1 - h_out / hc)                       # radius^2 where cap = h_out
    cap_part = 2 * np.pi * ((hc - h_out) * r0sq / 2 - hc * r0sq**2 / (4 * R**2))
    return (h_out - ha) * L**2 + cap_part


# ------------------------------------------------------------------ equations
class ThinFilmEquation(Equations):
    def __init__(self, mu=1):
        super().__init__()
        self.mu = mu

    def define_fields(self):
        self.define_scalar_field("h", "C2")
        self.define_scalar_field("p", "C2")

    def define_residuals(self):
        h, v = var_and_test("h")
        p, eta = var_and_test("p")
        Q = h**3 / (3 * self.mu)
        dW = A * dwetting_pot(h, ha)
        self.add_residual(weak(partial_t(h), v) + weak(Q * grad(p), grad(v)))
        self.add_residual(weak(p, eta) - weak(grad(h), grad(eta)) - weak(dW, eta))


# ------------------------------------------------------------------ problem
class ThinFilmProblem(Problem):
    def __init__(self):
        super().__init__()
        self.L = L
        self.base_N = BASE_N
        self.h_center = h_center
        #: "pin":    Ux, Uy are Lagrange multipliers fixing the centre of mass (needed for continuation)
        #: "frozen": Ux = Uy = 0, i.e. ordinary lab frame. The dofs still exist, so state dumps stay compatible.
        self.com_mode = "pin"
        #: adaptive time stepping (needed for run(..., temporal_error=...)); the run script switches it on
        self.temporal_error_estimator = PRE_RELAX
        # COM position (kept fixed, e.g. at the domain centre) and *excess* drop volume int(h-ha)dA
        self.xCOM = self.define_global_parameter(xCOM=0)
        self.yCOM = self.define_global_parameter(yCOM=0)
        self.V1 = self.define_global_parameter(V1=initial_excess_volume(h_center))

    def bulk_equations(self):
        """The thin-film equations; a time-simulation script can override this to add e.g. forcing."""
        return ThinFilmEquation()

    def define_problem(self):
        self.add_mesh(RectangularQuadMesh(N=[self.base_N] * 2, size=[self.L, self.L],
                                          lower_left=[-self.L / 2, -self.L / 2]))

        eqs = self.bulk_equations()
        eqs += TextFileOutput()

        # ---- initial guess
        R, h_out = initial_guess(self.h_center)
        r = var("coordinate")
        cap = self.h_center * (1 - dot(r, r) / R**2)
        eqs += InitialCondition(h=maximum(cap, h_out))

        # ---- periodic in x and y
        eqs += PeriodicBC("right", offset=[self.L, 0]) @ "left"
        eqs += PeriodicBC("top", offset=[0, self.L]) @ "bottom"

        # ---- volume constraint for stationary solves: int h dA = ha*L^2 + V1
        # (in time stepping the volume is conserved by the dynamics anyway)
        eqs += IntegralConstraint(h=ha * self.L**2 + self.V1, only_for_stationary_solve=True)

        # ---- translation velocities Ux, Uy of the co-moving frame (always defined, so that state files
        #      written during continuation can be loaded in a time simulation and vice versa)
        Ux, Uxtest = self.add_global_dof("Ux")
        Uy, Uytest = self.add_global_dof("Uy")
        x, y = var("coordinate_x"), var("coordinate_y")
        h = var("h")
        if self.com_mode == "pin":
            eqs += WeakContribution((x - self.xCOM) * h, Uxtest)      # int (x-xCOM) h dA = 0
            eqs += WeakContribution((y - self.yCOM) * h, Uytest)      # int (y-yCOM) h dA = 0
        else:
            eqs += WeakContribution(Ux, Uxtest)                       # Ux = 0
            eqs += WeakContribution(Uy, Uytest)                       # Uy = 0
        # co-moving frame correction: d_t h + U.grad(h) = ...
        eqs += WeakContribution(Ux * partial_x(h) + Uy * partial_y(h), testfunction("h"))

        # ---- observables to plot in the GUI
        eqs += IntegralObservables(_hsq=(var("h") - ha)**2,
                                   hnorm=lambda _hsq: square_root(_hsq))
        # free energy  F = int [ 1/2 |grad h|^2 + A (W(h)-W(ha)) ] dA
        eqs += IntegralObservables(energy=0.5 * dot(grad(var("h")), grad(var("h")))
                                   + A * (wetting_pot(var("h")) - wetting_pot(ha)))
        eqs += IntegralObservableOutput()

        eqs += TemporalErrorEstimator(h=10, p=1)
        eqs += SpatialErrorEstimator(h=10, p=1)

        self.add_equations(eqs @ "domain")


# ------------------------------------------------------------------ field plot shown in the GUI
class DropPlotter(MatplotlibPlotter):
    def define_plot(self):
        p = self.get_problem()
        half = p.L / 2
        # zoom in with e.g. 0.4*half if the drop is small compared to the domain
        self.set_view(-half, -half, half, half)
        cb_h = self.add_colorbar("h", cmap="viridis", position="bottom right")
        self.add_plot("domain/h", colorbar=cb_h)


# ------------------------------------------------------------------ GUI
if __name__ == "__main__":
    problem = ThinFilmProblem()
    problem.plotter = DropPlotter(problem)    # the GUI redraws this as you move along a branch

    # analytic Hessian is required for branch switching / bifurcation tracking
    problem.setup_for_stability_analysis(analytic_hessian=True)

    gui = BifurcationGUI(problem, "V1")
    gui.set_initial_observable("domain/hnorm")
    V0 = initial_excess_volume(h_center)
    gui.set_initial_view(0, 1.5 * V0, 0, 60)     # (Vmin, Vmax, ymin, ymax): adjust in the GUI

    # eigenproblem settings (shift-invert). Keep the shift slightly off 0 to avoid a singular matrix
    gui.neigen = 20
    gui.shift = 1e-3

    problem.max_refinement_level = 3
    if gui.must_init():
        if PRE_RELAX:
            problem.run(T_RELAX, startstep=0.1, maxstep=1e5, temporal_error=1)
        problem.solve()                  # stationary drop with V1 = V0

    gui.start(5)                         # initial arclength step in V1
