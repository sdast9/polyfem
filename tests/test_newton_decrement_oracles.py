"""Check convergence and force balance under a prescribed rigid translation."""

from functools import partial
import sys

from test_simulation_oracles import A, check_tet, isotropic, read_json, require, run_suite, scene


def translate(case, solver, motion, tolerance, allow):
    # The base translates in x and the apex is free in x. Uniform translation
    # is stress-free. Leaving the apex at its initial zero displacement would
    # give a shear force of (1/6) * 12000 Pa * 0.001 m = 2 N on this unit tet.
    config = scene([A], [dict(isotropic(A), type="NeoHookean")])
    config["boundary_conditions"]["dirichlet_boundary"][0]["value"][0] = motion
    config["solver"]["nonlinear"] = {
        "solver": "Newton",
        "newton_decrement_tol": tolerance,
        "allow_non_grad_convergence": allow,
        "advanced": {"derivative_along_delta_x_tol": 1e-16},
    }
    output = solver.solve(case.folder / "translate", [A], config)
    manifest = read_json(output / "run-manifest.json")
    nonlinear = manifest["input"]["effective"]["solver"]["nonlinear"]
    require(nonlinear["newton_decrement_tol"] == tolerance
            and nonlinear["allow_non_grad_convergence"] == allow, nonlinear)
    termination = manifest["steps"][-1]["termination"]
    require(termination["outcome"] == "converged" and termination["iterations"] > 0, termination)
    check_tet(case, "translation", output / "sim.vtu", A, {
        "solution": [(motion, 0, 0)] * 4,
        "elastic_forces": [(0, 0, 0)] * 4,
    })


if __name__ == "__main__":
    cases = {
        f"decrement_{sign}_{mode}_{permission}": partial(translate, motion=motion, tolerance=tol, allow=allow)
        for sign, motion in (("positive", 1e-3), ("negative", -1e-3))
        for mode, tol in (("disabled", 0.0), ("enabled", 1e-12))
        for permission, allow in (("strict", False), ("permitted", True))
    }
    sys.exit(run_suite(cases, __doc__))
