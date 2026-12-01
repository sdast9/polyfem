"""One-free-DOF follower-pressure tetrahedron, with a checkpoint repeat."""
import math
import sys

from test_simulation_oracles import (A, DT, SPLIT, STEPS, check_timeline, isotropic,
                                    read_fields, require, run_suite, scene, write_json)


def check(case, solver, dynamic=False, residual=True):
    params = scene([A], [isotropic(A)])
    params["boundary_conditions"]["pressure_boundary"] = [
        {"id": 10 * A.body_id + 3, "value": "-72*t"}
    ]
    params["time"] = {"dt": DT, "time_steps": STEPS, "quasistatic": not dynamic,
                      "integrator": "ImplicitEuler"}
    params["output"]["checkpoint"] = {"path": "state_{:d}.hdf5"}
    params["solver"]["nonlinear"] = {"grad_norm_tol": 1e-10, "first_grad_norm_tol": 1e-12}
    if residual:
        params["solver"]["nonlinear"]["line_search"] = {"method": "ResidualBacktracking"}
    continuous = solver.solve(case.folder / "run", [A], params)
    split = solver.solve(case.folder / "split", checkpoint=continuous / f"state_{SPLIT}.hdf5")

    # Consistent P1 tetra mass has M_aa=rho*V/10=2 kg. All other
    # DOFs are held fixed. Implicit Euler gives 2*a + 2000*u = 12*t.
    displacements, accelerations = [0.], [0.]
    velocity = 0.
    for n in range(1, STEPS + 1):
        previous = displacements[-1]
        predictor = previous + DT * velocity
        u = (12 * n * DT + 2 * predictor / DT**2) / (2000 + 2 / DT**2) if dynamic else 12 * n * DT / 2000
        displacements.append(u)
        accelerations.append((u - predictor) / DT**2 if dynamic else 0.)
        velocity = (u - previous) / DT

    for label, directory, first in (("full", continuous, 0), ("resume", split, SPLIT)):
        check_timeline(case, label, directory, DT, first, STEPS)
        for n in range(first, STEPS + 1):
            tag = f"{label}.step{n}"
            t = n * DT
            # x=0 loaded face gives current outward area vector (-1,0,u)/2.
            # The nodal load is p/3 times that vector. Apex x is free,
            # mu=12000 Pa, and mu*V=2000 N/m for the unit tetrahedron.
            u = displacements[n]
            fields = ("pressure_forces", "elastic_forces", "solution")
            if dynamic:
                fields += ("inertia_forces",)
            data = read_fields(directory / f"step_{n}.vtu", fields)
            total = [0., 0., 0.]
            for j, vertex in enumerate(A.points):
                indices = [i for i, point in enumerate(data["points"]) if math.dist(point, vertex) < 1e-9]
                require(len(indices) == 1, (tag, vertex, indices))
                row = indices[0]
                expected = (12*t, 0, -12*t*u) if j in (0, 2, 3) else (0, 0, 0)
                actual = data["pressure_forces"][row]
                case.compare(f"{tag}.vertex{j}.pressure", actual, expected, 2e-8)
                for i in range(3):
                    total[i] += actual[i]
                case.compare(f"{tag}.vertex{j}.solution", data["solution"][row],
                             (u if j == 3 else 0, 0, 0), 2e-8)
                if j == 3:
                    elastic = data["elastic_forces"][row][0]
                    case.compare(f"{tag}.apex.elastic_x", (elastic,), (-2000*u,), 5e-5)
                    inertia = data["inertia_forces"][row][0] if dynamic else 0.
                    if dynamic:
                        case.compare(f"{tag}.apex.inertia_x", (inertia,), (-2*accelerations[n],), 5e-5)
                    case.compare(f"{tag}.apex.balance_x", (actual[0] + elastic + inertia,), (0,), 5e-5)
            case.compare(f"{tag}.total_pressure", tuple(total), (36*t, 0, -36*t*u), 2e-8)
    logs = {}
    for name in ("run", "split"):
        logs[name] = [line for line in (case.folder / name / "solve.log").read_text().splitlines()
                      if "Pressure boundary load may be nonconservative" in line
                      or "Pressure boundary condition must be applied" in line]
    write_json(case.folder / "diagnostics.json", logs)


if __name__ == "__main__":
    sys.exit(run_suite({"quasistatic_open_pressure_restart": check,
                        "dynamic_open_pressure_restart": lambda case, solver: check(case, solver, dynamic=True)},
                       __doc__))
