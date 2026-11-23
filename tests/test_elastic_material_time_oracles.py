"""Shear solutions and forces with static or evolving elastic coefficients."""

import sys

from test_simulation_oracles import (
    A, BODY_A, DT, ROTATION_90, SPLIT, STEPS, VOLUME, check_tet, check_timeline,
    hooke, isotropic, run_suite, scene, shear_fields,
)


FORCE = 24
ROTATING = ['cos(pi*t/2)', '-sin(pi*t/2)', 0, 'sin(pi*t/2)', 'cos(pi*t/2)', 0, 0, 0, 1]
YOUNG = '30000*(1+t)'
POISSON = '0.25+0.05*t'
ZERO = [(0, 0, 0)] * 4


def balance(case, step, inertia=False):
    prefix = f'{step}.body{BODY_A}.vertex3.'
    names = ('elastic_forces', 'body_forces', 'inertia_forces') if inertia else ('elastic_forces', 'body_forces')
    residual = sum(case.metrics[prefix + name]['actual'][0] for name in names)
    case.compare(f'{step}.apex_x_balance', (residual,), (0,), 5e-5)


def static_hooke(case, solver, frame, g):
    config = scene([A], [hooke(frame)], nodal=[(A, FORCE)])
    out = solver.solve(case.folder / 'run', [A], config)
    # A static solve evaluates the prescribed data at t=1. The rotating
    # frame then selects local G_yz=5000 Pa for the global XZ shear.
    check_tet(case, 'static', out / 'sim.vtu', A, shear_fields(FORCE / (VOLUME * g), g, (0, 0, 0, FORCE)))
    balance(case, 'static')


def variable_quasistatic(case, solver, property_name, expression, shear):
    material = dict(isotropic(A), **{property_name: expression})
    config = scene([A], [material], nodal=[(A, FORCE)])
    config['time'] = {'dt': 1, 'time_steps': 2, 'quasistatic': True}
    out = solver.solve(case.folder / 'run', [A], config)
    check_timeline(case, 'run', out, 1, 0, 2)
    for t in (1, 2):
        g = shear(t)
        expected = dict(shear_fields(FORCE / (VOLUME * g), g, (0, 0, 0, FORCE)), inertia_forces=ZERO)
        check_tet(case, f'step{t}', out / f'step_{t}.vtu', A, expected)
        balance(case, f'step{t}', inertia=True)


def dynamic_reference(t0, shear):
    states = []
    u = v = a = 0
    for i in range(STEPS + 1):
        g = shear(t0 + i * DT)
        f = 48 * i * DT
        if i:
            # One free x DOF with apex mass 2 kg and fixed neighbors.
            # M a + G(t) V u = f at each implicit Euler endpoint.
            next_u = (2 * (u + DT * v) + DT**2 * f) / (2 + DT**2 * VOLUME * g)
            next_v = (next_u - u) / DT
            a = (next_v - v) / DT
            u, v = next_u, next_v
        states.append(dict(shear_fields(u, g, (0, 0, 0, f)),
                           velocity=[(0, 0, 0)] * 3 + [(v, 0, 0)],
                           acceleration=[(0, 0, 0)] * 3 + [(a, 0, 0)],
                           inertia_forces=[(-a, 0, 0)] * 3 + [(-2 * a, 0, 0)]))
    return states


def dynamic_restart(case, solver, varying):
    t0 = 1
    config = scene([A], [dict(isotropic(A), E=YOUNG if varying else 30000)], nodal=[(A, '48*(t-1)')])
    config['time'] = {'t0': t0, 'dt': DT, 'time_steps': STEPS, 'integrator': 'ImplicitEuler'}
    config['output']['checkpoint'] = {'path': 'state_{:d}.hdf5'}
    full = solver.solve(case.folder / 'run', [A], config)
    resumed = solver.solve(case.folder / 'resume', checkpoint=full / f'state_{SPLIT}.hdf5')
    states = dynamic_reference(t0, lambda t: 12000 * (1 + t) if varying else 12000)
    for label, directory, first in (('continuous', full, 0), ('resumed', resumed, SPLIT)):
        check_timeline(case, label, directory, DT, first, STEPS, t0=t0)
        for i in range(first, STEPS + 1):
            step = f'{label}.step{i}'
            check_tet(case, step, directory / f'step_{i}.vtu', A, states[i])
            balance(case, step, inertia=True)
    for key, row in tuple(case.metrics.items()):
        if key.startswith('resumed.'):
            full_row = case.metrics[key.replace('resumed.', 'continuous.', 1)]
            case.compare(f'continuation.{key}', row['actual'], full_row['actual'], row['atol'])


if __name__ == '__main__':
    sys.exit(run_suite({
        'static_hooke_aligned': lambda c, s: static_hooke(c, s, None, 12000),
        'static_hooke_fixed_rotation': lambda c, s: static_hooke(c, s, ROTATION_90, 5000),
        'static_hooke_time_expression': lambda c, s: static_hooke(c, s, ROTATING, 5000),
        'quasistatic_isotropic_young': lambda c, s: variable_quasistatic(c, s, 'E', YOUNG, lambda t: 12000 * (1 + t)),
        'quasistatic_isotropic_poisson': lambda c, s: variable_quasistatic(c, s, 'nu', POISSON, lambda t: 15000 / (1.25 + 0.05 * t)),
        'dynamic_isotropic_constant_restart': lambda c, s: dynamic_restart(c, s, False),
        'dynamic_isotropic_variable_restart': lambda c, s: dynamic_restart(c, s, True),
    }, __doc__))
