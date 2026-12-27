# Verifying the maximum spatial gradient

The scene comparisons cover six error norms. In the source before
`61af3d6f22`, the running maximum for `err_linf_grad` accidentally used
the maximum **field value error** and the gradient error of the current
element. On exit only the final element competed with the field maximum.
The corrected operator considers gradients on every element. Old records
can still match the earlier formula exactly while rejecting the correct
answer.

## Scope

The audit covered 80 distinct inputs at 1,806,273 quadrature points.
This includes the eight Triangle inputs. Repeated comparisons of a scene
read from HDF5 count once here. We preserved the meshes, loads, methods,
number of steps, all five other reference norms, error floor and scene
margins. No solver setting changes during authentication.

* The fork's fixture repository stores 55 corrected gradient scalars.
* The pref and polyspline datasets remain at their original upstream
  commits. The [25 corrections](../tests/audited_gradients.json) apply
  only to those two registered lists. Each requires the exact old value
  and an exact path match. A full list must consume every entry once.
  The harness never writes the overlay to an upstream file. Custom
  manifests still use their own values.
* In five cases the gradients were tiny on the first step. Every observed
  and independently estimated value was below 5% of the absolute limit
  from the existing denominator floor. The references are zero for
  `golf-ball-P2.json` and `higher-order/ball-bounce/P1.json` through
  `P4.json`.

## How the numbers were checked

Keep the solved degrees of freedom, end time, constraints and quadrature
rule. Rebuild the value of the field from the shape **values** and weighted
global coefficients at each sample. Subtract the exact solution where
available. Separately interpolate physical coordinates using the geometry
basis. On unmapped elements use physical coordinates directly.

In each reference direction apply the fourth-order centered difference
`[f(-2h) - 8 f(-h) + 8 f(h) - f(2h)] / (12h)` at radii `h = 1/1024`
and `h/2`. On unmapped elements scale the radii by the largest quadrature
span. With derivatives in rows, form `D = (16 D_fine - D_coarse) / 15`
for the combined coordinates and field. Solve `D_x G = D_field` locally.
Use the maximum Frobenius norm of G across all samples. Reconstruct the
other five norms, the old rule and the orientation signs as controls.
This check shares the discrete solution and value basis. It isolates
differentiation, mapping and reduction errors. The accuracy of the
underlying mechanical model requires separate validation.

For the 79 inputs with common references, the independent estimates and
recorded Mac and Linux gradients fall within 5% of each existing tolerance
around the new scalar. A deliberately wider stencil gave a poor H1 estimate
on `cup.json`. Refinement restored agreement. On `frog.json` the largest
local stencil difference exceeded one tolerance unit at the default radius.
Repeating at half the radius resolved it without changing the maximum.
Never replace the scene margin with the audit error.

## Signed spline controls

| Input | Samples | Negative determinants | Mixed-sign elements |
| --- | ---: | ---: | ---: |
| cube_twist.json | 105736 | 48 | 3 |
| cup.json | 898840 | 1646 | 173 |
| double_torus.json | 122508 | 0 | 0 |
| penguin.json (2D) | 53520 | 5 | 1 |

The signs from numerical geometry derivatives agree with the native
determinants. The three folded inputs serve only as regression controls
for signed integration. Do not use them to certify a physical simulation.
The test checks counts and emits a warning on folded meshes. Review the
fixture if the mapping or quadrature changes.

## Reproducing a single independent estimate

Use an isolated checkout and separate build directory. The optional
[patch generator](../tools/gradient_audit/patch.py) emits a diff and exits
if it cannot locate an expected calculation. Only this diagnostic build
includes the [value stencil](../tools/gradient_audit/FieldAudit.hpp).
Keep the ordinary build and data checkout clean. Use the project's usual
dependency options when configuring and enable Triangle for its eight
cases.

```sh
python3 tools/gradient_audit/patch.py > ../gradient-audit.diff
git apply --check ../gradient-audit.diff
git apply ../gradient-audit.diff
cmake -S . -B build-audit -DCMAKE_BUILD_TYPE=Release -DPOLYFEM_WITH_TRIANGLE=ON
cmake --build build-audit --target unit_tests
audit_dir=$(mktemp -d)
POLYFEM_GRADIENT_AUDIT="$audit_dir/fields.jsonl" \
  POLYFEM_VERIFY_SCENE=hybrid/mms_lshape_p1q1.json \
  build-audit/tests/unit_tests hybrid --rng-seed 1
```

The output appends one JSON object per computation. Compare the
`extrapolated.err_linf_grad`, `coarse`, `fine`, `legacy`, `orientation`,
element and sample against the printed metrics. Repeat with
`POLYFEM_AUDIT_RADIUS=0.00048828125` for the half-radius check.
Use a distinct file per process. The diagnostic never updates references.

## Two cubes

This P1 contact case is unusually sensitive. Moving one initial translation
by one representable increment in either direction changes the gradient
by more than one test tolerance. A tighter nonlinear tolerance alone did
not explain the difference. The source of the platform variation remains
unresolved. For each tetrahedron form the three coordinate differences
from its first vertex as rows of X. Repeat for nodal displacements to form
U. Solve `X G = U` and take the maximum Frobenius norm. The check runs
on the actual solution as well as the stored comparison and requires
agreement with the reported value within `1e-11 * max(1, maximum)`.

| Configuration | Direct maximum over 2,202 tets | Admissible reference interval at 0.0002 |
| --- | ---: | ---: |
| [Ubuntu Release](https://github.com/sdast9/polyfem/actions/runs/52133527422/job/161205752499) | 0.15317776753551021 | 0.153147138–0.153208409 |
| Apple Silicon Release and RelWithDebInfo | 0.15304039066255784 | 0.153009789–0.153071005 |

The fixture at `15486b21e6b5` stores the Linux result. The registered
`contact_3d` list on Apple Silicon selects its independently measured
reference before the solve and requires the exact canonical stored scalar.
The code never selects a value based on the measured result. Any new drift
outside these original margins needs investigation. No tolerance or solver
parameter was adjusted to absorb the difference.
