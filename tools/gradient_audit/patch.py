"""Emit a diagnostic patch for a disposable checkout. Does not write source files."""
from difflib import unified_diff
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[2]
target = "src/polyfem/io/OutData.cpp"
original = (root / target).read_text()
source = original
changes = [
    ("namespace polyfem::io\n{",
     '#include "../../../tools/gradient_audit/FieldAudit.hpp"\nnamespace polyfem::io\n{'),
    ("grad_max_err = 0;",
     'grad_max_err = 0;\n\t\tFieldAudit audit;\n'
     '\t\tconst bool auditing = std::getenv("POLYFEM_GRADIENT_AUDIT") != nullptr;'),
    ("grad_max_err = std::max(grad_max_err, err_grad.maxCoeff());",
     "grad_max_err = std::max(grad_max_err, err_grad.maxCoeff());\n"
     "\t\t\tif (auditing)\n"
     "\t\t\t\taudit.element(e, bases[e], gbases[e], problem, tend, sol, actual_dim, vals.det);"),
    ('logger().info("-- grad max error: {}", grad_max_err);',
     'logger().info("-- grad max error: {}", grad_max_err);\n'
     "\t\tif (auditing)\n"
     "\t\t\taudit.write(actual_dim, tend, problem.has_exact_sol());"),
]
for before, after in changes:
    if source.count(before) != 1:
        sys.exit(f"Expected one location for {before!r}. Review the current metric first.")
    source = source.replace(before, after)

sys.stdout.writelines(unified_diff(
    original.splitlines(keepends=True), source.splitlines(keepends=True),
    fromfile="a/" + target, tofile="b/" + target,
))
