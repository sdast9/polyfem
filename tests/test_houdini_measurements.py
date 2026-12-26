"""Bind measurements to the submitted input, consumed checkpoint and written frames."""
import hashlib
import json
import shutil
import sys

from test_simulation_oracles import (A, DT, SPLIT, STEPS, check_tet, dynamic_reference,
                                    isotropic, read_json, require, run_suite, scene)


def sha(content):
    return hashlib.sha256(content).hexdigest()


def measurements(label):
    return json.dumps({"schema": "polyfem-houdini-scene", "version": 1,
                       "timeline": {"dt": DT}, "force_sets": [
                           {"label": label, "kind": "faces", "body": A.body_id,
                            "vertices": A.points[:3], "faces": [[0, 1, 2]]}]}).encode()


class Submitted:
    def __init__(self, content):
        self.content = content

    def write(self, folder):
        if self.content:
            (folder / "hda_measurements.json").write_bytes(self.content)
        return A.write(folder)


def check(case, solver, asynchronous=True, valid=True):
    content = measurements("Support")
    config = scene([A], [isotropic(A)], tractions=[(10 * A.body_id + 3, "288*t")])
    config["time"] = {"dt": DT, "time_steps": STEPS, "integrator": "ImplicitEuler"}
    config["solver"]["advanced"] = {"lump_mass_matrix": False}
    config["output"]["paraview"]["async"] = asynchronous
    config["output"]["checkpoint"] = {"path": "state_{:d}.hdf5"}
    config["provenance"] = {"producer": "houdini", "houdini_measurements_sha256": sha(content)}
    submitted = Submitted(content if valid else measurements("Wrong support"))
    run = solver.solve(case.folder / "original", [submitted], config)
    detached = case.folder / "detached.hdf5"
    shutil.copy2(run / f"state_{SPLIT}.hdf5", detached)
    (run.parent / "hda_measurements.json").unlink()
    resumed = solver.solve(case.folder / "resumed", checkpoint=detached)
    again = solver.solve(case.folder / "again", checkpoint=resumed / f"state_{SPLIT + 1}.hdf5")
    reference = dynamic_reference(False)
    for folder, start in ((run, 0), (resumed, SPLIT), (again, SPLIT + 1)):
        check_tet(case, folder.parent.name, folder / f"step_{STEPS}.vtu", A, reference[-1])
        manifest = read_json(folder / "run-manifest.json")
        link = manifest.get("houdini_readback")
        receipt = folder / "houdini-readback.json"
        if not valid:
            require(link is None and not receipt.exists(), "Accepted a substituted measurement record")
            continue
        require(link == {"file": receipt.name, "sha256": sha(receipt.read_bytes())}, link)
        data = read_json(receipt)
        require(data["run_id"] == manifest["run_id"], "Run identity changed")
        require(data["scene_record"].encode() == content and data["scene_sha256"] == sha(content),
                "The checkpoint lost the original record")
        expected = {"time": start * DT, "output_index": start} if start else None
        require(data["checkpoint"] == expected, data["checkpoint"])
        require(set(data["frames"]) == {str(n) for n in range(start, STEPS + 1)}, data["frames"])
        for record in [data["collection"]] + [entry for pair in data["frames"].values()
                                             for entry in (pair["vtm"], pair["volume"])]:
            require(sha((folder / record["file"]).read_bytes()) == record["sha256"], record)


if __name__ == "__main__":
    sys.exit(run_suite({"async": check, "sync": lambda case, solver: check(case, solver, False),
                        "substitution": lambda case, solver: check(case, solver, valid=False)},
                       "Houdini measurement checkpoint and frame identity"))
