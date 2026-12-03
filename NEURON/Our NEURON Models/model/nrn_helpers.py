# -*- coding: utf-8 -*-

# =============================================================================
# STANDARD IMPORTS
# =============================================================================
import numpy as np

# =============================================================================
# FILE LOADING
# =============================================================================
def load_key_hoc_files(h, neuron_root):
    if h.load_file("stdrun.hoc") == 0:
        raise RuntimeError("Failed to load stdrun.hoc")

    sampling_manager_file = (
        neuron_root / "hoc" / "samplingManager.hoc"
    ).resolve()

    if not sampling_manager_file.is_file():
        raise FileNotFoundError(sampling_manager_file)

    if h.xopen(sampling_manager_file.as_posix()) == 0:
        raise RuntimeError(f"Could not load {sampling_manager_file}")


def load_mechanism_libraries(h, fiber_spec, neuron_root):
    for folder_name in fiber_spec["mechanismFolders"]:
        dll_path = (neuron_root / "mod" / folder_name / "nrnmech.dll").resolve()

        if not dll_path.is_file():
            raise FileNotFoundError(dll_path)

        if h.nrn_load_dll(str(dll_path)) != 1:
            raise RuntimeError(f"Could not load {dll_path}")


def create_fiber_from_hoc_file_template(h, fiber_spec, neuron_root, job_id):
    hoc_path = (neuron_root / "hoc" / fiber_spec["hocFile"]).resolve()

    if not hoc_path.is_file():
        raise FileNotFoundError(hoc_path)

    if h.load_file(hoc_path.as_posix()) == 0:
        raise RuntimeError(f"Could not load {hoc_path}")

    template_name = fiber_spec["templateName"]
    template = getattr(h, template_name, None)

    if template is None:
        raise RuntimeError(f"Template {template_name!r} was not defined")

    fiber = template()
    print(f"Worker {job_id} created a {fiber_spec['name']} fiber.")
    return fiber


# =============================================================================
# TIMING
# =============================================================================
def set_timing_options(h, simulation):
    dt_ms = float(simulation["dt_ms"])
    h.dt = dt_ms
    h.steps_per_ms = 1.0 / dt_ms

    # Keep CVode and stdrun.hoc's using_cvode_ flag synchronized.
    h.cvode_active(0)

    return float(simulation["tstop_ms"])


# =============================================================================
# DATA ACCESS/CONVERSION
# =============================================================================
def get_comp_sec(fiber, comp_id, fiberType):
    if fiberType == "a":
        return fiber.comp[comp_id].sec

    if fiberType == "c":
        return fiber.comp[comp_id]

    raise ValueError(f"Unknown fiber type: {fiberType}")


def convert_nrn_vec_to_numpy_array(vec):
    if hasattr(vec, "to_python"):
        try:
            return np.array(vec.to_python(), dtype=float)
        except Exception:
            pass

    try:
        n = int(vec.size())
        out = np.empty(n, dtype=float)

        for i in range(n):
            out[i] = float(vec.x[i])

        return out

    except Exception:
        return np.array(list(vec), dtype=float)
