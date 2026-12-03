# -*- coding: utf-8 -*-

# =============================================================================
# STANDARD IMPORTS
# =============================================================================
import csv
import re

import multiprocessing as mp
import numpy as np

from pathlib import Path

# =============================================================================
# CUSTOM IMPORTS
# =============================================================================
from nrn_helpers import convert_nrn_vec_to_numpy_array, get_comp_sec

#------------------------------------------------------------------------------
# GEOMETRY FUNCTION CALLED FROM MAIN  
#------------------------------------------------------------------------------
def save_geometry_if_missing(neuron_root, output_dir):
    base_fibers = [
        {
            "name": "bellinger",
            "fiberType": "a",
            "dynamics": "original",
            "modelFolder": "bellinger",
            "hocFile": "bellingerFiberbuilder.hoc",
            "templateName": "BellingerFiberBuilder",
            "mechanismFolders": (
                "bellinger",
                "stimulation"
                ),
            "output_geometry_file": "bellinger_a_geometry.csv"
        },
        {
            "name": "tigerholm",
            "fiberType": "c",
            "dynamics": "original",
            "modelFolder": "tigerholm",
            "hocFile": "tigerholmFiberbuilder.hoc",
            "templateName": "TigerholmFiberBuilder",
            "mechanismFolders": (
                "tigerholm",
                "stimulation"
                ),
            "output_geometry_file": "tigerholm_c_geometry.csv"
        }
    ]
        
    geom_jobs = build_geom_jobs(base_fibers, neuron_root, output_dir)
    
    if not geom_jobs:
        print("All fiber geometry files already exist.")
        return
    
    
    
    context = mp.get_context("spawn")

    with context.Pool(
            processes=min(len(geom_jobs), 2),
            maxtasksperchild=1,
        ) as pool:
            results = pool.map(
                run_geometry_job,
                geom_jobs,
        )
    
    return results


#------------------------------------------------------------------------------
# BUILD AND RUN GEOMETRY JOBS  
#------------------------------------------------------------------------------

def build_geom_jobs(
        base_fibers: list[dict],
        neuron_root: str,
        output_dir: Path,
    ) -> list[dict]:
    
    output_dir = Path(output_dir).resolve()
    
    geom_jobs = []

    for fiber_spec in base_fibers:
        
        file_name = fiber_spec["output_geometry_file"];
        
        output_file = output_dir / file_name
        
        if output_file.is_file():
            print(f"Output geometry file {file_name} already exists. Continuing...") 
            continue
        

        geom_jobs.append(
            {
                "fiber_spec": fiber_spec,
                "neuron_root": neuron_root,
                "output_dir": str(output_dir),
            }
        )

    return geom_jobs

def run_geometry_job(geom_job):
    
    fiber_spec = geom_job["fiber_spec"]
    neuron_root = Path(geom_job["neuron_root"])
    output_dir = Path(geom_job["output_dir"])
    
    # IMPORT SEPARATE NEURON INTERPRETER PER WORKER
    #----------------------------------------------
    from neuron import h
    
    # LOAD STDRUN.HOC FILE
    #---------------------
    if h.load_file("stdrun.hoc") == 0:
        raise RuntimeError("Failed to load stdrun.hoc")
    
    # LOAD NECESSARY MOD MECHANISM LIBRARIES
    #---------------------------------------
    for folder_name in fiber_spec["mechanismFolders"]:
        dll_path = neuron_root / "mod" / folder_name / "nrnmech.dll"
        dll_path = dll_path.resolve()

        if not dll_path.is_file():
            raise FileNotFoundError(dll_path)

        if h.nrn_load_dll(str(dll_path)) != 1:
            raise RuntimeError(f"Could not load {dll_path}")
    
    
    # LOAD FIBER TEMPLATE & CREATE FIBER
    #-----------------------------------
    hoc_path = neuron_root / "hoc" / fiber_spec["hocFile"]
    hoc_path = hoc_path.resolve()
    
    if not hoc_path.is_file():
        raise FileNotFoundError(hoc_path)

    if h.load_file(hoc_path.as_posix()) == 0:
        raise RuntimeError(f"Could not load {hoc_path}")
        
    template_name = fiber_spec["templateName"]
        
    template = getattr(h, template_name, None)

    if template is None:
        raise RuntimeError(f"Template {template_name} was not defined")
        
    fiber = template()
    
    
    # SAVE GEOMETRY TO CSV
    #---------------------
    write_fiber_geometry_csv(
        fiber=fiber,
        fiber_spec=fiber_spec,
        output_path=output_dir,
    )
    
    
    
#--------------------------------------------------------------------------
# ORGANIZE FIBER GEOMETRY DATA
#--------------------------------------------------------------------------
# In the A-fiber, comp is a list of section references (as compared to the 
#   C-fiber where comp is a list of the actual sections.)
#       A-Fiber sec Access: sec = fiber.comp[comp_id].sec
#       C-Fiber sec Access: sec = fiber.comp[comp_id]



def make_a_fiber_row_list(fiber):
    
    x0_um = convert_nrn_vec_to_numpy_array(fiber.x0_comp)
    x1_um = convert_nrn_vec_to_numpy_array(fiber.x1_comp)
    xc_um = (x0_um + x1_um) / 2;
    
    mid_x_um = xc_um[len(xc_um) // 2];
    
    mid_x0_um = x0_um - mid_x_um;
    mid_x1_um = x1_um - mid_x_um;
    mid_xc_um = xc_um - mid_x_um;
    
    rows = []
    
    for comp_id in range(int(fiber.N_comps)):
        sec = get_comp_sec(fiber=fiber, fiberType="a", comp_id=comp_id)
        
        secType, secTypeId = get_section_type_and_id(sec)
        
        rows.append(
            {
                "comp_id": comp_id,
                
                "section_name": sec.name(),
                "section_type": secType,
                "section_type_id": secTypeId,
                
                "x0_um": x0_um[comp_id],
                "x1_um": x1_um[comp_id],
                "xc_um": xc_um[comp_id],
                "mid_x0_um": mid_x0_um[comp_id],
                "mid_x1_um": mid_x1_um[comp_id],
                "mid_xc_um": mid_xc_um[comp_id],
                
                }
            )
        
    return rows
    

def get_section_type_and_id(sec):
    secName = sec.name()
    lastPart = secName.split(".")[-1]

    match = re.match(r"^([A-Za-z_]\w*)\[(\d+)\]$", lastPart)

    if match is None:
        raise ValueError(f"Could not parse section name: {secName}")

    sectionType = match.group(1)
    sectionTypeIndex = int(match.group(2))

    return sectionType, sectionTypeIndex


def make_c_fiber_row_list(fiber):
    
    x0_um = convert_nrn_vec_to_numpy_array(fiber.x0_comp)
    x1_um = convert_nrn_vec_to_numpy_array(fiber.x1_comp)
    xc_um = (x0_um + x1_um) / 2;
    
    mid_x_um = xc_um[len(xc_um) // 2];
    
    mid_x0_um = x0_um - mid_x_um;
    mid_x1_um = x1_um - mid_x_um;
    mid_xc_um = xc_um - mid_x_um;
    
    rows = []
    
    for comp_id in range(int(fiber.N_comps)):
        sec = get_comp_sec(fiber=fiber, fiberType="c", comp_id=comp_id)
        
        rows.append(
            {
                "comp_id": comp_id,
                
                "section_name": sec.name(),
                
                "x0_um": x0_um[comp_id],
                "x1_um": x1_um[comp_id],
                "xc_um": xc_um[comp_id],
                "mid_x0_um": mid_x0_um[comp_id],
                "mid_x1_um": mid_x1_um[comp_id],
                "mid_xc_um": mid_xc_um[comp_id],
                
                }
            )
        
    return rows

#------------------------------------------------------------------------------
# SAVE GEOMETRY DATA
#------------------------------------------------------------------------------

def write_fiber_geometry_csv(
        fiber,
        fiber_spec,
        output_path: Path | str,
        ) -> Path:

    output_file = Path(output_path) / fiber_spec["output_geometry_file"]
    output_file.parent.mkdir(parents=True, exist_ok=True)
    
    if fiber_spec["fiberType"] == "a":
        rows = make_a_fiber_row_list(fiber)
        
    elif fiber_spec["fiberType"] == "c":
        rows = make_c_fiber_row_list(fiber)
    
    else:
        raise ValueError("fiberType is not a or c.")
    
    if not rows:
        raise ValueError("fiber.comp contains no sections.")
    
    with output_file.open(
            "w",
            newline="",
            encoding="utf-8",
        ) as file:
            writer = csv.DictWriter(
                file,
                fieldnames=list(rows[0].keys()),
                )
         
            writer.writeheader()
            writer.writerows(rows)
     
    return output_file

#------------------------------------------------------------------------------
# SAVE TIME INVARIANT PARAMETERS
#------------------------------------------------------------------------------
# If nseg = 1, then ve0 and ve1 will be the same value.
def save_time_invariant_parameters_if_missing(fiber, fiberType, 
                                              job_name, job_dir):
    
    filename = job_name+"_time_invariant_parameters.csv"
        
    out_file = (job_dir / filename).resolve()
    
    if out_file.is_file():
        return
    
    N_comps = int(fiber.N_comps)
    
    comp_ids = np.arange(N_comps, dtype=int)
    
    ve0 = np.empty(N_comps)
    ve1 = np.empty(N_comps)
    L = np.empty(N_comps)
    Ra = np.empty(N_comps)
    nseg = np.empty(N_comps)
    A = np.empty(N_comps)
    ri = np.empty(N_comps)
    diam = np.empty(N_comps)
    cm = np.empty(N_comps)
    xg0 = np.empty(N_comps)
    xc0 = np.empty(N_comps)
    xraxial0 = np.empty(N_comps)
    xg1 = np.empty(N_comps)
    xc1 = np.empty(N_comps)
    xraxial1 = np.empty(N_comps)
    
    
    for comp_id in range(N_comps):
        sec = get_comp_sec(fiber=fiber, fiberType=fiberType, comp_id=comp_id)
        seg = sec(0.5)
        
        ve0[comp_id] = float(sec(0.0).e_extracellular)
        ve1[comp_id] = float(sec(1.0).e_extracellular)
        
        L[comp_id]     = float(sec.L)
        Ra[comp_id]    = float(sec.Ra)
        nseg[comp_id]  = int(sec.nseg)
        
        A[comp_id]     = float(seg.area())
        ri[comp_id]    = float(seg.ri())
        diam[comp_id]  = float(seg.diam)
        cm[comp_id]    = float(seg.cm)
        
        xg0[comp_id]       = float(seg.xg[0])
        xc0[comp_id]       = float(seg.xc[0])
        xraxial0[comp_id]  = float(seg.xraxial[0])
        
        xg1[comp_id]       = float(seg.xg[1])
        xc1[comp_id]       = float(seg.xc[1])
        xraxial1[comp_id]  = float(seg.xraxial[1])
    
    np.savetxt(
        out_file,
        np.c_[
            comp_ids,
            ve0,
            ve1,
            L,
            Ra,
            nseg,
            A,
            ri,
            diam,
            cm,
            xg0,
            xc0,
            xraxial0,
            xg1,
            xc1,
            xraxial1,
        ],
        delimiter=",",
        header=(
            "comp_id,"
            "Ve0_mV,Ve1_mV,"
            "L_um,Ra_ohm_cm,nseg,"
            "area_um2,ri_MOhm,diam_um,cm_uF_per_cm2,"
            "xg0_mho_per_cm2,xc0_uF_per_cm2,xraxial0_MOhm_per_cm,"
            "xg1_mho_per_cm2,xc1_uF_per_cm2,xraxial1_MOhm_per_cm"
        ),
        comments="",
    )

    
