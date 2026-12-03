# -*- coding: utf-8 -*-

# =============================================================================
# STANDARD IMPORTS
# =============================================================================

# =============================================================================
# CUSTOM IMPORTS
# =============================================================================
import nrn_helpers

# =============================================================================
# INJECTED PULSATILE STIMULATION
# =============================================================================
def add_inj_pulsatile_stim(h, fiber, fiberType, inj_comp_id, inj_amp,
                           inj_width, inj_delay, inj_period, tstop_ms, job_id):
    
    inj_x = 0.5 * (fiber.x0_comp[inj_comp_id] 
                   + fiber.x1_comp[inj_comp_id])
    
    
    inj_sec = nrn_helpers.get_comp_sec(fiber, inj_comp_id, fiberType)
    
    inj_seg = inj_sec(0.5)
    
    tstop_ms = float(tstop_ms)
    num_pulses = (
        int((tstop_ms - inj_delay) // inj_period) + 1
        if tstop_ms >= inj_delay
        else 0
    )

    stim = h.Ipulse2(inj_seg)
    setattr(stim, "del", inj_delay) # ms, "del" is a Python keyword
    stim.per = inj_period # ms
    stim.dur = inj_width
    stim.num = num_pulses
    stim.amp = inj_amp
    
    print(f"Worker {job_id} added injected current pulsatile stimulation "
          f"to compartment {inj_comp_id} at x={inj_x} um.")
    
    return stim
    

# =============================================================================
# EXTRACELLULAR DC STIMULATION
# =============================================================================    

    
def add_extracellular_dc_stim(h, fiber, fiber_spec, simulation,  job_id):
    elec_comp_id = fiber_spec["extracellularStimOpts"]["comp_id"]
    
    elec_x = 0.5 * (fiber.x0_comp[elec_comp_id] 
                   + fiber.x1_comp[elec_comp_id])
    
    elec_z_height = (simulation["stimulation"]
                     ["extracellular_stim"]["height_um"])
    
    elec_amp_nA = (simulation["stimulation"]
              ["extracellular_stim"]["amp_uA"] * 1e3)
    
    fiber.xElec = elec_x
    fiber.zElec = elec_z_height
    fiber.Ielec = elec_amp_nA

    if not hasattr(fiber, "setExtracellularField"):
        fiber_name = fiber_spec["name"]
        raise AttributeError(
            f"Worker {job_id}: Fiber {fiber_name} does not expose "
            "setExtracellularField(). DC field setup requires this "
            "HOC method."
        )

    fiber.setExtracellularField()
    
    print(f"Worker {job_id}: Extracellular DC stimulation added "
          f"above compartment {elec_comp_id} at x={elec_x} um.")