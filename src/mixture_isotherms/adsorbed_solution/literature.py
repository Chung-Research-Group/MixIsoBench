"""Published mixture adsorption models outside the original 44 workflows."""

REFERENCE_RAST = {"RAST_DSL_ABC", "RAST_DSL_SPD_aNRTL", "RAST_DSL_vanLaar", "RAST_DSL_Margules3",
                  "RAST_DSL_Margules1_const", "RAST_DSL_Margules3_const", "RAST_DSL_Margules3_capacity"}
IDS = {"IAST_JS", "RAST_DSL_mNRTL", "RAST_DSL_SPD", "MREL", "MR_MSL", "VSM_aNRTL", "CAMT_GM", "CAMT_AM"} | REFERENCE_RAST


def train(workflow, pure, calibration=None, *, site_capacity=None):
    if workflow in REFERENCE_RAST:
        from .rast_reference import train as train_reference
        return train_reference(workflow, pure, calibration, site_capacity=site_capacity)
    if workflow == "VSM_aNRTL":
        from ..lattice.vsm_anrtl import train as train_vsm
        return train_vsm(workflow, pure, calibration=calibration)
    if workflow in {"CAMT_GM", "CAMT_AM"}:
        from ..lattice.camt import train as train_camt
        mean = "arithmetic" if workflow == "CAMT_AM" else "geometric"
        return train_camt(pure, site_capacity=site_capacity, mixing=mean)
    if workflow in {"MREL", "MR_MSL"}:
        from ..langmuir.multiregion import train as train_regions
        return train_regions(workflow, pure)
    if workflow == "IAST_JS":
        from .jensen_seaton import train as train_js
        return train_js(pure)
    if workflow == "RAST_DSL_mNRTL":
        from .yancey_nrtl import train as train_nrtl
        return train_nrtl(pure, calibration)
    if workflow == "RAST_DSL_SPD":
        from .yancey_spd import train as train_spd
        return train_spd(pure, calibration)
    raise ValueError(f"Unknown literature workflow {workflow!r}")
