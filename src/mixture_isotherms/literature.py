"""Additional models for the isotherm comparison of Yancey et al. (2022)."""

IDS = {"IAST_JS", "RAST_DSL_mNRTL", "RAST_DSL_SPD"}


def train(workflow, pure, calibration=None):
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
