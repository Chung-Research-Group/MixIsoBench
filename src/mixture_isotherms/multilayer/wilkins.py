"""Wilkins et al. DSBET selection guide (2025, Supporting Information, Figs. S3–S4)."""

from collections.abc import Mapping


SOURCE = "https://doi.org/10.1021/acs.iecr.5c02627"
SI = "https://ndownloader.figshare.com/files/60275904"
PURE_MODELS = {"I": (("SSL",), "DSL"), "II": (("BET", "GAB", "AL"), "DSBET"),
               "III": (("BET", "GAB", "AL"), "DSBET")}
FIT_STAGES = ("unassessed", "single_ok", "single_failed", "dual_ok", "dual_failed")


def input_record(record):
    """Read guide inputs, a browser export, or the CLI decision JSON."""
    if isinstance(record, dict) and "inputs" in record:
        record = record["inputs"]
    if not isinstance(record, dict) or "components" not in record:
        raise ValueError("The Wilkins decision requires the assessments of two components.")
    if "stage" in record and "eligible_pairings" in record:
        keys = ("components", "coadsorption", "evidence", "accepted_pairing", "rejected_pairings")
        record = {k: record[k] for k in keys if k in record}
    try:
        select_dsbet(**record)
    except TypeError as exc:
        raise ValueError(f"Invalid Wilkins decision: {exc}") from exc
    return record


def _pure_choice(component):
    if not isinstance(component, Mapping):
        raise ValueError("Each component must give a name, isotherm_type and fit_stage.")
    name = component.get("name")
    kind = component.get("isotherm_type", "unknown")
    fit = component.get("fit_stage", "unassessed")
    chosen = component.get("single_model") or None
    if not isinstance(name, str) or not name.strip():
        raise ValueError("Provide each component's name.")
    result = dict(name=name.strip(), isotherm_type=kind, fit_stage=fit, single_model=chosen,
                  selected_model=None, sites=None)
    if kind == "unknown":
        if fit != "unassessed" or chosen:
            raise ValueError(f"{name}: classify the pure-component isotherm before recording its fit.")
        return dict(result, next_action="Identify the pure-component isotherm as type I, II or III to apply Fig. S3.")
    if kind not in PURE_MODELS or fit not in FIT_STAGES:
        raise ValueError(f"{name}: unrecognized isotherm_type or fit_stage.")
    singles, dual = PURE_MODELS[kind]
    if chosen and chosen not in singles:
        raise ValueError(f"{name}: the single-site options for type {kind} are {', '.join(singles)}.")
    if fit == "unassessed":
        return dict(result, next_action=f"Fit {chosen or ' or '.join(singles)} to the pure-component isotherm and assess the fit.")
    if fit == "single_failed":
        return dict(result, next_action=f"Fit {dual} to the pure-component isotherm and assess the fit.")
    if fit == "dual_failed":
        return dict(result, next_action=f"The {dual} fit was inadequate. Consider another model for this component.")
    if fit == "dual_ok":
        return dict(result, selected_model=dual, sites=2, next_action=f"Use the accepted {dual} pure-component fit.")
    if len(singles) > 1 and chosen is None:
        return dict(result, next_action=f"Specify which accepted single-site fit to use: {', '.join(singles)}.")
    single = chosen or singles[0]
    return dict(result, selected_model=single, sites=1, next_action=f"Use the accepted {single} pure-component fit.")


def select_dsbet(components, *, coadsorption="unknown", evidence="none",
                 rejected_pairings=(), accepted_pairing=None):
    """Apply the paper's qualitative choices to user-assessed binary input.

    `fit_stage` records the user's assessment, in the sequence in Fig. S3.
    `dual_ok` and `dual_failed` refer to a dual-site fit following an
    inadequate single-site fit. For type II/III, supply the accepted
    `single_model` (BET, GAB or AL) when the single-site fit suffices.
    In Fig. S4 the user supplies `expected` or `observed` coadsorption
    evidence. Use `observed` if any mixture observations informed the
    pairing decision, including the assessment of tried pairings.
    `evidence` preserves that input. `used_binary_data` refers to an
    actual pairing choice, so it is false until a choice uses observations.
    """
    if not isinstance(components, (list, tuple)) or len(components) != 2:
        raise ValueError("The guide takes two components.")
    pure = [_pure_choice(component) for component in components]
    if pure[0]["name"].casefold() == pure[1]["name"].casefold():
        raise ValueError("The two components must have distinct names.")
    if coadsorption not in ("unknown", "near_ideal", "nonideal"):
        raise ValueError("coadsorption must be unknown, near_ideal or nonideal.")
    if evidence not in ("none", "expected", "observed"):
        raise ValueError("evidence must be none, expected or observed.")
    if not isinstance(rejected_pairings, (list, tuple)):
        raise ValueError("rejected_pairings must be a list of previously tried pairings.")
    rejected = list(rejected_pairings)
    if any(p not in ("PP", "PN", "EES") for p in rejected) or len(set(rejected)) != len(rejected):
        raise ValueError("Record each rejected pairing once, as PP, PN or EES.")
    if accepted_pairing is not None and accepted_pairing not in ("PP", "PN", "EES"):
        raise ValueError("accepted_pairing must be PP, PN or EES.")
    if accepted_pairing in rejected:
        raise ValueError("A pairing cannot be both accepted and rejected.")
    if evidence == "none" and (coadsorption != "unknown" or rejected or accepted_pairing):
        raise ValueError("Specify expected or observed evidence for the coadsorption judgment.")

    out = dict(components=pure, coadsorption=coadsorption, evidence=evidence,
               used_binary_data=False, eligible_pairings=[], first_pairing=None,
               remaining_pairings=[], rejected_pairings=rejected, accepted_pairing=accepted_pairing,
               source=SOURCE, supporting_information=SI,
               scope="Wilkins_selected fits these pure submodels at the specified temperature and uses the "
                     "pairing to predict both component loadings. Its single-site BET form retains the "
                     "upper-layer affinity on each occupied site.")
    sites = [p["sites"] for p in pure]
    if None in sites or sites == [1, 1]:
        if rejected or accepted_pairing:
            raise ValueError("Pairings apply only after both fits are selected and at least one uses two sites.")
        if any(p["fit_stage"] == "dual_failed" for p in pure):
            return dict(out, stage="outside_dsbet", next_action="A dual-site pure-component fit was inadequate. Consider another model.")
        if None in sites:
            return dict(out, stage="pure_fit", next_action="Complete the indicated pure-component isotherm choices in Fig. S3.")
        return dict(out, stage="no_pairing", next_action="Use the accepted single-site forms; no site pairing is needed.")

    mixed = sites[0] != sites[1]
    eligible = ["PP", "PN", "EES"] if mixed else ["PP", "PN"]
    if any(p not in eligible for p in rejected) or (accepted_pairing and accepted_pairing not in eligible):
        raise ValueError(f"The selected site counts allow only {', '.join(eligible)}.")
    remaining = [p for p in eligible if p not in rejected]
    used_pairing_evidence = coadsorption != "unknown" or bool(rejected) or bool(accepted_pairing)
    out.update(eligible_pairings=eligible, remaining_pairings=remaining,
               used_binary_data=evidence == "observed" and used_pairing_evidence)
    if accepted_pairing:
        return dict(out, stage="accepted",
                    next_action=f"{accepted_pairing} agrees with the stated coadsorption evidence.")
    if not remaining:
        return dict(out, stage="exhausted", next_action="All eligible pairings have been tried without agreement.")

    initial = {"near_ideal": "PP", "nonideal": "EES" if mixed else "PN"}.get(coadsorption)
    if initial in remaining:
        return dict(out, stage="pairing", first_pairing=initial,
                    next_action=f"Try {initial} first and compare its prediction with the stated coadsorption behavior.")
    if rejected:
        return dict(out, stage="pairing",
                    next_action=f"Try the remaining pairing choices: {', '.join(remaining)}.")
    return dict(out, stage="pairing",
                next_action=f"Co-adsorption behavior is unspecified. Compare the possible pairings: {', '.join(remaining)}.")
