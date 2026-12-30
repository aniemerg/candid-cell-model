"""The physical q/Q route, downstream decoding and cross-pathway contrasts."""

from .ledger import Q, TRANSFER, OMISSION, DEVELOPMENT, LIMIT, one

ZHANG = "https://doi.org/10.1261/rna.075556.120"
BURT = "https://doi.org/10.1073/pnas.2425364122"
TUORTO = "https://doi.org/10.15252/embj.201899777"
HAYES = "https://doi.org/10.3390/nu12030871"


def add(book):
    g = book.group(Q, "Zhang · S2", ZHANG, "accessibility/omitted_summary", "accessibility")
    a = one("pulse_revision/omitted_summary", model="equal")
    b = one(g.path, model="array_ratio_two_rates")
    for key, label, field, n, unit, note in (
        (
            "q_curves",
            "Four tRNA families across two doses",
            "mae",
            72,
            "fraction",
            "Leave out each full time course. All curves have informed design. The measured starting fraction is excluded.",
        ),
        (
            "q_timing",
            "Time to half modification",
            "mean_abs_t50_h",
            8,
            "h",
            "Interpolate crossings within sampling intervals. The lower fraction error does not improve mean timing error.",
        ),
    ):
        g.values(
            key,
            label,
            OMISSION,
            n,
            unit,
            ("Equal pools", a[field]),
            ("Accessible pools", b[field]),
            note,
            extra=("pulse_revision/omitted_summary",),
        )
    g = book.group(Q, "Zhang · S2", ZHANG, "integrated/pulse_comparison", "integrated")
    for key, label, group in (
        ("q_joint", "His and Asn in a finite bath", "S2_HN"),
        ("q_joint4", "All four tRNAs in a finite bath", "S2_all"),
    ):
        g.pair(
            key,
            label,
            DEVELOPMENT,
            "fraction",
            "scenario",
            "quasi_buffered",
            "finite",
            "The complete expression and ATP projection replays the pulse. This comparison changes bath supply on the same development curves.",
            group=group,
            field="curve_mae",
            n="targets",
            labels=("Buffered", "Finite bath"),
        )
    g = book.group(Q, "Zhang · S3", ZHANG, "glyco/transfer", "glyco")
    g.pair(
        "q_sugar",
        "Unconjugated Q on Asp and Tyr",
        OMISSION,
        "fraction",
        "law",
        "illustrative",
        "saturating",
        "Fit sugar addition on the opposite dose, conditional on S2 totals at both doses. Derived differences have zero weight.",
        exchange="array_ratio_two_rates",
        rival="linear",
        labels=("Illustrative", "Saturating", "Linear"),
    )
    g = book.group(Q, "Hung · 4I", "https://doi.org/10.1093/nar/gkac1231", "hung/forecast", "hung")
    g.pair(
        "q_kinase",
        "Q-5′MP in QNG1 knockout",
        DEVELOPMENT,
        "pmol / well",
        "scenario",
        "no_phosphorylation",
        "primary",
        "250 nM queuosine for 24 h. The first forecast was 147 pmol against 257. The observation later informed kinase and cell-count scenarios. Free q bypasses this route.",
        field="abs_error_pmol",
        n=1,
        stat="Absolute error",
        labels=("No kinase", "First forecast"),
    )
    g = book.group(Q, "Burtnyak · S9–10", BURT, "retention_score/scores", "retention_score")
    g.pair(
        "q_retention",
        "Held dose across both chemical forms",
        OMISSION,
        "fraction",
        "strategy",
        "cell",
        "separate",
        "Withhold one nominal dose from both routes together. Plot reading and exposure history limit precision. Earlier pulse and kinase data remain in development.",
        mode="omitted_dose",
        category="gel",
        compound="both",
        rival="common",
        labels=("Reference", "Two preparations", "Shared preparation"),
    )
    g = book.group(Q, "Burtnyak · S9–10", BURT, "coupled_transfer/scores", "coupled_transfer")
    for key, label, group, unit in (
        ("q_gel", "48 h tRNA gel fractions", "gel", "fraction"),
        ("q_cytosol", "Intracellular base and metabolites", "cytosol", "pmol / well"),
        ("q_medium", "Remaining q or Q in medium", "medium", "pmol / well"),
    ):
        g.pair(
            key,
            label,
            DEVELOPMENT,
            unit,
            "model",
            "reference",
            "late",
            "Coupled model after adapting the 48 h preparation. Unknown cell density and recovery matter. The 10 mM batch sensitivity is on the same observations.",
            group=group,
            rival="batch10",
            labels=("Reference", "Late preparation", "10 mM batch"),
        )
    g = book.group(Q, "Tuorto · 1C", TUORTO, "q_transfer/scores", "q_transfer_release")

    def assay(name):
        return one(g.path, preparation=name, bath="native", hours=48)["mae"]

    g.values(
        "q_rescue",
        "His modification across five q doses",
        TRANSFER,
        5,
        "fraction",
        ("Reference", assay("reference")),
        ("Late preparation", assay("late")),
        "HeLa in serum-free medium, 0.2–2,000 nM. Assumed 48 h. The caption disclosed the threshold. The primary error is below the sensitivity to gel reading.",
        rival=("Caption threshold", one(g.path, preparation="threshold", bath="caption")["mae"]),
    )
    g = book.group(Q, "Tuorto · GSE102315", TUORTO, "decoding/SFqR/scores", "decoding")
    for k, name, scope in (
        ("q_dwell", "His and Asn codon occupancy", "His_Asn"),
        ("q_codon8", "All eight Q-sensitive codons", "all"),
    ):
        g.pair(
            k,
            name,
            TRANSFER,
            "log₂ ratio",
            "model",
            "SC03_HN",
            "HN_share",
            "SF versus rescue. Calibrate the sensitive share of dwell time using the other comparison. Both contrasts share the depleted reference. Copying the earlier contrast is a strong competitor. Occupancy is not synthesis.",
            subset=scope,
            rival="SFq_carry_forward",
            labels=("SC03 speed", "Sensitive share", "Carry forward"),
        )
    g = book.group(Q, "Hayes · 1C, F–H", HAYES, "q_geometry/scores", "q_geometry")
    for key, label, unit, group in (
        ("q_count", "Daily counts relative to day one", "log₂ fold", "count_log2_shape"),
        ("q_glucose", "Residual glucose after 72 h", "mM", "glucose_mM"),
        ("q_lactate", "Accumulated lactate after 72 h", "mM", "medium_lactate_mM"),
        ("q_glutamine", "Residual glutamine after 72 h", "mM", "glutamine_mM"),
    ):
        g.pair(
            key,
            label,
            DEVELOPMENT,
            unit,
            "scenario",
            "initial",
            "both",
            "Common growth request and apparent medium volume inferred from counts. The 72 h exchange plates used higher seeding and bicarbonate-free medium. Volume can absorb errors in consumption.",
            group=group,
            rival="slower",
            labels=("Initial", "Growth + volume", "Growth only"),
        )
    g = book.group(Q, "Hayes · 1E, G", HAYES, "q_geometry/contrasts", "q_geometry")
    for panel, key, name, arm in (
        ("E", "q_ldh", "LDH activity ratio in lysate", "count"),
        ("G", "q_lac_ratio", "Lactate ratio in spent medium", "medium"),
    ):
        g.pair(
            key,
            name,
            DEVELOPMENT,
            "ratio",
            "scenario",
            "both",
            "oxygen",
            "Deficient divided by supplemented. No conversion of lysate absorbance into cellular flux. Oxygen coupling does not explain the observed metabolic response.",
            field="abs_error",
            panel=panel,
            protocol=arm,
            n=1,
            stat="Absolute error",
            labels=("Growth + volume", "Oxygen coupling"),
        )
    g = book.group(Q, "Hayes · 3C–E", HAYES, "frozen/q_coupling/ratios", "q_coupling")
    for panel, key, name in (
        ("C", "q_basal", "Basal respiration ratio"),
        ("D", "q_leak", "Residual respiration ratio"),
    ):
        g.pair(
            key,
            name,
            DEVELOPMENT,
            "ratio",
            "scenario",
            "reference",
            "capacity",
            "Deficient divided by supplemented. Linked and residual oxygen use from this experiment informed the model. This is a fit check after a substrate wash.",
            panel=panel,
            n=1,
            field="abs_error",
            stat="Absolute error",
            rival="fraction",
            labels=("Fixed response", "Capacity + leak", "Leak only"),
        )
    g = book.group(Q, "Hayes · 3K, M", HAYES, "q_coupling/contrasts", "q_coupling_release")
    for panel, key, name, note in (
        (
            "K",
            "q_efficiency",
            "ATP/O ratio across q conditions",
            "The two bar heights overlap at the reading resolution. Permeabilized glutamate and malate differ from the intact-cell medium.",
        ),
        (
            "M",
            "q_atp",
            "ATP-associated light after q depletion",
            "Whole-well ATP proxy. No matched cell count or absolute light calibration. The oxygen-coupling model predicts the wrong direction and remains optional.",
        ),
    ):
        g.pair(
            key,
            name,
            TRANSFER,
            "ratio",
            "scenario",
            "reference",
            "capacity",
            note,
            panel=panel,
            primary="1",
            n=1,
            stat="Absolute error",
            rival="fraction",
            labels=("Fixed response", "Capacity + leak", "Leak only"),
        )

    url = "https://doi.org/10.1093/nar/23.13.2488"
    for stage, folder, commands in (
        (TRANSFER, "first", "langgut langgut_release"),
        (DEVELOPMENT, "clock", "langgut_conditions langgut_release"),
    ):
        g = book.group(Q, "Langgut · Fig. 1", url, f"langgut/{folder}_metrics", commands)
        for o in (21, 7):
            for endpoint, key, label, unit in (
                ("q_whole_nM", "base", "Free q", "nM"),
                ("Q_fraction", "bound", "Modified tRNA", "fraction"),
            ):
                clock = folder == "clock"
                note = (
                    "Dose on day 2 or 4, with a shared day-2 feed. Corrected chronology after opening the data. "
                    if clock
                    else "Frozen comparison. Both arms modeled at the same age. The older medium arm misses two days of growth. "
                )
                note += (
                    "Protein-free extracts compared with free q per whole-cell volume. Recovery and effective volume unknown. "
                    if key == "base"
                    else "Guanine acceptance converted to bulk Q occupancy. Assumes equal response per unmodified molecule. "
                )
                note += (
                    "The 7% O₂ arm has no explicit serum response."
                    if o == 7
                    else "Each arm has a different feeding schedule."
                )
                g.pair(
                    f"s3_{folder}_{key}_{o}",
                    f"{label} at {o}% O₂ · "
                    + ("corrected clock" if clock else "original forecast"),
                    stage if o == 21 or clock else LIMIT,
                    unit,
                    "scenario",
                    "reference",
                    "late",
                    note,
                    rival="pulse" if clock else "instant",
                    labels=(
                        "Reference",
                        "Late preparation",
                        "Short pulse"
                        if clock
                        else ("Extracellular level" if key == "base" else "All modified"),
                    ),
                    oxygen=o,
                    arm="all",
                    endpoint=endpoint,
                )

    g = book.group(
        Q, "Langgut · Fig. 2", url, "q_rescue/metrics", "q_activity q_rescue q_rescue_release"
    )
    for key, description, endpoint, protocol in (
        ("s3_tpa", "TPA-induced change in modified tRNA", "TPA", "caption"),
        ("s3_stimuli", "All four changes from q alone", "delta", "caption"),
        ("s3_occupancy", "Modified tRNA in all five arms", "occupancy", "caption"),
        ("s3_methods", "TPA contrast under Methods timing", "TPA", "methods"),
    ):
        g.pair(
            key,
            description,
            TRANSFER if key == "s3_tpa" else LIMIT,
            "fraction",
            "model",
            "unchanged",
            "fresh",
            "Fig. 1 supplied active fractions. The TPA direction was known. All stimuli get the same fresh-medium activity. "
            "The caption gives 150 nM for 8 h. Methods give 300 nM for 24 h. The discrepancy changes the prediction substantially.",
            endpoint=endpoint,
            protocol=protocol,
            rival="complete",
            labels=("No restoration", "Fresh activity", "Full activity"),
        )
    g = book.group(
        Q, "Langgut · Fig. 1", url, "q_rescue/activity_metrics", "q_activity q_rescue_release"
    )
    for key, title, endpoint, unit in (
        ("s3_gate_free", "Free q after delayed addition at 7% O₂", "q_whole_nM", "nM"),
        (
            "s3_gate_bound",
            "tRNA modification after delayed addition at 7% O₂",
            "Q_fraction",
            "fraction",
        ),
    ):
        g.pair(
            key,
            title,
            DEVELOPMENT,
            unit,
            "scenario",
            "intact",
            "low_activity",
            "Fit only the 24 h modified fraction. Reduced TGT activity misses the high free-q pool. Removing SLC35F2 still allows residual transport and tRNA exchange.",
            endpoint=endpoint,
            oxygen=7,
            arm="b",
            rival="carrier_off",
            labels=("Unregulated", "Activity fit", "Carrier off"),
        )

    g = book.group(Q, "Zhang · S2D", ZHANG, "integrated/pulse_scores", "integrated")
    g.pair(
        "asn_low",
        "Asn after a 10 nM q pulse",
        DEVELOPMENT,
        "fraction",
        "scenario",
        "finite_export",
        "finite",
        "The initial pilot reserved this series. All subsequent four-family revisions treat it as development. "
        "The comparison here changes the loss and export assumptions within the later connected model.",
        dose_nM=10,
        form="Asn",
        rival="renewal",
        labels=("With export", "Short pulse", "With turnover"),
    )
    g = book.group(Q, "Zhang · S3", ZHANG, "integrated/pulse_comparison", "integrated")
    g.pair(
        "q_joint_s3",
        "Unconjugated Q in the connected cell",
        DEVELOPMENT,
        "fraction",
        "scenario",
        "quasi_buffered",
        "finite",
        "Use the band signal assigned to Q before sugar addition on Asp and Tyr. Four curves with their own initial values. The same curves informed the processing rates.",
        group="S3_plain",
        field="curve_mae",
        n="targets",
        labels=("Buffered", "Finite bath"),
    )
