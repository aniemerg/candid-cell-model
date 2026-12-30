"""Compare responses to earlier medium conditions on distinct measurement scales."""

from .ledger import DEVELOPMENT, LIMIT, ENERGY, GROWTH, OXYGEN, Q, one

MARIN = "https://doi.org/10.1111/febs.12864"
SINGH = "https://doi.org/10.1038/s41388-019-0975-3"
CCL2 = "https://doi.org/10.3390/sci7030105"

HISTORY = {
    "medium": (
        "Remaining glucose at 12 h",
        "mM",
        "At each transport setting the 25 mM culture supplies the effective cell density. Only the two lower starting concentrations are scored.",
    ),
    "store": (
        "Glycogen after glucose conditioning",
        "nmol equivalents / mg",
        "After 24 h with renewal at 12 h. This comparison retains the earlier 19 pg glycogen scale. The absolute carrier activity gives a smaller replete pool.",
    ),
    "zero": (
        "Lactate without added glucose",
        "nmol / min / mg",
        "Ten-minute slope after preincubation. Net LDH extent includes intracellular lactate. Slightly negative predictions indicate consumption.",
    ),
    "five": (
        "Lactate in a common 5 mM bath",
        "nmol / min / mg",
        "Each prior glucose history is followed by transfer to the same assay concentration. Changing transporter kinetics alone fails to explain the higher rate after severe limitation.",
    ),
    "memory": (
        "Lactate response to prior limitation",
        "ratio",
        "2.5 mM history divided by 25 mM history at the same 5 mM assay glucose. The measured contrast is reversed in the model. These two values also contribute to the absolute-rate comparison.",
    ),
}


def add(book):
    g = book.group(
        Q,
        "Langgut · fresh medium",
        "https://doi.org/10.1093/nar/23.13.2488",
        "q_transient/metrics",
        "q_transient",
    )
    for o in (21, 7):
        for label, key, unit, title in (
            ("base", "q_whole_nM", "nM", "Free q"),
            ("bound", "Q_fraction", "fraction", "Q occupancy"),
        ):
            g.pair(
                f"fresh_{label}_{o}",
                f"{title} after fresh medium · {o}% O₂",
                DEVELOPMENT,
                unit,
                "scenario",
                "constant",
                "joint",
                "Fresh arm only. Both curves were known. The 21% 24 h occupancy set late TGT availability separately for each law and is excluded from scoring. "
                "The early pattern informed a 1 h TGT pulse and 2 h carrier pulse. Use the same parameters at 7%. "
                "The nominal whole-cell extract concentration is distinct from cytosolic free q.",
                oxygen=o,
                endpoint=key,
                rival="carrier" if label == "base" else "exchange",
                labels=(
                    "Constant activity",
                    "Two pulses",
                    "Carrier only" if label == "base" else "TGT only",
                ),
            )
    g = book.group(
        ENERGY,
        "Marín-Hernández · HeLa",
        MARIN,
        "conditioning/metrics",
        "conditioning conditioning_release",
    )
    for k, (desc, unit, note) in HISTORY.items():
        g.pair(
            "history_" + k,
            desc,
            DEVELOPMENT,
            unit,
            "scenario",
            "utilization",
            "matched",
            note
            + " The matched carrier retains fed net uptake at 10 mM. The measured alternative uses the 25 mM study capacity in all arms.",
            measure=k,
            rival="measured",
            labels=("Net uptake", "Matched GLUT", "Measured GLUT"),
        )
    for domain, source, url, key, endpoint, name, unit in (
        (GROWTH, "Singh · 4A", SINGH, "fold", "fold", "Expansion at 72 h", "log₂ fold"),
        (
            GROWTH,
            "Singh · 4A",
            SINGH,
            "ratio",
            "ratio",
            "Glucose response of viable counts",
            "log₂ fold",
        ),
        (
            GROWTH,
            "CCL-2 · 1",
            CCL2,
            "counts",
            "counts",
            "Cell concentrations at 48–96 h",
            "log₂ fold",
        ),
        (
            OXYGEN,
            "Levy · 1B",
            "https://doi.org/10.1038/s41467-024-48386-y",
            "pi",
            "levy",
            "PI staining at 48 h",
            "fraction",
        ),
        (
            OXYGEN,
            "Ramírez-Peinado · 1",
            "https://doi.org/10.1074/jbc.M113.490581",
            "pi_fit",
            "ramirez",
            "PI staining at 16 and 24 h",
            "fraction",
        ),
    ):
        g = book.group(domain, source, url, "glucose_entry/metrics", "glucose_entry")
        g.pair(
            "carrier_" + key,
            name + " · GLUT transfer",
            DEVELOPMENT,
            unit,
            "scenario",
            "utilization",
            "measured",
            "Replace net utilization and linear return by a reversible carrier with activity measured in a separate HeLa study. "
            "Retain the same ATP feedback and mortality. The matched rival changes the affinity while preserving reference net uptake.",
            endpoint=endpoint,
            rival="matched",
            labels=("Net uptake", "Measured GLUT", "Matched GLUT"),
        )
        old = one(g.path, scenario="utilization", endpoint=endpoint)
        if key in ("pi", "pi_fit"):
            g = book.group(domain, source, url, "glucose_support/metrics", "glucose_support")
            right = one(g.path, scenario="partial", endpoint=endpoint)
            rival = one(g.path, scenario="growth", endpoint=endpoint)
            note = "The glucose-sensitive growth request is overlaid on the existing HK response. The staining studies use unrestricted fed growth, so there is no net rate to correct."
            other = "Growth proxy"
        else:
            g = book.group(domain, source, url, "net_counts/metrics", "net_counts")
            right = one(g.path, scenario="net_partial", endpoint=endpoint)
            rival = one(g.path, scenario="net_utilization", endpoint=endpoint)
            note = "Treat a prior imaging slope as net growth. Add the basal hazard once to obtain gross synthesis and limit half of the request by relative surface carrier occupancy. "
            note += "The revised formulation followed observation of these residuals. The rival corrects the count slope only."
            other = "Net correction"
        if not old["n"] == right["n"] == rival["n"]:
            raise ValueError(key)
        g.values(
            "support_" + key,
            name + " · biosynthetic demand",
            LIMIT if key.startswith("pi") else DEVELOPMENT,
            old["n"],
            unit,
            ("Earlier request", old["mae"]),
            ("Partial limit", right["mae"]),
            note,
            rival=(other, rival["mae"]),
            extra=("glucose_entry/metrics",),
        )

    zg = "https://doi.org/10.1261/rna.075556.120"
    bt = "https://doi.org/10.1073/pnas.2425364122"
    for endpoint, title, note in (
        (
            "asn",
            "Asn at 10 nM · surface activity",
            "Nine post-dose measurements. These also contribute to the four-family comparison.",
        ),
        (
            "pulse",
            "Four tRNA families · surface activity",
            "Each post-dose sample at 10 and 1000 nM counts once. Includes the original retrospective challenge.",
        ),
        (
            "gel",
            "Apparent His and Asn modification at 48 h",
            "Apparent fractions from processed APB gels. Boundary values and band intensities are approximate.",
        ),
        (
            "medium",
            "Medium analytes at 48 h",
            "Includes measured products. Weighting errors in pmol gives the largest doses considerable influence.",
        ),
        (
            "cytosol",
            "Cytosolic analytes at 48 h",
            "Whole-well amounts of the indicated analytes. A missing peak has unknown amount.",
        ),
    ):
        early = endpoint in ("asn", "pulse")
        g = book.group(
            Q,
            "Zhang · S2" if early else "Burtnyak · S9–10",
            zg if early else bt,
            "q_surface/metrics",
            "q_surface",
        )
        g.pair(
            "surface_" + endpoint,
            title,
            DEVELOPMENT,
            "fraction" if early or endpoint == "gel" else "pmol",
            "scenario",
            "constant",
            "traffic",
            note
            + " Starting with the common cell, raise SLC35F2 transport per accessible chain by 75% and allow ligand-dependent removal from the surface. "
            "The fixed fast alternative keeps the increase without redistribution. All outcomes were known.",
            endpoint=endpoint,
            form="q" if early else "all",
            rival="fast",
            labels=("Common cell", "Redistribution", "Fixed fast"),
        )
    g = book.group(Q, "Burtnyak · S9–10", bt, "q_recovery/metrics", "q_surface q_recovery")
    for form, molecule in (("q", "Queuine"), ("Q", "Queuosine")):
        for k in ("ratio", "cytosol"):
            medium = k == "ratio"
            g.pair(
                f"recovery_{'base' if form == 'q' else 'nucleoside'}_{k}",
                molecule + (" in medium · WT / KO" if medium else " in cytosol · WT − KO"),
                DEVELOPMENT,
                "ratio" if medium else "pmol",
                "scenario",
                "constant",
                "traffic",
                (
                    "A common recovery multiplier cancels in the medium ratio. A genotype-specific loss would remain. "
                    if medium
                    else "Subtract the observed SLC35F2 knockout amount from WT. The model allows residual q entry but misses the small positive Q signal in the knockout. "
                )
                + "Match the supplied form and initial dose after 48 h in 2 mL. Cell counts are assumed equal at seeding. Only marked pairs enter. "
                "The weaker alternative halves the extra internalization rate.",
                initial_cells="543243.1955",
                endpoint=k,
                form=form,
                rival="weaker",
                labels=("Common cell", "Redistribution", "Half redistribution"),
            )

    g = book.group(
        Q, "Hung · 4H–I", "https://doi.org/10.1093/nar/gkac1231", "q_salvage/metrics", "q_salvage"
    )
    for k, title in (
        ("nucleotide", "Cytosolic Q-5′MP in QNG1 knockout"),
        ("ko", "QNG1 knockout · medium and cell extract"),
        ("wt", "Wild type · medium and cell extract"),
    ):
        g.pair(
            "salvage_" + k,
            title,
            DEVELOPMENT,
            "pmol",
            "scenario",
            "original",
            "hung",
            "At 24 h with 250 nM Q. The original forecast assumed 250,000 initial cells. The two connected simulations use an effective 543,243 derived from knockout Q plus Q-5′MP. "
            "The knockout fit also supplies phosphorylation and assumes no Q export. Changing the cell physiology means it need no longer match exactly. WT did not set that rate. "
            "The nucleotide is part of the knockout panel. Only visible bars enter.",
            rival="shared",
            labels=("First forecast", "KO calibration", "Common cell"),
            endpoint=k,
        )
    g = book.group(Q, "Burtnyak · S9–10", bt, "q_exit/genotype", "q_exit")
    for form, label in (("q", "Queuine"), ("Q", "Queuosine")):
        g.pair(
            "exit_" + label.lower(),
            label + " in medium · exit sensitivity",
            LIMIT,
            "ratio",
            "scenario",
            "constant_0",
            "constant_50",
            "WT / SLC35F2 knockout. Retain a total 0.9/h free-base exit rate. Divert 0%, 50% or 100% to a cumulative unobserved pool. The experiment does not identify a chemical fate. "
            "The ratio shares the same markers as the carrier comparison. Q can change indirectly through competition and recycling.",
            rival="constant_100",
            labels=("Return all", "Return half", "Return none"),
            form=form,
            endpoint="ratio",
        )
    for endpoint, description in (
        ("gel", "His and Asn gels"),
        ("medium", "Medium analytes"),
        ("cytosol", "Cell extracts"),
        ("pulse", "Four-family pulse"),
    ):
        early = endpoint == "pulse"
        g = book.group(
            Q,
            "Zhang · S2" if early else "Burtnyak · S9–10",
            zg if early else bt,
            "q_specific/metrics",
            "q_specific",
        )
        for form, label in (("q", "base"), ("Q", "nucleoside")):
            if early and form == "Q":
                continue
            g.pair(
                f"routes_{endpoint}_{label}",
                description + " · " + form + " supplied",
                DEVELOPMENT,
                "fraction" if early or endpoint == "gel" else "pmol",
                "scenario",
                "constant",
                "specific",
                "Combine the earlier QNG1 knockout calibration with 75% faster transport of free q alone. "
                "The rival changes only q entry. All use the same SLC35F2 abundance, one competing carrier and a separate residual q route. "
                "The label names the supplied compound. A well can contain multiple measured products. These observations also enter the surface comparison.",
                form=form,
                endpoint=endpoint,
                rival="base_fast",
                labels=("Common cell", "Combined", "q speed only"),
            )
