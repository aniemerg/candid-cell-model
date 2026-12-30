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
