"""Separate single-cell growth, age conditioning and culture-level cell counts."""

from .ledger import GROWTH, TRANSFER, DEVELOPMENT, LIMIT

LIU = "https://doi.org/10.1073/pnas.2002152117"
GINZBERG = "https://doi.org/10.7554/eLife.26957"
WET = "https://doi.org/10.1038/s41467-024-46056-7"
COUNTS = "https://doi.org/10.1038/s42003-026-10272-2"
CCL2 = "https://doi.org/10.3390/sci7030105"


def add(book):
    g = book.group(GROWTH, "Liu · QPM experiment 4", LIU, "growth/transfer", "growth")
    g.pair(
        "dry_mass",
        "Living cell dry mass after age 3 h",
        TRANSFER,
        "fractional error",
        "model",
        "reference",
        "allometric",
        "A whole imaging experiment held out. Average each cell’s relative error first. Later frames stop when the observed lineage divides. Dry mass includes more than protein.",
        field="cell_mean_mape",
        n="cells",
        stat="MAPE",
        rival="linear",
        labels=("Reference", "Allometric", "Linear"),
    )
    g.pair(
        "division",
        "Division age from early dry mass",
        TRANSFER,
        "h",
        "model",
        "reference",
        "allometric",
        "Same 37 cells. Timing is a separate conditional size clock. The population solver does not explicitly simulate mitotic events.",
        field="division_mae_h",
        n="cells",
        rival="timer",
        labels=("Reference", "Size + growth", "Timer"),
    )
    g = book.group(GROWTH, "Liu · faster sampling", LIU, "early_growth/transfer", "early_growth")
    for key, label, field, unit, stat in (
        ("dry_cohort", "Dry mass after age 6 h", "mean_cell_mape", "fractional error", "MAPE"),
        (
            "division_cohort",
            "Division age after a 3 h observation window",
            "division_mae_h",
            "h",
            "MAE",
        ),
    ):
        g.pair(
            key,
            label,
            field=field,
            stage=LIMIT,
            unit=unit,
            axis="model",
            left="reference",
            right="cohort_size",
            note="120 of 143 cells have eligible early measurements. The cohort correction uses the early growth of other cells in the same experiment. Single-cell deployment need not have these inputs.",
            stat=stat,
            n="cells",
            rival="previous",
            labels=("Reference", "Cohort + size", "Previous fit"),
        )
    g = book.group(
        GROWTH,
        "Zlotek-Zlotkiewicz · 1C",
        "https://doi.org/10.1083/jcb.201505056",
        "volume/scores",
        "volume",
    )
    g.pair(
        "volume",
        "Whole-cell volume over one cycle",
        LIMIT,
        "fractional error",
        "mode",
        "constant",
        "balanced",
        "Forty observations from a single illustrated cell. The first and 16 h values anchor some curves. A line between anchors is a strong comparator.",
        water=False,
        n="n_graph_points",
        rival="linear",
        field="mean_absolute_relative_error",
        stat="MAPE",
        labels=("Fixed volume", "Balanced growth", "Linear"),
    )
    g = book.group(GROWTH, "Ginzberg · 2", GINZBERG, "size/scores", "size_release")
    g.pair(
        "size",
        "Cell protein signal by age",
        DEVELOPMENT,
        "fractional error",
        "model",
        "constant",
        "balanced",
        "Protein-associated stain, scaled to the first age bin. Nine subsequent bins are correlated. This does not establish absolute protein mass.",
        field="mean_mape",
        stat="MAPE",
        rival="linear",
        labels=("Constant", "Balanced growth", "Linear"),
    )
    g = book.group(
        GROWTH, "Ginzberg · 1", GINZBERG, "size_transfer/average", "size_transfer_release"
    )
    for key, title, field, stat in (
        ("age_transfer", "Mean protein signal by age", "mean_mape", "MAPE"),
        ("age_cv", "Variation in protein signal by age", "cv_mae", "MAE"),
    ):
        g.pair(
            key,
            title,
            TRANSFER,
            "fraction" if stat == "MAE" else "fractional error",
            "model",
            "balanced",
            "extra_variation",
            "Three source arrays retained after possible overlap exclusion. Equal weight per experiment. The model includes age-dependent selection and borrowed additional dispersion.",
            n="experiments",
            field=field,
            stat=stat,
            min_n=0,
            rival="same_study",
            labels=("Balanced growth", "Added variation", "Same-study curve"),
        )
    g = book.group(GROWTH, "Herzog · 1c", WET, "wet_transfer/average", "wet_transfer")
    for key, title, field, unit, stat, rival in (
        ("wet_mass", "Distribution of wet mass", "W1_ng", "ng", "Wasserstein-1", "empirical"),
        ("wet_cv", "Variation in wet mass", "cv_mae", "fraction", "MAE", "lognormal"),
        ("wet_tail", "Wet mass at the 90th percentile", "p90_ng_mae", "ng", "MAE", "empirical"),
    ):
        g.pair(
            key,
            title,
            TRANSFER,
            unit,
            "model",
            "reference",
            "paired_events",
            "Coulter histograms 7 and 8, equal repeat weight. Distribution parameters fit on repeats 1–6. Published aggregate information was already available. Suspended cells and assumed mass density.",
            n="repeats",
            field=field,
            stat=stat,
            rival=rival,
            labels=("Reference volume", "Paired events", rival.capitalize()),
        )
    g = book.group(GROWTH, "MYPOP · 6c", COUNTS, "density/wt_metrics", "wt_release")
    g.pair(
        "density_wt",
        "WT expansion over 72 h",
        TRANSFER,
        "log₂ fold",
        "scenario",
        "unrestricted",
        "density",
        "Image object counts normalized to each starting signal. The earlier untreated panel set density and constant-growth parameters. The constant-rate rival wins on this panel.",
        compared="mean",
        rival="constant_72",
        labels=("Unrestricted", "Crowding", "Constant request"),
    )
    g = book.group(GROWTH, "CCL-2 · 1", CCL2, "glucose_counts/metrics", "glucose_counts_release")
    for key, title, group in (
        ("counts", "Cell concentrations at 48–96 h", "log2_concentration"),
        ("counts_ratio", "Expansion at 25 versus 5.55 mM glucose", "log2_expansion_contrast"),
    ):
        g.pair(
            key,
            title,
            DEVELOPMENT,
            "log₂ fold",
            "scenario",
            "unrestricted",
            "constant_72",
            "Each arm conditioned on its own 24 h concentration. The control used the corrected bar height. A large count loss in the low arm is missed. Initial density differs and medium renewal is unknown.",
            group=group,
            rival="fixed_6b",
            labels=("Unrestricted", "Earlier growth fit", "Exponential only"),
        )

    g = book.group(
        GROWTH,
        "Singh · 4A",
        "https://doi.org/10.1038/s41388-019-0975-3",
        "singh/metrics",
        "singh singh_release",
    )
    for key, endpoint, title in (
        ("singh_ratio", "ratio", "Viable counts relative to 25 mM glucose"),
        ("singh_fold", "fold", "Viable cell expansion at 72 h"),
    ):
        g.pair(
            key,
            title,
            TRANSFER if endpoint == "ratio" else LIMIT,
            "log₂ fold",
            "scenario",
            "constant",
            "stain",
            "Trypan blue, 1, 5 and 25 mM glucose. Same growth request with and without nutrient adaptation and PI-calibrated loss. "
            "The 25 mM comparison assumes a common denominator. Its interpretation as the initial count is uncertain. "
            "The model misses the 5 versus 25 mM difference. Seeding and medium per well are assumed.",
            rival="arrest",
            labels=("Fixed request", "Adaptation + loss", "Adaptation only"),
            endpoint=endpoint,
        )
