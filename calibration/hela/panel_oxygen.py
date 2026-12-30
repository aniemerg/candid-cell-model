"""Oxygen-related adaptation and PI-positive cell fractions."""

from .ledger import OXYGEN, TRANSFER, DEVELOPMENT, LIMIT, OMISSION
from .panel_growth import CCL2

LIU = "https://doi.org/10.3390/ijms23020989"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186370"
CHACHAMI = "https://doi.org/10.1074/mcp.RA119.001401"
BOUSQUET = "https://doi.org/10.1155/2015/678527"
LEVY = "https://doi.org/10.1038/s41467-024-48386-y"


def add(book):
    g = book.group(OXYGEN, "HeLa · GSE186370", GEO, "hypoxia/rna_metrics", "hypoxia_release")
    g.pair(
        "rna_oxygen",
        "RNA after one hour at 1% oxygen",
        OMISSION,
        "log₂ ratio",
        "scenario",
        "control",
        "full",
        "The 24 h responses set effective transcription with unchanged decay. The 1 h libraries were processed after freezing. Shared baseline and unknown absolute transcript scale.",
        subset="all",
        rival="half",
        labels=("O₂ only", "Full RNA response", "Half log response"),
    )
    for base, key, label, note in (
        (
            "available",
            "protein_oxygen",
            "Protein after 48 h at 1% oxygen",
            "Use all measured groups with a unique gene match, including those detected once. The pre-existing 48 h trajectories were used in a later identified comparison. The half-response alternative varies across the two lysates.",
        ),
        (
            "both",
            "protein_both",
            "Proteins quantified in both lysates",
            "Same study, restricted to both label orientations. Geometric mean of normalized hypoxia to normoxia ratios. The model assumes a high-glucose medium and equal protein mass.",
        ),
        (
            "1",
            "protein_swap1",
            "First SILAC label orientation",
            "Whole-lysate input, excluding SUMO immunoprecipitates. Compare against the other orientation to assess reproducibility.",
        ),
        (
            "2",
            "protein_swap2",
            "Swapped SILAC labels",
            "The second heavy/light ratio is inverted to maintain hypoxia over normoxia. The available gene set differs across replicates.",
        ),
    ):
        g = book.group(
            OXYGEN,
            "Chachami · lysate",
            CHACHAMI,
            f"hypoxia/lysate_{base}_metrics",
            "hypoxia_lysate",
        )
        g.pair(
            key,
            label,
            TRANSFER if base == "available" else LIMIT,
            "log₂ ratio",
            "scenario",
            "control",
            "full",
            note,
            subset="all",
            rival="half",
            labels=("O₂ only", "Full RNA response", "Half log response"),
        )
    g = book.group(
        OXYGEN, "Bousquet · S1", BOUSQUET, "hypoxia/regulated_metrics", "hypoxia_selected"
    )
    g.pair(
        "protein_regulated",
        "Selected protein responses at 72 h",
        LIMIT,
        "log₂ ratio",
        "scenario",
        "control",
        "full",
        "HeLa P, 1% versus 19%. The table reports only regulated proteins. This selection favors nonzero predictions. Two transporters map by gene name. PKM isoforms are pooled.",
        subset="all",
        rival="direct_RNA",
        labels=("O₂ only", "Full RNA response", "Use RNA directly"),
    )
    g = book.group(OXYGEN, "Liu · 3A, B, D", LIU, "frozen/hypoxia/ratios", "hypoxia_transfer")
    for name in ("glucose", "lactate", "glutamine"):
        g.pair(
            "oxygen_" + name,
            name.capitalize() + " response at 1% versus 21% O₂",
            DEVELOPMENT,
            "rate ratio",
            "scenario",
            "control",
            "full",
            "TKG0331 vehicle, nominal 5.55 mM glucose and 4 mM glutamine with daily feeding. Assumes mean cell count over hours 48–72. Normoxic Gln use set transport capacity.",
            name=name,
            n=1,
            field="absolute",
            stat="Absolute error",
            rival="adaptive",
            labels=("O₂ only", "Full RNA response", "RNA + adaptive"),
        )
    g = book.group(OXYGEN, "Liu · 3A, B", LIU, "frozen/hypoxia/levels", "hypoxia_transfer")
    for name in ("glucose", "lactate"):
        g.pair(
            "hypoxia_" + name,
            name.capitalize() + " rate at 1% oxygen",
            DEVELOPMENT,
            "nmol / 10⁶ cells / min",
            "scenario",
            "control",
            "full",
            "Observed low oxygen rates motivated the RNA extension. The adaptive alternative changes the rate in ambient oxygen as well. The collection denominator is uncertain.",
            name=name,
            basis="mean",
            oxygen_percent=1,
            start_h=48,
            end_h=72,
            n=1,
            field="absolute",
            stat="Absolute error",
            rival="adaptive",
            labels=("O₂ only", "Full RNA response", "RNA + adaptive"),
        )
    g = book.group(
        OXYGEN,
        "Ramírez-Peinado · 1A/B",
        "https://doi.org/10.1074/jbc.M113.490581",
        "frozen/survival_revision/development",
        "survival_revision",
    )
    g.pair(
        "pi_fit",
        "PI-positive events after 16 and 24 h",
        DEVELOPMENT,
        "fraction",
        "scenario",
        "late_loss",
        "stain",
        "25 versus 0 mM glucose, 2 mM glutamine, no 3-MA. Fit two rates to four means of recovered cells. The first loss scale came from a separate count decline.",
        rival="no_loss",
        labels=("Count-derived loss", "Staining fit", "No loss"),
    )
    g = book.group(OXYGEN, "Levy · 1B", LEVY, "survival/metrics", "survival_release")
    g.pair(
        "pi_transfer",
        "PI-positive events after 48 h",
        TRANSFER,
        "fraction",
        "scenario",
        "late_loss",
        "stain",
        "Complete medium versus 1 mM glucose with no added pyruvate. Three wells or experiments per arm averaged once. Starting density, medium and recovery remain important uncertainties.",
        rival="no_loss",
        labels=("Count-derived loss", "Staining fit", "No loss"),
    )
    g.pair(
        "pi_difference",
        "Excess staining under glucose limitation",
        TRANSFER,
        "fraction",
        "scenario",
        "late_loss",
        "stain",
        "Same two arm means, one contrast. Assumed 100,000 cells/mL and retention of all dead cells. The rival includes loss of recovered events with a 12 h half-life.",
        field="treatment_mae",
        n=1,
        stat="Absolute error",
        rival="clear_fit",
        labels=("Count-derived loss", "Staining fit", "Assumed clearance"),
    )
    g = book.group(OXYGEN, "CCL-2 · 1", CCL2, "viable_counts/metrics", "viable_counts")
    g.pair(
        "viable_counts",
        "Live concentrations after adding cell loss",
        DEVELOPMENT,
        "log₂ fold",
        "scenario",
        "adaptive_arrest",
        "adaptive_stain",
        "Six post-anchor counts in two arms. The low-glucose endpoint improves only partly and other errors grow. The observed count’s viability definition is unknown.",
        group="log2_concentration",
        labels=("Arrest only", "PI-calibrated loss"),
    )

    g = book.group(OXYGEN, "HeLa · GSE186370", GEO, "onset/scores", "onset")
    g.pair(
        "induction_fit",
        "Time constant for early RNA induction",
        DEVELOPMENT,
        "log₂ ratio",
        "tau_h",
        0,
        0.7,
        "Refit after opening the 1 h data. Fixed-growth analytic approximation. A first-order ramp gives a best time constant of 42 min on the chosen grid. Omitting individual genes gives 36 to 54 min.",
        labels=("Immediate", "42 min response"),
        subset="all",
    )
    wang = "https://doi.org/10.1080/15476286.2020.1804697"
    g = book.group(
        OXYGEN, "Wang · RNA-seq", wang, "onset/time_summary", "onset_transfer onset_release"
    )
    for panel, key, label in (
        ("all", "wang_time", "RNA at 6, 12 and 24 h"),
        ("glycolysis", "wang_glycolysis", "Glycolytic RNA at 6, 12 and 24 h"),
    ):
        g.pair(
            key,
            label,
            TRANSFER if panel == "all" else LIMIT,
            "log₂ ratio",
            "scenario",
            "oxygen",
            "step",
            "Input RNA libraries in GSE141941, 1% vs 20% O₂. Time points share one normoxia denominator. Fit the response to another study. The 42 min variant was the primary timing challenge. All three levels are reported.",
            rival="onset",
            labels=("O₂ only", "Immediate", "42 min response"),
            panel=panel,
            stat="Mean of three MAEs",
        )
    g = book.group(
        OXYGEN, "Wang · RNA-seq", wang, "onset/time_metrics", "onset_transfer onset_release"
    )
    for t in (6, 12, 24):
        g.pair(
            "wang_" + str(t),
            f"Induction delay · RNA at {t} h",
            TRANSFER,
            "log₂ ratio",
            "scenario",
            "step",
            "onset",
            "Same 36 genes as the three-time comparison. Both candidates are anchored to the 24 h ratio from an independent study. The early peaks of HK2 and SLC2A1 exceed both curves.",
            rival="oxygen",
            labels=("Immediate", "42 min response", "O₂ only"),
            panel="all",
            hours=t,
        )

    # Model revision after the Wang response was known. All panels in
    # this block are development, even if an earlier comparator was frozen.
    for table, key, endpoint, author, url, subset in (
        (
            "wang_groups",
            "hif_rna",
            "Transient HIF signal · RNA, 6–24 h",
            "Wang · RNA-seq",
            wang,
            {"panel": "all"},
        ),
        (
            "wang_entry",
            "hif_entry",
            "Glucose entry and phosphorylation · RNA",
            "Wang · RNA-seq",
            wang,
            {"panel": "entry", "hours": 0},
        ),
        (
            "wang_entry",
            "hif_remainder",
            "RNA outside the three selected genes",
            "Wang · RNA-seq",
            wang,
            {"panel": "others", "hours": 0},
        ),
        (
            "early_metrics",
            "hif_early",
            "RNA one hour after the oxygen switch",
            "HeLa · GSE186370",
            GEO,
            {"subset": "all"},
        ),
        (
            "48h_metrics",
            "hif_lysate",
            "Protein in whole-cell lysates at 48 h",
            "Chachami · lysate",
            CHACHAMI,
            {"subset": "all"},
        ),
        (
            "72h_metrics",
            "hif_selected",
            "Selected regulated proteins at 72 h",
            "Bousquet · S1",
            BOUSQUET,
            {"subset": "all"},
        ),
    ):
        g = book.group(OXYGEN, author, url, "hif/" + table, "hif_response")
        g.pair(
            key,
            endpoint,
            DEVELOPMENT,
            "log₂ ratio",
            "scenario",
            "full",
            "entry",
            "The Bagnall HIF–PHD reporter model supplies a pulse. The three entry genes were chosen after seeing the Wang residuals. The broader pulse applies to all induced glycolysis genes. Earlier protein and RNA readouts are reused.",
            rival="hif",
            labels=("Immediate", "Pulse at entry", "Broader pulse"),
            **subset,
        )
