"""Rate, nucleotide and perturbation panels. Keep assays and normalizations explicit."""

from statistics import mean
from .ledger import ENERGY, TRANSFER, OMISSION, DEVELOPMENT, LIMIT, one, subset

JIN = "https://doi.org/10.1074/jbc.RA119.012312"
WANG = "https://doi.org/10.1038/s41467-022-33079-1"


def add(book):
    g = book.group(
        ENERGY,
        "Mulukutla · 3B",
        "https://doi.org/10.1371/journal.pone.0098756",
        "carbon/release_scores",
        "carbon_release carbon_revision",
    )
    g.pair(
        "carbon_hand",
        "Lactate across glucose histories",
        DEVELOPMENT,
        "mmol / 10⁹ cells / h",
        "model",
        "primary_shared_michaelis",
        "two_state_n4.0",
        "Ten 0–6 h slopes. The two-state law followed the release. The history-specific Michaelis rival was specified before seeing lactate.",
        stat="RMSE",
        field="rmse",
        rival="rival_history_michaelis",
        labels=("Shared uptake", "Two states", "History-specific"),
    )
    g.pair(
        "carbon_history",
        "High minus low glucose history",
        DEVELOPMENT,
        "mmol / 10⁹ cells / h",
        "model",
        "primary_shared_michaelis",
        "two_state_n4.0",
        "Five paired contrasts from the same slopes. Medium depletion and prior exposure are difficult to separate.",
        n=5,
        stat="RMSE",
        field="history_contrast_rmse",
        labels=("Shared uptake", "Two states"),
    )
    g = book.group(
        ENERGY,
        "Depaoli · 2C–F",
        "https://doi.org/10.1016/j.celrep.2018.09.027",
        "integrated/withdrawal_scores",
        "integrated",
    )
    g.pair(
        "atp_matrix",
        "Matrix sensor after glucose withdrawal",
        DEVELOPMENT,
        "relative signal",
        "model",
        "previous",
        "local_HK",
        "Serial image readings from a single trajectory. Local HK alters amplitude, but the modeled peak remains far too early. Sensor response is not a concentration.",
        rival="uncoupled_HK",
        labels=("Previous", "Local HK", "Cytosolic HK"),
    )
    g = book.group(
        ENERGY,
        "Rauter · 2a, 2e",
        "https://doi.org/10.3390/cells9102311",
        "energy_transfer/summary",
        "energy_transfer_release",
    )

    def optical(tag, lens):
        return one(g.path, model=tag, optics=lens)["mean_compartment_mae"]

    g.values(
        "atp_fret",
        "Cytosolic and mitochondrial ATP sensors",
        TRANSFER,
        12,
        "relative signal",
        ("Flat", optical("flat", "none")),
        ("Glucose switch", optical("nominal", "heated")),
        "Six post-switch points per compartment, each scaled to its own initial signal. The sensor calibration changes which compartment fits best.",
        rival=("Alternate optics", optical("nominal", "prior")),
    )
    g = book.group(
        ENERGY,
        "Peredox · 1A",
        "https://doi.org/10.1016/j.freeradbiomed.2023.06.020",
        "redox/revision",
        "redox_release",
    )
    g.values(
        "redox",
        "Redox sensor with varying lactate and pyruvate",
        OMISSION,
        8,
        "ps",
        ("Bath pH", one("redox/scores", model="bath_pH")["mae"]),
        ("Gain + pyruvate", one(g.path, model="gain_pyruvate")["mae"]),
        "Fit the optical mapping with one dose omitted. The same curves motivated the alternatives. A better optical fit does not identify the cellular NAD⁺ pool.",
        rival=("Gain alone", one(g.path, model="gain")["mae"]),
        extra=("redox/scores",),
    )
    g = book.group(
        ENERGY,
        "Niu · 2b",
        "https://doi.org/10.1186/s40170-018-0192-5",
        "inhibition/scores",
        "inhibition_release",
    )
    g.pair(
        "ldh_inhibit",
        "Six-hour lactate under LDH inhibition",
        TRANSFER,
        "vehicle ratio",
        "scenario",
        "no_effect",
        "nominal",
        "Two drugs, large uncertainty in intracellular access and isoform activity. The nominal differential effect is too strong. A simple half-output rule beats it.",
        rival="half_output",
        labels=("No effect", "LDH inhibition", "Half output"),
    )
    g = book.group(ENERGY, "Jin · 8A and Table 1", JIN, "pgk/metrics", "pgk_release")
    for m, key, title, unit in (
        ("cumulative", "pgk_amount", "Glucose and lactate time courses", "µmol / 10⁶ cells"),
        ("rates", "pgk_pair", "PGK depletion rate response", "ratio"),
        ("pool_ratio_core", "pgk_core", "Shared metabolite pool ratios", "ratio"),
    ):
        g.pair(
            key,
            title,
            DEVELOPMENT,
            unit,
            "scenario",
            "lumped",
            "reference",
            "HeLa 8 mM assay. Lower glycolysis separates PGK activity from net pathway flux. The time series and slopes are linked summaries.",
            glucose_mM=8,
            metric=m,
            labels=("Lumped pathway", "Explicit PGK"),
        )
    g = book.group(ENERGY, "Jin · Table 1", JIN, "pfk_response/grid", "pfk_response")
    for m, k, n, label in (
        ("upstream", "pgk_store", 3, "Storage above a PGK bottleneck"),
        ("pool_ratio_all", "pgk_panel", 11, "Expanded PGK pool ratios"),
    ):
        x = one("pgk/metrics", scenario="reference", glucose_mM=8, metric=m)
        z = one(g.path, scenario="reference_A1_D0_P0.1")
        g.values(
            k,
            label,
            DEVELOPMENT,
            n,
            "ratio",
            ("Original PFK", x["mae"]),
            ("PFK effectors", z[m]),
            "Allow storage, adenylate regulation and 10% effective PGK capacity. These settings are hypotheses. Grouped pools and assumed equilibria reduce independence.",
            extra=("pgk/metrics",),
        )
    g = book.group(ENERGY, "Jin · 11–13", JIN, "pgk_transfer/metrics", "pgk_transfer_release")
    z = one(g.path, scenario="primary", metric="rate_ratio", panel="all")
    g.values(
        "pgk_transfer",
        "PGK effects across media and density",
        TRANSFER,
        z["n"],
        "ratio",
        ("Lumped pathway", one(g.path, scenario="lumped", metric="rate_ratio", panel="all")["mae"]),
        ("Revised pathway", z["mae"]),
        "Twenty-two rate ratios across eleven conditions in the same publication. No-change is effectively tied. The direction of the overall effect was known.",
        rival=("No change", z["no_response_mae"]),
    )
    g.pair(
        "pgk_transfer_abs",
        "Concentrations converted to amount per cell",
        TRANSFER,
        "µmol / 10⁶ cells",
        "scenario",
        "lumped",
        "primary",
        "Twelve identifiable 8 mM markers in Fig 11B–C. Absolute use is underestimated even when relative rates are preserved.",
        metric="umol_million",
        panel=11,
        labels=("Lumped pathway", "Revised pathway"),
    )
    g = book.group(ENERGY, "Wang · 2c", WANG, "fuel_response/metrics", "fuel_response")
    g.pair(
        "atp_acute",
        "One-hour glucose and glycogen challenge",
        DEVELOPMENT,
        "nmol ATP / mg",
        "scenario",
        "extract",
        "feedback_1",
        "Four glucose doses, with and without a phosphorylase inhibitor. The high initial ATP pool and Gln supply are conditional. The model underestimates inhibitor effects.",
        assay="ATP",
        labels=("Fixed demand", "ATP feedback"),
    )
    g = book.group(ENERGY, "Wang · 2c", WANG, "fuel_response/paired_folds", "fuel_response")

    def omitted(**where):
        return mean(float(r["test_mae"]) for r in subset(g.path, **where))

    g.values(
        "atp_omitted",
        "Paired glucose-dose omissions",
        OMISSION,
        6,
        "relative ATP",
        ("Fixed demand", omitted(scenario="extract")),
        ("Training selection", omitted(selected=1)),
        "Leave out each non-reference dose including both treatments. The 5 mM control remains the denominator. Three folds, not six independent experiments.",
    )
    g = book.group(ENERGY, "Wang · 2c", WANG, "adaptation_grid/acute_metrics", "adaptation_grid")
    g.pair(
        "adaptive_acute",
        "Acute tradeoff from slower adaptation",
        DEVELOPMENT,
        "nmol ATP / mg",
        "scenario",
        "original",
        "coupled",
        "The same measurements as the acute ATP panel. Adding the slow response and glycolytic reserve hurts this assay.",
        assay="ATP",
        labels=("ATP feedback", "Adaptive"),
    )
    g = book.group(
        ENERGY,
        "Gavaldà-Navarro · 3d",
        "https://doi.org/10.1098/rsob.150108",
        "adaptation_grid/hant_metrics",
        "adaptation_grid",
    )
    g.pair(
        "adaptive_day",
        "ATP after one day and synthase inhibition",
        DEVELOPMENT,
        "relative ATP",
        "scenario",
        "original",
        "coupled",
        "Normalize to the fed vehicle. Assume 30 minutes of exposure and full inhibition at both doses. The observed dose separation remains unresolved.",
        rival="lost_OCR",
        labels=("ATP feedback", "Adaptive", "Zero residual oxygen"),
    )
    for study, case, title, url, note in (
        (
            "mOGT",
            "reported_capacity",
            "Acidification after synthase block · NT control",
            "https://doi.org/10.1074/jbc.M116.726752",
            "Fig 5C/B. The published reserve conflicts with the difference between these means. The model uses protein-normalized lactate plus pyruvate export as a proxy.",
        ),
        (
            "methoxy",
            "raw_peaks",
            "Acidification after synthase block · vehicle",
            "https://doi.org/10.1186/s12885-025-14133-9",
            "Fig 7A visible peaks. The last blank is obscured, so this uses the frozen uncorrected sensitivity. Per-well acid equivalents exclude calibrated buffering and respiratory CO₂.",
        ),
    ):
        g = book.group(
            ENERGY, study + " · ECAR", url, "compensation/scores", "compensation_release"
        )
        r = one(g.path, study=study, case=case, scenario="coupled", matching_mapping=1)
        a = one(g.path, study=study, case=case, scenario="original", matching_mapping=1)
        g.values(
            "ecar_" + study,
            title,
            LIMIT,
            1,
            "ratio",
            ("ATP feedback", a["abs_error"]),
            ("Adaptive", r["abs_error"]),
            note,
            rival=("No change", r["no_change_error"]),
            stat="Absolute error",
        )
