"""Experimental constraints on the stocks, their turnover and translation demand."""

import json
from .ledger import EXPRESSION, TRANSFER, OMISSION, LIMIT, DEVELOPMENT


def add(book):
    def group(study, url, data, module):
        return book.group(EXPRESSION, study, url, data, module)

    median = dict(field="median_abs_log2", stat="Median absolute error")
    centered = dict(field="centered_median_abs_log2", stat="Centered median absolute error")
    for study, author in (("BJ17", "Bekker-Jensen"), ("MO21", "Morgenstern")):
        g = group(
            author + " · Table S3",
            "https://doi.org/10.3390/ijms24032081",
            "abundance/transfer",
            "abundance",
        )
        for cohort, suffix in (("all", "all matched proteins"), ("SC03", "mapped SC03 proteins")):
            g.pair(
                f"chains_{study}_{cohort}",
                f"Copies per cell · {study} · {suffix}",
                TRANSFER if cohort == "all" else LIMIT,
                "log₂ copies",
                "method",
                "raw_median",
                "mass_median",
                "Withheld source columns. Normalize development studies to 225 pg assigned protein. "
                "Total chains include inactive and unassembled molecules. Some prior work saw a few combined estimates.",
                cohort=cohort,
                study=study,
                rival="typical",
                labels=("Raw median", "Mass scaled", "Common count"),
                **median,
            )
        g.pair(
            f"chains_shape_{study}",
            f"Protein composition · {study}",
            LIMIT,
            "log₂ copies",
            "method",
            "raw_median",
            "mass_median",
            "Subtract the median matched log ratio within each study. This removes a scale offset using measured values.",
            study=study,
            cohort="all",
            rival="typical",
            labels=("Raw median", "Mass scaled", "Common count"),
            **centered,
        )

    for study, source, url, endpoint, title, note in (
        (
            "sixplex",
            "Six-plex SILAC",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC3650664/",
            "apparent_label_loss_h_inv",
            "Apparent protein label loss",
            "Observed label loss includes growth dilution. Compare on the apparent rate scale using the preparation's growth assumption.",
        ),
        (
            "mito",
            "MitoCoP · Table S6",
            "https://doi.org/10.1016/j.cmet.2021.11.001",
            "intrinsic_degradation_h_inv",
            "Mitochondrial protein degradation",
            "Intrinsic turnover after accounting for growth. Only the mitochondrial cohort is available.",
        ),
    ):
        g = group(source, url, "turnover/transfer", "turnover")
        g.pair(
            "protein_loss_" + study,
            title,
            TRANSFER,
            "log₂ rate",
            "method",
            "typical",
            "shrunk",
            note + " Per-protein estimates borrow strength from the Zecha distribution.",
            study=study,
            endpoint=endpoint,
            cohort="all",
            rival="raw",
            labels=("Common rate", "Shrunk by protein", "Raw by protein"),
            **median,
        )
    g = group(
        "ENCODE · HeLa S3",
        "https://www.encodeproject.org/experiments/ENCSR000CPR/",
        "transcripts/transfer_scores",
        "transcripts",
    )
    for cohort, scope in (("all", "matched genes"), ("targets", "project genes")):
        g.pair(
            "tpm_" + cohort,
            "Transcript shares · " + scope,
            LIMIT,
            "log₂ TPM",
            "endpoint",
            "raw_tpm",
            "shared_support_tpm",
            "Nagaraj relative abundance compared with two HeLa S3 libraries. Restricting normalization to shared genes uses the target measurement support. No assay of total mRNA.",
            cohort=cohort,
            labels=("Original shares", "Shared genes"),
            **median,
        )
    g = group(
        "Hochstoeger · Table S4",
        "https://doi.org/10.1126/sciadv.adi7830",
        "rna_decay/summary.json",
        "rna_decay",
    )
    s = json.loads(g.path.read_text())["scores"]

    def rate(name, key):
        return name, s[key]["mean_abs_log2"]

    g.values(
        "decay",
        "Transcript decay rates",
        TRANSFER,
        s["raw"]["n"],
        "log₂ rate",
        rate("Common rate", "median"),
        rate("Gene rates", "raw"),
        "Arango BRIC rates transferred to a different labeling experiment. The third column is a later gene-family cross-validation on the released study.",
        rival=rate("Family fit", "family_held_out_shrinkage"),
    )
    g = group(
        "Wu · GSE126520",
        "https://doi.org/10.7554/eLife.45396",
        "messages/wu_crossfit_scores",
        "messages",
    )
    g.pair(
        "arrest_6",
        "Relative RNA after 6 h of transcription arrest",
        OMISSION,
        "log₂ change",
        "method",
        "raw_gene",
        "wu_family_oof",
        "Gene families held out in turn. Actinomycin D, WT HeLa. Centered ratios of FPKM cannot establish the global decay rate.",
        hours=6,
        field="centered_mae",
        stat="Centered MAE",
        rival="median_rate",
        labels=("BRIC rates", "Family fit", "Common rate"),
    )
    b = "Battich · HeLa Kyoto"
    url = "https://doi.org/10.1038/nmeth.2657"
    g = group(b, url, "absolute_translation/scores.json", "absolute_translation")
    s = {
        r["scale"]: r
        for r in json.loads(g.path.read_text())["scores"]
        if r["endpoint"] == "raw" and r["support"] == "all_positive"
    }

    def scale(label, key):
        return label, s[key]["log2_mae"]

    g.values(
        "mrna_total",
        "Absolute mRNA counts",
        TRANSFER,
        s["model_580k"]["n"],
        "log₂ copies",
        scale("330k pool", "borrowed_330k"),
        scale("580k pool", "model_580k"),
        "Positive matched counts for 700 of 928 targets. All three pool sizes are external assumptions. This panel does not identify the size of the whole transcript pool.",
        rival=scale("200k pool", "borrowed_200k"),
    )
    g = group(b, url, "absolute_translation/crossfit_scores", "absolute_translation")
    g.pair(
        "mrna_fit",
        "Absolute mRNA after recalibration",
        OMISSION,
        "log₂ copies",
        "method",
        "nagaraj",
        "n_encode_fit",
        "The same imaging study informed this later cross-fit. Score the omitted groups only. The statistic here is a median.",
        support="all_positive",
        rival="n_fit",
        labels=("580k pool", "With ENCODE", "Nagaraj fit"),
        **median,
    )
    g = group(
        "Park · GSE79664",
        "https://doi.org/10.1016/j.molcel.2016.04.007",
        "allocation/transfer_scores",
        "allocation",
    )
    g.pair(
        "allocation",
        "Shares of ribosome-protected fragments",
        TRANSFER,
        "log₂ share",
        "method",
        "uniform",
        "hybrid",
        "Positive matches. Allocation across messages redistributes occupancy at fixed total translation demand. Remove the common scaling offset.",
        cohort="all_positive",
        endpoint="rpf_share",
        rival="rna",
        labels=("Uniform", "Hybrid", "RNA only"),
        **centered,
    )
    guo = ("Guo · 32 h", "https://doi.org/10.1038/nature09267")
    g = group(*guo, "footprints/guo_scores", "footprints")
    g.pair(
        "footprint",
        "Relative footprint counts",
        TRANSFER,
        "log₂ share",
        "method",
        "reference",
        "length",
        "Mock-transfected HeLa, pooled sequencing runs. Positive intersection only. Read allocation depends on coding length and capture as well as translation.",
        cohort="all_positive",
        endpoint="rpf_count_share",
        rival="rna",
        labels=("Reference", "With length", "RNA only"),
        **centered,
    )
    g = group(*guo, "footprints/guo_count_scores", "footprints")
    g.pair(
        "footprint_zero",
        "Footprints including zeros",
        LIMIT,
        "per read",
        "method",
        "reference",
        "length",
        "Same pooled libraries, including nondetections. This is a compositional read score. The gene count does not represent biological replicates.",
        n="genes",
        stat="Multinomial deviance",
        field="deviance_per_read",
        rival="rna",
        labels=("Reference", "With length", "RNA only"),
    )
    g = group(
        "Seedhom · Fig. 2B", "https://doi.org/10.7554/eLife.89015", "ribosomes/scores", "ribosomes"
    )
    g.pair(
        "runoff",
        "Ribosome runoff over 38–348 s",
        DEVELOPMENT,
        "normalized signal",
        "model",
        "single_472",
        "distribution",
        "First sample anchors all curves. At 6 residues/s compare a single length with the synthesis-weighted length distribution. No offset, delay or exposure correction.",
        rival="single_matched",
        labels=("472 residues", "Length distribution", "Matched mean"),
        extra_length_aa=250,
        speed_aa_s=6,
        delay_s=0,
        exposure_s=0,
        background_signal=0,
        interval="38_to_348",
    )
    g = group(
        "Pichon · Fig. 5D",
        "https://doi.org/10.1083/jcb.201605024",
        "elongation/polr2a_scores",
        "elongation_revision elongation_axis elongation_release",
    )
    g.pair(
        "polr2a",
        "Tagged POLR2A fluorescence recovery",
        LIMIT,
        "normalized signal",
        "model",
        "current",
        "optical_offset",
        "Apply the optical fit from Ki67 to POLR2A, using the corrected 300 s axis. Prebleach-normalized means in one altered reporter. An optical offset is confounded with elongation speed.",
        scope="extended",
        construct="POLR2A",
        rival="limited_plateau",
        labels=("6 residues/s", "Optical offset", "Limited plateau"),
    )
    g = group(
        "Wang · Fig. S3",
        "https://doi.org/10.1016/j.cell.2016.04.040",
        "runoff/velocity",
        "runoff runoff_release",
    )
    g.pair(
        "speed",
        "Single-message elongation speed",
        TRANSFER,
        "residues/s",
        "model",
        "current",
        "polysome_speed",
        "A single rounded reporter speed. The velocity inferred from proteome demand and polysome occupancy misses badly. The uniform 4 residues/s scenario would exceed the subunit budget.",
        field="abs_error",
        stat="Absolute error",
        n=1,
        rival="capacity_bound",
        labels=("6 residues/s", "Polysome speed", "Capacity bound"),
    )
    g = group(
        "Tuorto · Fig. 4C",
        "https://doi.org/10.15252/embj.201899777",
        "polysomes/scores",
        "polysomes polysome_release",
    )
    g.pair(
        "q_poly",
        "Change in polysome fraction with q withdrawal",
        TRANSFER,
        "percentage points",
        "model",
        "old_HN",
        "fixed_start_rule",
        "SF minus SF+q in serum-free culture. The change in elongation alone has the wrong sign. Common optical rescaling cannot repair it.",
        rival="neutral",
        field="abs_delta_error_pp",
        n=1,
        stat="Absolute error",
        labels=("His and Asn", "Fixed initiation", "No change"),
    )

    # Restrict attention to the stocks that actually feed the coupled cell.
    g = group(
        "MitoCoP · Table S6",
        "https://doi.org/10.1016/j.cmet.2021.11.001",
        "mito_scale/metrics",
        "mito_scale",
    )
    g.pair(
        "mito_offset",
        "Transfer of mitochondrial loss scale to named proteins",
        OMISSION,
        "log₂ rate",
        "method",
        "whole",
        "shift",
        "Derive one rate multiplier from 750 other proteins in this preparation. "
        "The nine named targets were excluded from the estimate after observing a shared bias. This is a diagnostic on the source fraction.",
        group="named",
        rival="common",
        labels=("Whole-cell rates", "Shared multiplier", "One common rate"),
    )
    for code, title, source, url, base, unit in (
        (
            "BJ17",
            "Chains per cell · BJ17",
            "Bekker-Jensen · S3",
            "https://doi.org/10.3390/ijms24032081",
            "Raw median",
            "copies",
        ),
        (
            "MO21",
            "Chains per cell · MO21",
            "Morgenstern · S3",
            "https://doi.org/10.3390/ijms24032081",
            "Raw median",
            "copies",
        ),
        (
            "TPM",
            "mRNA shares",
            "ENCODE · HeLa S3",
            "https://www.encodeproject.org/experiments/ENCSR000CPR/",
            "Typical TPM",
            "TPM",
        ),
        (
            "spots",
            "Imaging spot counts",
            "Battich · HeLa Kyoto",
            "https://doi.org/10.1038/nmeth.2657",
            "330k pool",
            "copies",
        ),
        (
            "RNA",
            "Apparent RNA loss",
            "Hochstoeger · S4",
            "https://doi.org/10.1126/sciadv.adi7830",
            "Common rate",
            "rate",
        ),
        (
            "sixplex",
            "Apparent protein loss",
            "Six-plex SILAC",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC3650664/",
            "Common rate",
            "rate",
        ),
        (
            "mito",
            "Intrinsic loss in the mitochondrial fraction",
            "MitoCoP · S6",
            "https://doi.org/10.1016/j.cmet.2021.11.001",
            "Common rate",
            "rate",
        ),
        (
            "delivered",
            "Intrinsic loss of mitochondrial enzymes and carriers",
            "MitoCoP · S6",
            "https://doi.org/10.1016/j.cmet.2021.11.001",
            "Whole-cell rates",
            "rate",
        ),
    ):
        g = group(source, url, "working_stocks/metrics", "working_stocks")
        g.pair(
            "stock_" + code,
            title + " · connected cell",
            LIMIT,
            "log₂ " + unit,
            "scenario",
            "reference",
            "combined",
            "After 24 h of buffered growth. Only measured genes among 36 explicitly simulated products. "
            "The combined scenario uses focused transcript counts and lower intrinsic loss for individually tracked mitochondrial proteins. "
            "ENCODE and imaging data informed transcript estimates. Turnover scaling excludes these genes but uses the same study.",
            study=code,
            rival="whole",
            labels=(base, "Combined", "Original cell"),
        )
