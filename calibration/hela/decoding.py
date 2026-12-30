"""Pre-specified codon occupancy forecasts and held-condition scores."""
import math

from runs.hela.decoding import PAIRS, TARGETS, REST, contrast, modified
from runs.hela.profile import PARAMETERS
from .measures import FROZEN, digest, write, write_json

MODELS = {
    "no_change": ("null", 0.),
    "SC03_HN": ("his_asn", 1.),
    "SC03_all": ("common", 1.),
    "quarter": ("common", .25),
    "tenth": ("common", .1),
    "pombe": ("yeast_direction", 1.),
    "pombe_quarter": ("yeast_direction", .25),
}


def predict(folder=FROZEN/"decoding"):
    rows, pairs = [], []
    zero = {gene: 0. for gene in PAIRS}
    # Depletion over 45 days dissipates any ordinary input by growth alone.
    # q in S or Sq is not known, so no forecast is issued for serum.
    exposure = dict(SFq=modified(45.), SFqR=modified(15.))
    for condition, full in exposure.items():
        for name, (law, share) in MODELS.items():
            prediction = {c: contrast(c, zero, full, law, share) for c in TARGETS}
            for codon, value in prediction.items():
                rows.append(dict(supplement=condition, model=name, codon=codon,
                                 tRNA=TARGETS[codon], share=share, log2_SF_over_supp=value,
                                 SF_over_supp=2.**value))
            for gene, (c, u) in PAIRS.items():
                delta = prediction[c] - prediction[u]
                pairs.append(dict(supplement=condition, model=name, tRNA=gene,
                                  log2_C_over_U_contrast=delta,
                                  relative_dwell_ratio=2.**delta, relative_speed_ratio=2.**-delta))
    write(folder/"codons.csv", rows)
    write(folder/"pairs.csv", pairs)
    write_json(folder/"settings.json", dict(
        target="Tuorto 2018 GSE102315 CodonOccupancy. Two replicates per condition.",
        exposure="Qualitative direction known from SC03 and paper. Numeric contrasts unopened.",
        primary="SF / SFq in CAC, CAU, AAC, AAU. Mechanistic forecast SC03_HN versus no_change.",
        secondary="All eight target codons, four C/U double ratios and alternative laws.",
        reserve="Keep SFqR numbers separate for re-prediction after development with SFq.",
        metric="Mean absolute log2 contrast error. Also report uncentered contrasts, RMS and bias.",
        aggregation="Average log2 within condition. Subtract mean contrast across other sense codons.",
        controls=REST, positive_only=True, handling="Do not add a pseudocount or impute a missing value.",
        units="Relative occupancy used as dwell proxy, speed is inverse. No elapsed-time claim.",
        uncertainty="Report replicate sensitivity, not a p-value over codons.",
        default_dwell="1 / (1 + 0.6*f) relative to fully G34",
        dose_nm=20., fractions=dict(SF=zero, **exposure), trna_sha256=digest(PARAMETERS)))
    print(exposure)


if __name__ == "__main__":
    predict()
