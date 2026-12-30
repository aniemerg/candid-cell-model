"""Matched Zhang and Singh observations for one configured, evolving HeLa cell.

Zhang et al., RNA 2020, Fig S2B/D and S3B/D, doi:10.1261/rna.075556.120.
The digitized fractions and their 0.0005 geometric reading allowance come
from data/zhang/measurements.csv. Starts initialize the cell and are unscored.
S2 APB gels measure His-Q and Asn-Q, and acid gels measure total Asp and Tyr
modification. S3 APB gels measure Asp-Q and Tyr-Q. Derived manQ and galQ
points have zero extra weight. Start fractions use the existing projection.

Singh et al., Oncogene 2020, Fig 4A, doi:10.1038/s41388-019-0975-3.
Vehicle only, 72 h viable counts at 1, 5 and 25 mM glucose. Existing study
configuration assumes 50,000 cells and 10/6 mL medium. Carbon is renewed
every 16 h. Reading allowances of 0.2 fold are geometric estimates. The
reported 25 mM SEM is a separate quantity and is not used as a bound.
"""

from math import isfinite, log2
from statistics import mean

from runs.hela.cell import Cell, CellConfig, s
from runs.hela.profile import load_profile
from runs.hela.shared import configure as shared_configure
from .. import qdata, singh as singh_protocol, singh_release
from ..tools.feeding_sensitivity import envelope


ZHANG = "https://doi.org/10.1261/rna.075556.120"
SINGH = "https://doi.org/10.1038/s41388-019-0975-3"


def _configured(boundary, transform):
    """Apply an optional delivery change to the shared experimental config."""
    cfg = shared_configure(boundary)
    result = transform(cfg) if transform is not None else cfg
    if not isinstance(result, CellConfig):
        raise TypeError("The transform must return a CellConfig")
    return result


def _point(
    key,
    series,
    time_h,
    dose,
    observed,
    predicted,
    *,
    use=True,
    width=None,
    low=None,
    high=None,
    source,
    unit,
    mode="native",
    **extra,
):
    observed, predicted = float(observed), float(predicted)
    if not (isfinite(observed) and isfinite(predicted)):
        raise ValueError("A matched point must be finite")
    if mode == "log2" and min(observed, predicted) <= 0:
        raise ValueError("Log scoring requires positive observations and predictions")
    if width is not None:
        low, high = observed - width, observed + width
    residual = predicted - observed
    error = log2(predicted / observed) if mode == "log2" else residual
    return dict(
        key=key,
        series=series,
        time_h=float(time_h),
        dose=dose,
        observed=observed,
        predicted=predicted,
        residual=residual,
        error=error,
        use=use,
        halfwidth=width,
        observed_low=low,
        observed_high=high,
        source=source,
        unit=unit,
        mode=mode,
        dose_unit="nM" if source == ZHANG else "mM",
        species=extra.get("species"),
        glucose_mM=extra.get("glucose_mM"),
    )


def _scores(points):
    result = []
    for key in dict.fromkeys(p["key"] for p in points):
        rows = [p for p in points if p["key"] == key and p["use"]]
        if not rows:
            raise ValueError(f"No scored observations for {key}")
        errors = [p["error"] for p in rows]
        mae = mean(map(abs, errors))
        result.append(
            dict(
                key=key,
                n=len(rows),
                mode=rows[0]["mode"],
                unit="log2 fold" if rows[0]["mode"] == "log2" else rows[0]["unit"],
                mae=mae,
                current=mae,
                bias=mean(errors),
                worst=max(map(abs, errors)),
                source=rows[0]["source"],
            )
        )
    return result


def zhang_cell(dose, transform=None):
    """One preparation for measurements, kinetic budgets and timing contrasts."""
    boundary = CellConfig(
        well=s.Exposure(base_nm=dose), start_fractions=tuple(load_profile().starts[dose])
    )
    return Cell(_configured(boundary, transform))


def zhang(transform=None, *, rtol=2e-7):
    """Return matched points and scores for the two q doses and four families."""
    obs = qdata.assays()
    curves = {
        d: zhang_cell(d, transform).integrate(qdata.TIMES, rtol=rtol).rows() for d in qdata.DOSES
    }
    points = []
    for key, species in (
        ("q_joint", qdata.LABELS[:2]),
        ("q_joint4", qdata.LABELS[:4]),
        ("q_joint_s3", qdata.LABELS[4:]),
        ("asn_low", ("Asn",)),
    ):
        for dose in sorted(qdata.DOSES):
            if key == "asn_low" and dose != 10:
                continue
            i = qdata.DOSES.index(dose)
            for gene in species:
                j = qdata.LABELS.index(gene)
                name = gene.replace("_Q", " (Q)")
                series = f"{name} · {dose:g} nM"
                for k, (t, row) in enumerate(zip(qdata.TIMES, curves[dose], strict=True)):
                    points.append(
                        _point(
                            key,
                            series,
                            t,
                            dose,
                            obs.measured[i, j, k],
                            row["fraction_" + gene],
                            use=t > 0,
                            width=0.0005,
                            source=ZHANG,
                            unit="fraction",
                            species=gene,
                        )
                    )
    return points, _scores(points)


def singh(transform=None, *, rtol=2e-7):
    """Return 72 h absolute folds and ratios to the common 25 mM arm."""
    measured = singh_release.observed()
    predicted = {}
    for glucose in singh_protocol.LEVELS:
        boundary, condition = singh_protocol.configuration("stain", glucose)
        cfg = _configured(boundary, transform)
        cell = Cell(cfg)
        trace = cell.integrate((0, 8, 16), condition, rtol=rtol)
        for start in (16, 32, 48, 64):
            times = [start + 8] + ([start + 16] if start < 64 else [])
            trace = trace.continue_with(times, renew_carbon=True, rtol=rtol)
        predicted[glucose] = trace.rows()[-1]["cells"] / cfg.well.initial_cells
    points = []
    for glucose in singh_protocol.LEVELS:
        y, width = measured[glucose]
        points.append(
            _point(
                "singh_fold",
                "72 h",
                72,
                glucose,
                y,
                predicted[glucose],
                width=width,
                source=SINGH,
                unit="fold",
                mode="log2",
                glucose_mM=glucose,
            )
        )
        if glucose == 25:
            continue
        den, den_width = measured[25]
        points.append(
            _point(
                "singh_ratio",
                "72 h",
                72,
                glucose,
                y / den,
                predicted[glucose] / predicted[25],
                low=(y - width) / (den + den_width),
                high=(y + width) / (den - den_width),
                source=SINGH,
                unit="ratio to 25 mM",
                mode="log2",
                glucose_mM=glucose,
            )
        )
    return points, _scores(points)


def evaluate(transform=None, *, rtol=2e-7):
    """Run both studies. The transform receives each configured shared cell."""
    p, a = zhang(transform, rtol=rtol)
    q, b = singh(transform, rtol=rtol)
    return p + q, a + b


def paired_reading(points_a, points_b, key):
    """Range of MAE change from A to B under common reading perturbations.

    Zhang geometric intervals are independent and their absolute-error
    difference reaches its extremes at the interval endpoints. Singh uses
    the exact envelope over the three original bars, including the interior
    breakpoints for the common denominator. These ranges exclude biological
    variation.
    """
    a = [p for p in points_a if p["key"] == key and p["use"]]
    b = [p for p in points_b if p["key"] == key and p["use"]]
    if not a or len(a) != len(b):
        raise ValueError("Matching scored points are required")
    for x, y in zip(a, b, strict=True):
        if any(
            x[k] != y[k]
            for k in (
                "series",
                "time_h",
                "dose",
                "observed",
                "observed_low",
                "observed_high",
                "mode",
            )
        ):
            raise ValueError("The two runs must share observations and masks")
    mode = a[0]["mode"]

    def delta(x, y, observation):
        if mode == "log2":
            return abs(log2(y["predicted"] / observation)) - abs(log2(x["predicted"] / observation))
        return abs(y["predicted"] - observation) - abs(x["predicted"] - observation)

    nominal = mean(delta(x, y, x["observed"]) for x, y in zip(a, b, strict=True))
    if key.startswith("singh_"):
        measured = singh_release.observed()
        kind_key = "ratio" if key == "singh_ratio" else "fold"
        glucose_order = singh_protocol.LEVELS[:2] if kind_key == "ratio" else singh_protocol.LEVELS

        def ordered(rows):
            by_glucose = {p["dose"]: p["predicted"] for p in rows}
            if set(by_glucose) != set(glucose_order):
                raise ValueError("Singh points must match the glucose arms")
            return [by_glucose[g] for g in glucose_order]

        lo, hi = envelope(ordered(a), ordered(b), kind_key, measured)
        kind = "common three-bar reading envelope"
    else:
        lows, highs = [], []
        for x, y in zip(a, b, strict=True):
            lo = max(0.0, x["observed_low"])
            hi = min(1.0, x["observed_high"])
            candidates = [
                lo,
                hi,
                min(hi, max(lo, x["predicted"])),
                min(hi, max(lo, y["predicted"])),
            ]
            values = [delta(x, y, v) for v in candidates]
            lows.append(min(values))
            highs.append(max(values))
        lo, hi = mean(lows), mean(highs)
        kind = "independent geometric intervals"
    return dict(key=key, mae_change=nominal, reading_min=lo, reading_max=hi, reading_method=kind)


def trajectory_errors(reference, candidate):
    """One record per physical assay curve and a disjoint 108-point summary.

    His and Asn also occur in narrower historical masks. Only the six
    non-overlapping assay definitions at each dose enter this calculation.
    """

    def select(points):
        return [p for p in points if p["key"] in ("q_joint4", "q_joint_s3") and p["use"]]

    direct, model = map(select, (reference, candidate))
    for name in [*dict.fromkeys(p["series"] for p in direct), "all"]:

        def subset(data):
            return [dict(p, key="trajectory") for p in data if name == "all" or p["series"] == name]

        a, b = map(subset, (direct, model))
        diffs = [abs(y["error"]) - abs(x["error"]) for x, y in zip(a, b, strict=True)]
        stats = paired_reading(a, b, "trajectory")
        yield dict(
            series=name,
            n=len(a),
            reference_mae=mean(abs(p["error"]) for p in a),
            candidate_mae=mean(abs(p["error"]) for p in b),
            mae_change=stats["mae_change"],
            reading_min=stats["reading_min"],
            reading_max=stats["reading_max"],
            omit_one_min=(sum(diffs) - max(diffs)) / (len(diffs) - 1),
            omit_one_max=(sum(diffs) - min(diffs)) / (len(diffs) - 1),
            max_prediction_shift=max(
                abs(x["predicted"] - y["predicted"]) for x, y in zip(a, b, strict=True)
            ),
        )
