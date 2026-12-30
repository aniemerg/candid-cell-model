"""Analytical sensitivity to within-study QTRT stoichiometry.

Use the public development extract and already published transfer numbers
(Dolgalev et al., doi:10.3390/ijms24032081 Table S3). No held-back study
is opened, and no cell is initialized from a different study. We hold the
sum of QTRT chains fixed and evaluate the existing algebraic pairing root.
"""

from pathlib import Path
import sys

from runs.hela.qtrt import initial_tgt_u
from ..abundance import DEV, HELD
from ..measures import DATA, OUT, read, write
from .simulations import DIRECT, FOLD


def paired_inputs():
    inputs = read(DATA / "abundance/development.csv.gz")
    raw = {r["accession"]: r for r in inputs if r["accession"] in ("Q9BXR0", "Q9H974")}
    for study in DEV:
        yield study, "development", [raw[a][study] for a in ("Q9BXR0", "Q9H974")]
    published = read(OUT / "abundance/transfer_focus.csv")
    for study in HELD:
        counts = {
            r["accession"]: r["observed"]
            for r in published
            if r["study"] == study and r["status"] == "scored"
        }
        yield study, "previously released", [counts.get(a) for a in ("Q9BXR0", "Q9H974")]


def calculate():
    c = DIRECT.pulse(before_dose=True)
    context = c.context
    scale = context.copies_per_u
    x, y = (context.copies(g) for g in ("QTRT1", "QTRT2"))
    access = context.accessible_tgt
    k1 = context.loss("QTRT1")
    loss = c.tgt_loss + context.growth
    pair = context.pairing
    for study, role, (a, b) in [("model", "shared", [x, y]), *paired_inputs()]:
        row = dict(study=study, role=role, QTRT1_copies=a, QTRT2_copies=b)
        if not a or not b or min(float(a), float(b)) <= 0:
            yield row
            continue
        r = float(a) / float(b)
        # A common within-study scale cancels in this ratio. Use the
        # host's combined number of chains to compare the ratios alone.
        u2 = (x + y) / scale / (1 + r)
        u1 = u2 * r
        immature = u1 * k1 / (FOLD.folding_h + k1)
        d, e = [initial_tgt_u(u1, u2, i, access, pair, loss) for i in (0, immature)]
        f1, f2 = access * u1 - d, access * u2 - d
        denom = loss + pair * (f1 + f2)
        # Implicit derivatives of b F1 F2 = loss*E about the direct
        # solution. These dimensionless elasticities are local.
        yield dict(
            **row,
            QTRT1_over_QTRT2=r,
            scarcer="QTRT1" if r < 1 else "QTRT2" if r > 1 else "equal",
            matched_total_chains=x + y,
            normalized_QTRT1_copies=u1 * scale,
            normalized_QTRT2_copies=u2 * scale,
            immature_QTRT1_copies=immature * scale,
            direct_pairs=d * scale,
            fold_pairs=e * scale,
            direct_minus_fold_pairs=(d - e) * scale,
            fold_effect_pct=100 * (e / d - 1),
            elasticity_QTRT1=pair * f2 * access * u1 / (d * denom),
            elasticity_QTRT2=pair * f1 * access * u2 / (d * denom),
            elasticity_pairing=loss / denom,
            relaxation_h=1 / denom,
        )


if __name__ == "__main__":
    write(Path(sys.argv[1]), calculate())
