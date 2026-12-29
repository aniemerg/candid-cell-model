"""GP-P53007-0015142. The citrate carrier moves isocitrate as well.

PMID 29031613 (Majd, Kunji and colleagues 2018, abstract read; all
twelve known pathogenic SLC25A1 mutations measured in a reconstituted
transport assay): besides showing that impaired citrate transport is
the likely primary cause of the disease, "the substrate specificity was
also determined, showing that the human citrate carrier predominantly
transports citrate, isocitrate, cis-aconitate, phosphoenolpyruvate and
malate".

l03_slc25a1 runs only the citrate-for-malate exchange on this carrier.
Here the same carrier also exchanges isocitrate for malate, in both
directions, with the same dilute coefficient. Matrix isocitrate comes
from ACO2 in l06_fdxr and is IDH3's substrate in l10_idh3; cytosolic
isocitrate comes from ACO1 and is IDH1's substrate in l10_idh1.

Another component sees the two isocitrate pools joined. Matrix
isocitrate now has a second exit that competes with IDH3 and so with
NADH supply, while cytosolic isocitrate gains a source besides ACO1 and
feeds IDH1 and its NADPH output. Both legs share one carrier and one
malate counter-substrate with the citrate exchange, so citrate export
for lipid, dolichol, ubiquinone and sterol synthesis competes with
isocitrate movement. cis-Aconitate and phosphoenolpyruvate are left
out: the cell has no cytosolic cis-aconitate pool, and the carrier's
direction for phosphoenolpyruvate is not resolved here. Unknown, not
zero. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_slc25a1 import active, malate_c, malate_m
from runs.contributions.l10_idh1 import isocitrate as outside
from runs.contributions.l10_idh3 import isocitrate as inside


class IsocitrateMalateExchange(Component):
    source = (
        "PMID 29031613 ranks isocitrate with citrate among the carrier's "
        "main substrates but reports no separate rate here, so borrow the "
        "0.5/(U^2 T) coefficient and the symmetry of l03_slc25a1. The two "
        "cycles are written out rather than inherited so that no second "
        "share policy is declared: matrix isocitrate keeps the one ACO2 "
        "gives it in l06_fdxr and the cytosolic pool the one ACO1 gives "
        "it in l10_idh1."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    malate_c: Stock = reads_amount(U)
    malate_m: Stock = reads_amount(U)
    # The 0.5/(U^2 T) of CitrateMalateExchange in l03_slc25a1, written out.
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    export = cycle(
        rate=activity * carrier * inside * malate_c,
        per_cycle=[spend(1, inside), spend(1, malate_c), form(1, outside), form(1, malate_m)],
        publish_extent=True,
    )
    back = cycle(
        rate=activity * carrier * outside * malate_m,
        per_cycle=[spend(1, outside), spend(1, malate_m), form(1, inside), form(1, malate_c)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    IsocitrateMalateExchange(carrier=active, inside=inside, outside=outside,
                             malate_c=malate_c, malate_m=malate_m).named("l03_slc25a1_isocitrate"),
)
# Illustrative: with matrix citrate forming, compare IDH3 turnover and
# cytosolic NADPH from IDH1 as cytosolic malate varies.
start: dict[Stock, Quantity] = {}
