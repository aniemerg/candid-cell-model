"""R-HSA-4615900. PIAS1 competes with matrix attachment for free SATB2.

PMIDs 14701874, 23750026 and 25391492. Use the reported reduction
of matrix attachment region binding as a limiting case. Assume one
transfer at K233 followed by K350, without measured order. Both tagged
forms remain peripheral for the pulse. No chain growth or cleavage.

In a competent nuclear cohort compare 0 and 0.5 U matrix sites.
Occupancy can spare free PIAS1 for SATB1. Limiting SUMO3-loaded UBC9
can trap the ligase and reduce SATB1 transfer of other SUMO paralogs.
Count one SATB2 per state, two SUMO3 in the final product and one
in both singly modified states. Only ligase complexes hold PIAS1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_satb1 import Satb1Binding, pias1
from runs.contributions.l10_sumo3 import charged, free
from runs.nuclear_inventory import cell, nucleus


class MatrixAttachment(BAF45Binding):
    source = "Assume one effective SATB2 per available footprint, 1/(U T) capture and 2 T residence."


class SatbTwoTag(Component):
    source = "Borrow SATB1 1/T transfer at unit charged UBC9. Return PIAS1 at each step."
    held: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=k * held * donor, per_cycle=[move(1, held, tagged), move(1, donor, spent),
                                                form(1, ligase)], publish_extent=True)


satb2, site, occupied, first, mono, second, double = (cell.stock(nucleus, "satb2_" + label, U)
    for label in ("free", "mar_site", "mar_bound", "pias1", "k233_sumo3", "k233_pias1", "k233_k350_sumo3"))
parts: tuple[Component, ...] = (
    MatrixAttachment(scaffold=site, partner=satb2, assembled=occupied),
    *(RemodelerAccess(pool=s).named("access_" + s.key.replace(".", "_")) for s in (satb2, first, second)),
)
for name, before, bound, after in (("satb2_233", satb2, first, mono), ("satb2_350", mono, second, double)):
    parts += (
        Satb1Binding(scaffold=pias1, partner=before, assembled=bound).named(name + "_capture"),
        SatbTwoTag(held=bound, tagged=after, ligase=pias1, donor=charged, spent=free).named(name + "_tag"),
    )
start: dict[Stock, Quantity] = {s: 0 * U for s in (satb2, site, occupied, first, mono, second, double)}
