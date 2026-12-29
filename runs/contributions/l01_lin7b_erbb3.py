"""Q9HAP6 and P21860. In a polarized epithelial cell, vary free LIN7B
and compare how much newly made ERBB3 reaches the basolateral surface,
where NRG1, NRG2, HER2 and RNF41 meet it, against how much is diverted
to the apical surface, out of their reach.

PMID 12967566 (Shelly 2003, Dev Cell 5:475, MDCK cells and human
Lin-7): a second Lin-7 domain, KID, binds the kinase region of ErbBs,
and all four human ErbBs are basolateral even without the tail motif.
KID binding is involved in initial delivery to the basolateral
surface. Without it unprocessed receptor is diverted to the apical
surface. The delivery and diversion results were shown for ErbB-2.
For ERBB3 the paper shows kinase-region binding and basolateral
expression, so the consequence is borrowed from ErbB-2 here and is an
assumption for ERBB3. The tail and PDZ route that stabilizes ErbB-2
at the surface is left out: no ERBB3 tail contact with a change in
surface lifetime is shown. That is an unknown and not a zero.

One LIN7B per escorted receptor, returned on arrival. The LIN7B used
here is the free pool of l08_lin7b, so CASK-Mint1 scaffold assembly
and MPP7 pairing compete for it. No ERBB3 supply is added: l01_erbb3
stays the one owner, and its optional surface pulse absorbs a fully
escorted delivery. Seed the unsorted pool to use this route instead.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_erbb3 import receptor as basolateral
from runs.contributions.l08_lin7b import lin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class KinaseRegionEscort(Component):
    source = (
        "PMID 12967566 gives direction only, no rate. Assumed: 1:1 "
        "capture at a 1/(U T) encounter with 2 T residence, the "
        "scale l08_lin7b uses for LIN7B site assembly. Escorted "
        "receptor arrives at the basolateral surface in 1 T. "
        "Receptor that is not escorted leaves for the apical "
        "surface at 0.5/T, the borrowed Golgi dispatch rate, so at "
        "1 U free LIN7B capture is twice as fast as diversion. "
        "Return from the apical surface is not modeled."
    )
    cargo: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    basolateral: Stock = reads_amount(U)
    apical: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    diversion = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * cargo * escort,
                 per_cycle=[spend(1, escort), move(1, cargo, paired)])
    part = cycle(rate=release * paired,
                 per_cycle=[move(1, paired, cargo), form(1, escort)])
    deliver = cycle(rate=delivery * paired,
                    per_cycle=[move(1, paired, basolateral), form(1, escort)],
                    publish_extent=True)
    divert = flow(source=cargo, target=apical, rate=diversion * cargo, publish_total=True)


# Owned here: unsorted ERBB3 leaving the Golgi, its LIN7B-escorted form
# and apical ERBB3. Free LIN7B keeps its owner and its one policy
# (lin7b_access in l11_mpp7). Basolateral ERBB3 is only added to here.
unsorted = cell.stock(cytosol, "unsorted_erbb3", U)
paired = cell.stock(cytosol, "lin7b_unsorted_erbb3", U)
apical = cell.stock(cytosol, "apical_erbb3", U)
parts: tuple[Component, ...] = (
    KinaseRegionEscort(cargo=unsorted, escort=lin, paired=paired, basolateral=basolateral,
                       apical=apical).named("l01_lin7b_erbb3_escort"),
    Access(pool=unsorted).named("l01_unsorted_erbb3_access"),
    Access(pool=paired).named("l01_lin7b_unsorted_erbb3_access"),
    degradation(apical, 0.05 / T, source=(
        "Borrow the 20 T free surface ERBB3 lifetime of l01_erbb3 for the "
        "apical receptor. Its only loss."
    )),
)
start: dict[Stock, Quantity] = {unsorted: 0 * U, paired: 0 * U, apical: 0 * U}
