"""STUB1 (CHIP) polyubiquitinates cytosolic PTEN and withdraws it from PIP3 hydrolysis.

Reactome R-HSA-6807134 (release 99, Reaction, cytosol): PTEN + 3 Ub ->
PolyUb-PTEN, catalysed by any of NEDD4, STUB1, WWP2 or XIAP. PMID
22427670 (cultured human cells, CHIP overexpression and depletion):
CHIP binds PTEN through its TPR domain after transient chaperone
association, raises PTEN ubiquitination and shortens its half-life.
PMID 11557750 pairs CHIP with UbcH5-family E2s. No rate constant is
reported, so every coefficient here is assumed.

Select STUB1 because its active pool exists in l02_dnaja2. NEDD4-1
(PMID 17218260) stays folded into the first-order PTEN loss of
l05_frk, as that file states. WWP2 (PMID 21532586) and XIAP (PMID
19473982) have no pools and are not resolved. STUB1 is an optional
input that starts empty, so this adds no loss by default and does
not double count the effective one. Select unmodified PTEN. Whether
CHIP acts on the FRK-marked Tyr336 form is unknown, so it is left out.

Use the event's three ubiquitins from charged cytosolic UBE2D, so
later removal can return them one for one. PolyUb-PTEN is held for
the two events that follow, deubiquitination (R-HSA-6807206) and
proteasomal loss (R-HSA-8850992). Assume it is committed and no
longer counted as active phosphatase.

Compare, at equal PTEN translation, PIP3 hydrolysis in l05_frk and
the soluble inositol route in l10_ipmk_five as STUB1 varies, and the
STUB1 and charged UBE2D left for their other clients. Implemented
without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dnaja2 import ligase
from runs.contributions.l06_mir137 import protein
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChipPten(Component):
    source = (
        "R-HSA-6807134, PMID 22427670. Assumed, replaceable values "
        "on the scale of the other STUB1 clients: 1 T docking at "
        "unit STUB1, 2 T escape returning both partners intact, "
        "and transfer at 1/(U T) limited by the first of three "
        "UBE2D discharges, the later two pooled as fast. STUB1 is "
        "held from docking and released at transfer. Discharged "
        "E2 returns to the free UBE2D pool. Chaperone handoff is "
        "absorbed in the docking coefficient."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * ligase * client,
                 per_cycle=[move(1, client, held), spend(1, ligase)])
    undock = cycle(rate=escape * held,
                   per_cycle=[move(1, held, client), form(1, ligase)])
    tag = cycle(rate=transfer * held * donor,
                per_cycle=[move(1, held, tagged), move(3, donor, spent), form(1, ligase)],
                publish_extent=True)


held, tagged = states = tuple(cell.stock(cytosol, name, U) for name in ("stub1_pten", "polyub_pten"))
parts: tuple[Component, ...] = (
    ChipPten(ligase=ligase, client=protein, held=held, donor=charged, spent=e2,
             tagged=tagged).named("l09b_stub1_pten"),
    # The one policy for PolyUb-PTEN, published with its declaration for
    # the deubiquitinase and proteasome draws. Users import the stock
    # and add none of their own.
    Access(pool=tagged).named("l09b_polyub_pten_access"),
)
# Held counts one PTEN and one STUB1, protected from the free losses of
# both. Tagged counts one PTEN and three ubiquitins. Free PTEN, STUB1
# and charged UBE2D keep the policies already published for them.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
