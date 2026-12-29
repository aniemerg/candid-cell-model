"""O94851 RHEA:51308, PMID 29343822. Use cytosolic MICAL2,
distinct from plexin-associated MICAL1. Follow the same representative
R-sulfoxide per released ACTB as l06_sema3b. PMID 23911929 supports
MSRB1-mediated reversal in mammalian actin. Track reduced thioredoxin
supply for reductase recycling, with water and protons buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l05_txnrd1 import nadph, nadp, reduced, oxidized as disulfide
from runs.contributions.l06_sema3b import oxidized
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReversibleOxidation(Component):
    source = (
        "Assume FAD-loaded oxidase and active selenoprotein reductase. "
        "At unit inputs borrow MICAL1 0.5/T release and match the reverse "
        "hazard. Consume one O2 per forward event and one thioredoxin "
        "dithiol per reversal. Initial oxygen and reducing supply may limit "
        "the pulse. Return repaired ACTB to the existing mobile pool."
    )
    writer: Stock = reads_amount(U)
    eraser: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    repaired: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    oxidation = parameter(0.5 / (U * U * U * T), nonnegative=True)
    reduction = parameter(0.5 / (U * U * T), nonnegative=True)
    release = cycle(rate=oxidation * writer * polymer * donor * oxygen,
                    per_cycle=[move(1, polymer, damaged), move(1, donor, spent), spend(1, oxygen)],
                    publish_extent=True)
    repair = cycle(rate=reduction * eraser * damaged * thiol,
                   per_cycle=[move(1, damaged, repaired), move(1, thiol, disulfide)], publish_extent=True)


writer = cell.stock(cytosol, "active_cytosolic_mical2", U)
eraser = cell.stock(cytosol, "active_msrb1", U)
reaction = ReversibleOxidation(writer=writer, eraser=eraser, polymer=filament, damaged=oxidized,
                              repaired=actb_protein, donor=nadph, spent=nadp, oxygen=oxygen,
                              thiol=reduced, disulfide=disulfide)
parts: tuple[Component, ...] = (
    reaction,
    *(part for enzyme in (writer, eraser) for part in (
        synthesis(enzyme, 0 * U / T, source="Optional active enzyme pulse."),
        degradation(enzyme, 0.1 / T, source="Borrow TXNRD1 10 T lifetime."),
    )),
)
# Oxidized ACTB gains both MICAL extents and loses MSRB1 extent.
start: dict[Stock, Quantity] = {writer: 0 * U, eraser: 0 * U}
