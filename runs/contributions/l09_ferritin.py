"""Finite ferritin pulse with iron-dependent diversion of its receptor.

R03 CPX-14323 composition and Description: count one ferritin cage per two
NCOA4 units. Count iron in equal initial cage-load equivalents, never atoms.
Assume equal full recovery, no reloading and no competing iron use during
this pulse. Collapse autolysosomal delivery, digestion and return into one
cytosol-to-cytosol event. The receptor leaves with the cage.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend,
)
from runs.contributions import l09_turnover as p, l09_reformation as lys
from runs.contributions.l09_erad import Delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ferritinophagy(Component):
    source = (
        "CPX-14323, ECO:0000353. Assume pre-associated receptor pairs, "
        "so capture is linear in half the available receptor units. "
        "Assume 1 T characteristic time at one receptor pair and 1 U "
        "fusion capacity. Each delivery spends one reusable service slot."
    )
    cages: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    iron: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    targeting = parameter(1 / (U * U * T), nonnegative=True)
    recover = cycle(
        rate=targeting * cages * receptor * 0.5 * ready,
        per_cycle=[spend(1, cages), spend(2, receptor), form(1, iron),
                   spend(1, ready), form(1, spent)],
        publish_extent=True,
    )


class IronFeedback(Component):
    source = (
        "Mancias et al. eLife 2015 doi:10.7554/eLife.10308, human cell "
        "iron-dependent HERC2 association and proteasomal NCOA4 turnover. "
        "Use low-iron linear dependence as a proxy for increased association. "
        "Iron is a signal, HERC2 is retained. Assume one turnover time T at "
        "1 U each of labile iron and active ligase. Fixed ligase reflects "
        "pre-existing machinery over a single pulse, donor supply implicit."
    )
    ligase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    iron: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    tagging = parameter(1 / (U * U * T), nonnegative=True)
    divert = flow(source=receptor, target=tagged,
                  rate=tagging * ligase * iron * receptor, publish_total=True)


cages = cell.stock(cytosol, "loaded_ferritin_cages", U)
iron = cell.stock(cytosol, "labile_iron_cage_loads", U)
receptor = cell.stock(cytosol, "free_ncoa4", U)
ligase = cell.stock(cytosol, "active_herc2", U)
tagged = cell.stock(cytosol, "tagged_ncoa4", U)
occupied = cell.stock(cytosol, "proteasome_ncoa4", U)
products = cell.stock(cytosol, "ncoa4_peptide_equivalents", U)
recovery = Ferritinophagy(cages=cages, receptor=receptor, iron=iron,
                          ready=lys.ready, spent=lys.spent)
feedback = IronFeedback(ligase=ligase, receptor=receptor, iron=iron, tagged=tagged)
parts: tuple[Component, ...] = (
    recovery, feedback, p.Access(pool=receptor).named("ncoa4_access"),
    # One policy for the labile iron pool, drawn on by ferroxidase export
    # (l05_cp), iron loading and the BH3 radical reduction (l06_bh4_iron).
    p.Access(pool=iron).named("labile_iron_access"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_ncoa4"),
    p.Process(bound=occupied, free=p.free, products=products).named("process_ncoa4"),
)
# No loaded pulse initially. A finite receptor cohort has no new synthesis.
start: dict[Stock, Quantity] = {
    cages: 0 * U, iron: 0 * U, receptor: 2 * U, ligase: 1 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
