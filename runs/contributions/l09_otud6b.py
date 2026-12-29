"""Q8N6M0. PMC9574752 Fig 2, biochemical LIN28B deubiquitylation
and K48 selectivity, with G1/S dependence in cultured human cells.
Transfer to an optional nuclear-accessible G1/S cohort. The pulse
adds already tagged LIN28B to the otherwise closed pri-let-7 model.
Sum tagged, processing, peptides and existing free and retained units.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_lin28b import lin28b
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_mindy2 import penta
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l09_uchl3 import Deconjugation
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Lin28Rescue(Deconjugation):
    source = (
        "Assume proximal cleavage releases the MINDY2 K48 pentamer "
        "tracer intact. Length and cut position are illustrative. "
        "Borrow MINDY2 1/(U T) dilute rate, buffered water. On the "
        "competing proteasome route retain five ubiquitins per "
        "product equivalent outside the recycled pool."
    )


active, tagged, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "active_otud6b", "k48_ub5_lin28b", "proteasome_lin28b", "lin28b_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    Lin28Rescue(enzyme=active, adduct=tagged, peptide=lin28b, free=penta),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_lin28b"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_lin28b"),
    Access(pool=tagged).named("tagged_lin28b_access"),
    # Supply now comes from translation of the ARE-bearing message in
    # l09_otud6b_ttp (PMID 21267069), which owns it; the former effective
    # synthesis here is removed so there is one owner.
    degradation(active, 0.1 / T, source="Borrow MINDY2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, tagged, busy, products)}
