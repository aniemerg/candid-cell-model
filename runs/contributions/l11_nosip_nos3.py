"""Cytoplasmic NOSIP withdraws coupled NOS3 dimers from NO synthesis.

With a nuclear NOSIP pulse and KLF2-driven NOS3, raise shuttle.export
toward a G2-like distribution and compare NO, CYGB flux, NOSTRIN
caveolar entry and nuclear PP2A marking. Count NOSIP across nuclear,
cytoplasmic and bound stocks. Each complex keeps one coupled dimer with
its two BH4. Nothing is made or lost here. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l07_klf2 import active as dimer
from runs.contributions.l09_nosip import ligase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NosipShuttle(Component):
    source = (
        "Q9Y314. PMID 16135813 endothelial NOSIP is mainly nuclear and "
        "accumulates in the cytoplasm in G2, where it lowers eNOS "
        "activity. PMC9974451 transportin 1 as an import receptor. "
        "No cell-cycle stock is read, so export is the G2 handle. "
        "Assume 0.05/T export against 0.5/T return for the mostly "
        "nuclear interphase state, about one in eleven outside. Raise "
        "export to compare. Carrier, Ran and energy use lumped. Supply "
        "and loss act on the nuclear pool in l09_nosip. PMID 35579278 "
        "EV2 Table 3 row 10281 estimates 64100 copies per hepatocyte, "
        "whole cell, with compartment split and copies/U unresolved."
    )
    nuclear: Stock = reads_amount(U)
    cytoplasmic: Stock = reads_amount(U)
    export = parameter(0.05 / T, nonnegative=True)
    retrieval = parameter(0.5 / T, nonnegative=True)
    leave = flow(source=nuclear, target=cytoplasmic, rate=export * nuclear, publish_total=True)
    back = flow(source=cytoplasmic, target=nuclear, rate=retrieval * cytoplasmic)


class NosipHold(SkaPairing):
    source = (
        "R-HSA-203553 P29474 with Q9Y314. PMID 11149895 NOSIP binds "
        "the eNOS oxygenase domain, moves eNOS from the plasma membrane "
        "to intracellular sites and lowers NO release. PMID 16135813 "
        "the bound enzyme sits on the actin cytoskeleton. Assume one "
        "NOSIP per coupled dimer and no residual activity while bound, "
        "so EndothelialSynthase in l07_klf2 sees only free dimers. "
        "Borrow the NOSTRIN route 1/(U T) encounter and 0.5/T escape. "
        "Bound dimers neither dissociate nor enter the CAV1 route. "
        "Actin is not consumed."
    )


free = cell.stock(cytosol, "cytoplasmic_nosip", U)
held = cell.stock(cytosol, "nos3_coupled_dimer_nosip", U)
shuttle = NosipShuttle(nuclear=ligase, cytoplasmic=free).named("l11b_nosip_shuttle")
parts: tuple[Component, ...] = (
    shuttle,
    NosipHold(first=dimer, second=free, pair=held).named("l11b_nos3_nosip_hold"),
    Access(pool=free).named("l11b_cytoplasmic_nosip_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
