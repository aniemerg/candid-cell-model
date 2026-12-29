"""Q9NRX4. Optional calcium-sensitive potassium channel cohort.

PMIDs 17157250 and 18796614 link NDPK-B and PHPT1 to opposing changes
at KCa3.1 His358 in human cells. Resolve one regulatory histidine
equivalent per preassembled surface channel. No assignment of phospho-
histidine isomer from the generic RHEA record. Follow only potassium
redistribution under a fixed outward driving force.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_glycan import kinase
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HistidineGate(Component):
    source = (
        "Assume a recruitable NME2 fraction of mobile NDPK at permissive "
        "lipids and one effective binding site. Borrow pit capture scale "
        "including isoform availability. Pool NDPK autophosphorylation "
        "and transfer at 1/T for unit ATP, matching unit PHPT1 reset. "
        "Water implicit. Assume calmodulin present with half-gating at "
        "1 U Ca. Borrow KCNT2 permeability without assigning voltage."
    )
    mobile: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    capture = parameter(0.15 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    passage = parameter(0.2 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * mobile * bare,
                 per_cycle=[move(1, bare, bound), spend(1, mobile)])
    write = cycle(rate=transfer * bound * atp,
                  per_cycle=[move(1, bound, marked), form(1, mobile), move(1, atp, adp)])
    erase = cycle(rate=removal * phosphatase * marked,
                  per_cycle=[move(1, marked, bare), form(1, pi)], publish_extent=True)
    export = flow(source=inside, target=outside, rate=passage * marked * inside * ca / (1 * U + ca),
                  publish_total=True)


active = cell.stock(cytosol, "active_phpt1", U)
bare = cell.stock(cytosol, "surface_kcnn4", U)
bound = cell.stock(cytosol, "kcnn4_ndpk_b", U)
marked = cell.stock(cytosol, "kcnn4_phosphohistidine", U)
route = HistidineGate(mobile=kinase, phosphatase=active, bare=bare, bound=bound, marked=marked,
                      atp=atp_c, adp=adp_c, pi=phosphate_c, ca=calcium,
                      inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume unit steady active supply."),
    degradation(active, 0.05 / T, source="Borrow mobile NDPK lifetime."),
)
# Compare Na/K pump demand at matched Ca and channel totals. Bound holds
# one NDPK and one channel. Passage conserves potassium across the bath.
start: dict[Stock, Quantity] = {active: 1 * U, bare: 0 * U, bound: 0 * U, marked: 0 * U}
