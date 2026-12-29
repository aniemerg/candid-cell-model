"""Competition between REGγ and the shared nuclear tagged-client route.

R03 P61289 PSME3. Purified REGγ, p21 and 20S plus cellular pulse-chase
evidence (Mol Cell 2007, PII S1097276507003292) supports direct disposal
of unbound p21 without ATP or ubiquitin. Exclude cyclin-bound material.
Assume regulator exchange only on idle nuclear cores, with no hybrid caps.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class GammaAssembly(Component):
    source = (
        "R-HSA-9908723, PMID 35858375. Seven PSME3 per REGγ ring. "
        "Pool fast intermediate steps into first-order completion "
        "on a 1 T scale for assembly-competent subunits. Divide by "
        "seven for ring flux. Free ring turnover retires all seven."
    )
    subunit: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    completion = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=completion * subunit / 7,
                     per_cycle=[spend(7, subunit), form(1, ring)], publish_extent=True)


class CapExchange(Component):
    source = (
        "P61289. Count assembled rings, one per dedicated core. Assume "
        "1 T association at 1 U and 2 T idle residence to allow exchange "
        "within 4 T. Borrow the general capture scale of 0.5 per U per T."
    )
    ring: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    cap = cycle(rate=binding * ring * core,
                per_cycle=[spend(1, ring), spend(1, core), form(1, capped)])
    uncap = cycle(rate=dissociation * capped,
                  per_cycle=[spend(1, capped), form(1, core), form(1, ring)])
    capture = cycle(rate=encounter * client * capped,
                    per_cycle=[spend(1, client), spend(1, capped), form(1, busy)])


subunit = cell.stock(nucleus, "assembly_ready_psme3", U)
ring = cell.stock(nucleus, "free_psme3_rings", U)
capped = cell.stock(nucleus, "psme3_capped_cores", U)
client = cell.stock(nucleus, "unbound_p21", U)
busy = cell.stock(nucleus, "psme3_bound_p21", U)
products = cell.stock(nucleus, "p21_peptide_equivalents", U)
exchange = CapExchange(ring=ring, core=nuclear_slots, capped=capped, client=client, busy=busy)
processing = Process(bound=busy, free=capped, products=products).named("process_p21")
parts: tuple[Component, ...] = (
    exchange, processing, Access(pool=ring).named("psme3_access"),
    Access(pool=capped).named("psme3_core_access"),
    GammaAssembly(subunit=subunit, ring=ring),
    synthesis(subunit, 0.175 * U / T, source="Seven subunits per original 0.025 U/T ring supply."),
    degradation(ring, 0.1 / T, source="Assume 10 T idle lifetime, bound rings protected."),
)
# Synthetic pulse. Capped plus busy counts cores withheld from DAXX
# processing. Client plus busy plus products recovers the p21 pulse.
start: dict[Stock, Quantity] = {
    subunit: 0.175 * U, ring: 0.25 * U, capped: 0 * U, client: 0.5 * U, busy: 0 * U, products: 0 * U,
}
