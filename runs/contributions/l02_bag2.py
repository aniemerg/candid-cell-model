"""O95816 PMIDs 19029896, 24318877 support BAG2 exchange on Hsc70.
Test accessibility of stripped coat-bound HSPA8 to a supplied cytosolic
BAG2 pulse. This is an extrapolation of nucleotide exchange, not evidence
of clathrin recognition by BAG2 or a specific synaptic assignment.
The existing Hsp110 route stays available for undocked complexes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_dnm1 import held, lattice, hspa8, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BagTwoExchange(Component):
    source = (
        "Count one available BAG2 binding site per HSPA8 nucleotide "
        "domain. Borrow Hsp110 encounter scale. ADP leaves on binding. "
        "Assume ATP-driven dissociation within 1 T at unit ATP and rapid "
        "return of exchange ATP intact as in l11_dnm1."
    )
    factor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(client, capacity=limit * client, grant=proportional)
    available = share(factor, capacity=limit * factor, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    reload = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=encounter * client * factor,
                 per_cycle=[move(1, client, held), spend(1, factor), form(1, adp)])
    release = cycle(rate=reload * held * atp,
                    per_cycle=[move(1, held, coat), form(1, hsc), form(1, factor)], publish_extent=True)


active = cell.stock(cytosol, "available_bag2_sites", U)
bound = cell.stock(cytosol, "clathrin_hspa8_bag2_apo", U)
parts: tuple[Component, ...] = (
    BagTwoExchange(factor=active, client=held, held=bound, coat=lattice, hsc=hspa8, adp=adp_c, atp=atp_c),
    synthesis(active, 0 * U / T, source="Optional pulse only. Hepatocyte total does not specify local sites."),
    degradation(active, 0.05 / T, source="Borrow Hsp110 lifetime. No liver hours to T mapping."),
)
# Vary BAG2 at low ATP. Compare lattice recovery and Hikeshi capture.
# Bound retains HSPA8 and coat but has already returned one ADP.
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_bag2 = measured_lifetime("BAG2", active)
parts = life_bag2.renew(parts)
start.update(life_bag2.start)
