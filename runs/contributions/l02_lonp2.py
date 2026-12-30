"""One peroxisomal client cohort in the shared catalase compartment.

Only nucleotide exchange
can access shared cytosolic nucleotides. R03 Q86WA8 GO:0005782 and
519129 (IDA, Q15067 substrate). Follow a supplied protease-susceptible
ACOX1 cohort, without assigning turnover to all active ACOX1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l05_catalase import peroxisome
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PeroxisomalDemand(Component):
    source = (
        "Q86WA8 519117-8 (ATP-dependent peptidase, IEA). Count one "
        "illustrative ATP per processing event, not a measured unfolding "
        "cost. Count fragments in input equivalents. Assume 1/T at unit "
        "ATP and enzyme. Review doi:10.3390/ijms27125448 discusses ATP "
        "uptake in reconstitution. Assume effective 1:1 exchange without "
        "specifying carrier identity or in vivo direction beyond this pulse. "
        "Borrow 0.2/(U T) exchange scale from l10_exchange."
    )
    active: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    source_atp: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transport = parameter(0.2 / (U * T), nonnegative=True)
    degrade = cycle(rate=activity * active * client * atp,
                    per_cycle=[spend(1, client), spend(1, atp), form(1, fragments), form(1, adp)])
    exchange = cycle(rate=transport * source_atp * adp,
                     per_cycle=[spend(1, source_atp), spend(1, adp), form(1, atp), form(1, returned)],
                     publish_extent=True)


active, client, fragments, atp, adp = (
    cell.stock(peroxisome, name, U)
    for name in ("active_lonp2", "acox1_client", "acox1_fragments", "atp", "adp")
)
demand = PeroxisomalDemand(active=active, client=client, fragments=fragments,
                           atp=atp, adp=adp, source_atp=atp_c, returned=adp_c)
supply = synthesis(active, 0.1 * U / T, source="Assume balanced import of active protease equivalents.")
loss = degradation(active, 0.1 / T, source="Illustrative mean lifetime 10 T.")
parts: tuple[Component, ...] = (demand, supply, loss)
# Illustrative charged pool at rest. The client pulse begins absent.
start: dict[Stock, Quantity] = {active: 1 * U, client: 0 * U, fragments: 0 * U, atp: 1 * U, adp: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_lonp2 = measured_lifetime("LONP2", active)
parts = life_lonp2.renew(parts)
start.update(life_lonp2.start)
