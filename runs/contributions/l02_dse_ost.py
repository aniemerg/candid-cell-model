"""Q9UL01 PMID 19004833 links N-glycosylation to DSE activity.
PMC8006597 Fig 5 resolves a glycan at Asn336 and reports no
unmodified peptide there in the recombinant cohort. Follow that
site as a reporter of proper processing. Other sites are prepaid
or permissive. A single site has not been shown sufficient.

Replace some active Golgi DSE with ER input. Vary shared OST-A
competition and compare CHST14 product with chondroitin 6S.
Count one DSE per state through turnover and one OST-A per bound
chain. One carrier returns per transfer. Missed chains remain
unresolved outside the active cohort for this pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_cdh1_ost import CadherinWindow, active, donor, carrier
from runs.contributions.l02_dse import active as enzyme
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpimeraseWindow(CadherinWindow):
    source = (
        "Assume ER luminal exposure to STT3A at CDH1 encounter and "
        "window scales. Track a limiting case of missed maturation "
        "without assigning an Asn336-specific effect. Pool trimming "
        "and final folding with transport before Golgi activity."
    )


chain, bound, modified, missed, loaded, outbound = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_dse_window", "er_dse_osta", "er_dse_glycosylated", "er_dse_missed",
        "copii_dse", "golgi_bound_dse",
    )
)
parts: tuple[Component, ...] = (
    EpimeraseWindow(chain=chain, enzyme=active, occupied=bound, donor=donor,
                    carrier=carrier, modified=modified, missed=missed),
    Budding(cargo=modified, capacity=free, loaded=loaded, outbound=outbound,
            arrived=enzyme).named("dse_golgi_supply"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
