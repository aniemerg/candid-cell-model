"""R-HSA-450533, PMID 18285462. The nuclear DAG-responsive,
calcium-independent PKC delta form targets HuR S221 and S318.
Use active intact kinase only. Assume exclusive access to free HuR
given the shared S221 site. Keep the two doubly modified forms
separate until export. The COX2 study motivates coupling to RNA
binding and export. For the illustrative FOS comparison borrow
the alpha arm's assumed rates, including reset at the pore. At
fixed nuclear HuR, more delta activity leaves less substrate for
the S158 form and unmodified HuR binding.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_fos_cpsf3 as processing, l04_hur_fos as hur
from runs.contributions import l08_cby1 as pore, l10_exchange as energy, l10_nak as ions
from runs.contributions.l04_hur_prkca import HuRModification
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


active = cell.stock(nucleus, "active_intact_prkcd", U)
modified = cell.stock(nucleus, "elavl1_ps221_ps318", U)
bound = cell.stock(nucleus, "elavl1_ps221_ps318_fos", U)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("hur_ser318_fos_access"),
    HuRModification(kinase=active, free=hur.nuclear, modified=modified, message=processing.ready,
                    bound=bound, adaptor=hur.adaptor, receptor=pore.xpo1, ran=pore.ran_gtp,
                    arrived=hur.arrived, atp=energy.atp_c, adp=energy.adp_c,
                    phosphate=ions.phosphate_c).named("prkcd_hur"),
    synthesis(active, 0 * U / T, source="Optional nuclear active pulse only."),
    degradation(active, 0.1 / T, source="Borrow 10 T active PRKCA lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, modified: 0 * U, bound: 0 * U}
