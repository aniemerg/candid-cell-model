"""Optional RNF180 access to outer membrane MAOA.

Q86T96. PMID 18363970 supports an ER-associated ligase facing the
cytosol. PMID 23926250 reports MAO-A interaction, ubiquitination
and turnover with mouse evidence. Assume an ER–mitochondrial contact
cohort can sample only oxidized MAOA. Keep existing basal delivery
and retirement. Compare serotonin turnover and peroxide production
at matched amine and oxygen input. No change to the FADH2 reaction.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l10_maoa import resting
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_membralin import ExtractionQueue, motor, atp_c, adp_c
from runs.contributions.l09_erad import Delivery
from runs.contributions import l09_turnover as p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


active, bound, tagged, engaged, extracted, occupied, products = (
    cell.stock(cytosol, name, U) for name in (
        "er_contact_rnf180", "rnf180_maoa_fad", "tagged_maoa_fad", "vcp_maoa_fad",
        "extracted_maoa_fad", "proteasome_maoa_fad", "maoa_fad_retired_equivalents",
    )
)
# Borrow one donor package and reversible recognition from FEM1A.
# VCP involvement is a hypothesis. Borrow one ATP budget per
# extraction from TMUB2 with the same shared motor residence.
capture = Recognition(free=active, client=resting, complexed=bound,
                      donor=donor, tagged=tagged).named("recognize_maoa")
queue = ExtractionQueue(available=motor, tagged=tagged, engaged=engaged, extracted=extracted,
                        atp=atp_c, adp=adp_c).named("extract_maoa")
parts: tuple[Component, ...] = (
    capture, queue, p.Access(pool=active).named("rnf180_access"),
    p.Access(pool=bound).named("rnf180_bound_access"),
    Delivery(extracted=extracted, available=p.free, occupied=occupied).named("deliver_maoa"),
    p.Process(bound=occupied, free=p.free, products=products).named("process_maoa"),
    synthesis(active, 0 * U / T, source="Optional prelocalized contact cohort."),
    degradation(active, 0.1 / T, source="Borrow 10 T free RNF103 lifetime."),
)
# Include all client states in the flavin balance, keeping FAD with
# retired material. Engaged holds a VCP motor, occupied a proteasome.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (active, bound, tagged, engaged, extracted, occupied, products)
}
