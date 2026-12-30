"""Q9Y320 PMID 31735293 reports physical association of TMX2
with calnexin. PMID 41175374 supports ER-mitochondria tethering.
Select a short contact-localized cohort of TMX2 monomers and allow
a mobile Glc1M8B reporter to sample both regions. Restrict newly
inserted membrane clients to bulk ER for this comparison. Spatial
access is assumed. No TMX2 redox substrate or catalytic enhancement
assigned. Compare CDH1 occupancy at fixed CANX and count one lectin
and one TMX2 in both local states.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_calr import CalreticulinPass
from runs.contributions.l09_turnover import Access
from runs.contributions import l10_uggt1 as qc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ContactRecruitment(MatrixContact):
    source = "Assume 1/(U T) TMX2 encounter and 2 T residence, release after client departure."


class LocalLectinPass(CalreticulinPass):
    source = "Retain l10_uggt1 1/(U T) engagement and 1 T release for a contact-accessible client."


free, local, busy = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mam_tmx2", "mam_tmx2_canx", "mam_tmx2_canx_glc1m8b",
))
parts: tuple[Component, ...] = (
    ContactRecruitment(receptor=free, matrix=qc.canx, bound=local),
    LocalLectinPass(free=local, client=qc.mono, held=busy, released=qc.after),
    Access(pool=free).named("tmx2_access"),
    Access(pool=local).named("contact_canx_access"),
    Access(pool=qc.mono).named("m8b_lectin_access"),
    synthesis(free, 0 * U / T, source="Contact availability optional. Total hepatocyte copies unresolved by region."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime without calibrating T to liver hours."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_tmx2 = measured_lifetime("TMX2", free)
parts = life_tmx2.renew(parts)
start.update(life_tmx2.start)
