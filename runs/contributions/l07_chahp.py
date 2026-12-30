"""R-HSA-9940460. Partition CHD4 and HP1β between ADNP and ADNP2.

PMIDs 29795351 and 31491387, mouse ES cells. Apply only to a supplied
human cohort with compatible overlapping ADNP and CTCF sites. ADNP
directs occupancy independently of K9me3. No claim about repeat family
abundance, loop formation or ATP-driven remodeling. Select the CBX1
option and assume one of each subunit, borrowing ChAHP2 assembly order.

With equal CHD4, HP1β and ADNP2, increasing ADNP can reduce ChAHP2
occupancy of methylated tails and reduce CTCF access to these repeats.
Count one CHD4 per pair, trimer and occupied complex. Only trimer and
occupied hold HP1β. Free and both occupied repeat states sum to input.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_chahp2 import ChahpContact, chd4, beta
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AdnpContact(ChahpContact):
    source = "Assume shared ChAHP2 encounter scale 1/(U T) and 2 T dwell for all partners."


adnp, pair, trimer, site, occupied, ctcf, boundary = (cell.stock(nucleus, name, U) for name in (
    "free_adnp", "adnp_chd4", "adnp_chd4_cbx1", "sine_shared_footprint", "sine_chahp",
    "free_ctcf", "sine_ctcf",
))
parts: tuple[Component, ...] = (
    AdnpContact(reader=adnp, free=chd4, bound=pair).named("adnp_chd4_pair"),
    AdnpContact(reader=pair, free=beta, bound=trimer).named("chahp_assembly"),
    AdnpContact(reader=trimer, free=site, bound=occupied).named("sine_chahp_binding"),
    AdnpContact(reader=ctcf, free=site, bound=boundary).named("sine_ctcf_binding"),
    *(RemodelerAccess(pool=s).named("adnp_access_" + s.key.replace(".", "_"))
      for s in (adnp, pair, trimer, site, ctcf)),
    *(synthesis(s, 0 * U / T, source="Optional nuclear input.") for s in (adnp, ctcf)),
    *(degradation(s, 0.05 / T, source="Borrow ADNP2 free lifetime.") for s in (adnp, ctcf)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adnp, pair, trimer, site, occupied, ctcf, boundary)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_adnp = measured_lifetime("ADNP", adnp)
parts = life_adnp.renew(parts)
start.update(life_adnp.start)
