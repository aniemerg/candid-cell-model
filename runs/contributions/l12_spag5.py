"""SPAG5 Q96R06. doi:10.7554/eLife.26866 supports Astrin-SKAP
interaction with microtubule-bound NDC80 in reconstitution.
PMC6930079 reports stabilization of end-on attachments via Astrin
delivery of PP1 in human cells. Resolve one functional Astrin-SKAP
complex per contact, leaving internal stoichiometry implicit. This
metaphase input excludes the later bridge pulse of l01_mid2.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_knl import attached
from runs.contributions.l01_ska1_pp1 import KinetochorePhosphatase
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AstrinCapture(TransContact):
    source = (
        "Assume bare engaged KMN represents compatible end-on sites. "
        "Borrow Ska recruitment 1/(U T) and 2 T mean residence. "
        "Pause site reset while occupied, assuming finite local space "
        "shared with Ska and bridge assembly."
    )


class AstrinPhosphatase(KinetochorePhosphatase):
    source = (
        "Use PPP1CA as in the Ska route, one per captured complex. "
        "Borrow 1/(U T) and 2 T residence. Require PP1 release before "
        "Astrin departure as effective stabilization. Substrate unspecified."
    )


free, docked, held = (cell.stock(cytosol, label, U) for label in (
    "mitotic_astrin_skap_complex", "kmn_astrin_skap", "kmn_astrin_skap_ppp1ca",
))
parts: tuple[Component, ...] = (
    AstrinCapture(receptor=free, sites=attached, occupied=docked),
    Access(pool=docked).named("kmn_astrin_access"),
    AstrinPhosphatase(receptor=docked, sites=ppp1ca, occupied=held),
)
# Compare l01_bridge reset and Ska occupancy at equal KMN inputs.
# Count docked and held as engaged KMN, and only held toward PP1.
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U, held: 0 * U}
