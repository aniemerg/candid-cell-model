"""Q9P278 PMID 27353360 identifies FLCN as an HSP90 client and
FNIP2 as a decelerating cochaperone. PMID 36103527 supports Rag GAP
activity of the resulting pair. Follow additional subunit pulses only,
separate from the basal effective GAP supply and loss in l11_rragc.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_tsc1 import TuberinPass
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rragc import gap
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FolliculinPass(TuberinPass):
    source = (
        "Borrow TSC1 unit capture and slowed 0.5/(U T) ATP cycle. "
        "Assume a single productive pass with one HSP90AA1 dimer, "
        "one FLCN and one FNIP2. Pool lysosomal recruitment and "
        "activation on release under permissive nutrient conditions. "
        "Competition with AHA1 through free dimers only."
    )


client = cell.stock(cytosol, "flcn_hsp90_client", U)
helper = cell.stock(cytosol, "available_fnip2", U)
held = cell.stock(cytosol, "hsp90_fnip2_flcn", U)
parts: tuple[Component, ...] = (
    FolliculinPass(scaffold=helper, client=client, dimer=empty, held=held,
                   product=gap, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
# Vary helper at fixed FLCN. Compare RagC-GDP formation and TSC2
# release. Count one FNIP2 per held and per additional GAP including
# RagD-bound GAP, allowing for l11_rragc retirement.
start: dict[Stock, Quantity] = {client: 0 * U, helper: 0 * U, held: 0 * U}
