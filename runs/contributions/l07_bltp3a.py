"""Q6BDS2. Tether exchangeable VAMP7 vesicles at late endosomes.

PMC12583604, RPE-1 imaging, supports Rab7 recruitment of BLTP3A and
association with small VAMP7-positive vesicles. Treat each vesicle
as one exchangeable VAMP7 unit from the NSF-reset pool. VAMP7 is a
marker here. Neither direct SNARE binding nor a particular lipid
cargo, fusion event or lipid transfer direction follows from imaging.

At matched GTP-Rab7 and free VAMP7 compare HOPS recruitment and
VPS41 carrier assembly as BLTP3A varies. Each tethered vesicle keeps
one VAMP7 from other cargo until release. Count one Rab7 with GTP
and one BLTP3A per anchored or loaded site. Assume protected Rab7
during this short contact and release of vesicle before anchor.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l08_mcc import gtp
from runs.contributions.l11_agfg1 import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomeContact(BAF45Binding):
    source = "Assume 1/(U T) capture and 2 T residence per step on the HOPS contact scale."


free, anchored, loaded = states = tuple(cell.stock(cytosol, key, U) for key in (
    "available_bltp3a", "rab7a_gtp_bltp3a", "rab7a_gtp_bltp3a_vamp7_vesicle",
))
parts: tuple[Component, ...] = (
    EndosomeContact(scaffold=gtp, partner=free, assembled=anchored).named("bltp3a_rab7"),
    EndosomeContact(scaffold=anchored, partner=ready, assembled=loaded).named("bltp3a_vesicle"),
    RemodelerAccess(pool=anchored).named("bltp3a_anchor_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
