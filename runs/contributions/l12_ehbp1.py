"""Compare MICAL1 recruitment and accessible filament at fixed
Rabin8 supply across mobile EHBP1 pulses. Each occupied form holds
one GTP-bound Rab8A and one EHBP1. Only tether holds an ACTB unit.
Release from filament precedes return to GAP-accessible Rab8A.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.destinations import filament
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_rabin8 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EffectorOpening(SkaPairing):
    source = (
        "PMC7442826, recombinant EHBP1 bMERB has one high-affinity "
        "Rab8a binding site. GTP-like binding relieves CH occlusion. "
        "Use membrane-competent full-length effector and assume one "
        "exposed CH captures one filament site. Borrow 1/(U T) "
        "encounter and 2 T residence for each contact. No conversion "
        "from isolated domain affinity or total hepatocyte abundance."
    )


free, opened, tether = (cell.stock(cytosol, name, U) for name in (
    "closed_ehbp1", "rab8a_gtp_ehbp1", "rab8a_gtp_ehbp1_actb",
))
parts: tuple[Component, ...] = (
    EffectorOpening(first=active, second=free, pair=opened).named("ehbp1_opening"),
    Access(pool=opened).named("exposed_ehbp1_access"),
    EffectorOpening(first=opened, second=filament, pair=tether).named("ehbp1_tethering"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, opened, tether)}
