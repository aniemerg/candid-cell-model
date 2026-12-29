"""MAR01528. PMC4313553, renal proximal tubule apical NHE3
can substitute ammonium for proton in Na/H exchange. Use common
outside sodium as apical, as in MAST2. Track luminal ammonium
separately from interstitial RHBG substrate. Use bulk cytosolic
ammonium in this proximal pulse, leaving the distal RHCG tracer
off. Assume rapid NH4+ equilibration with fixed pH on each face.

Compare sodium pump demand and CTPS2 nitrogen availability after
NHE3 retrieval with fixed starting luminal sodium. Sum NHx across
both sides after correcting for production and assimilation. Each
net ammonium secreted brings one sodium inward.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_mast2 import carrier, modified, sodium_in, sodium_out
from runs.contributions.l08_rhcg import lumen
from runs.contributions.l12_upb1 import ammonium


class AmmoniumExchange(Component):
    source = (
        "Borrow l01_mast2 dilute 0.1/(U² T) Na/H exchange coefficient "
        "and half activity after phosphorylation. Assume equal volumes, "
        "low occupancy by both H and NH4, and identical NH4 efficiency."
    )
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    permeability = parameter(0.1 / (U * U * T), nonnegative=True)
    residual = parameter(0.5, nonnegative=True)
    _rate = permeability * (free + residual * marked)
    secrete = cycle(rate=_rate * ai * no, per_cycle=[move(1, ai, ao), move(1, no, ni)],
                    publish_extent=True)
    reclaim = cycle(rate=_rate * ao * ni, per_cycle=[move(1, ao, ai), move(1, ni, no)],
                    publish_extent=True)


parts: tuple[Component, ...] = (
    AmmoniumExchange(free=carrier, marked=modified, ni=sodium_in, no=sodium_out,
                     ai=ammonium, ao=lumen),
)
start: dict[Stock, Quantity] = {}
