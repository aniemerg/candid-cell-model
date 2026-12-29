"""Route lactosylceramide through the zero series to sialate 8-sulfate.

Q658N2 RHEA:74843 is inferred for human WSCD1. Use mouse Q80XH4
specificity conditionally. The terminal Neu5Ac of GM1b is distinct
from internal sialylation in GM1a. PMC3425327 Fig 1 and Kono et al.
1997 support the ganglio-series transfer order and terminal Gal
acceptance by ST3Gal-I in vitro. Select that existing isozyme, without
assigning an exclusive tissue route. All acceptors face Golgi lumen.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_galnt1 import donor as galnac
from runs.contributions.l02_b4galt3 import laccer, LipidTransfer
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l03_dystroglycan import cmp, golgi_stock, udp
from runs.contributions.l05_b3galt4 import active as b3galt4
from runs.contributions.l06_st6galnac2 import donor as sialic
from runs.contributions.l10_st3gal1 import st3gal1
from runs.contributions.l11_b4galnt1 import enzyme as b4galnt1
from runs.contributions.l12_lactose import gal
from runs.protein_turnover import degradation, synthesis


class SialateSulfation(Sulfation):
    source = (
        "Q658N2. Borrow Gal3ST1 unit-input 1/T dilute transfer and "
        "buffered proton convention. Assume no desulfation during "
        "the pulse. No extrapolation to other sialylated glycans."
    )


active = golgi_stock("active_wscd1")
ga2 = golgi_stock("ga2")
ga1 = golgi_stock("ga1")
gm1b = golgi_stock("gm1b")
sulfated = golgi_stock("gm1b_sia8s")
# PMID 7890749. Use lower nominal GA2 synthesis scale than the GM3
# route at low equal input to reflect preference. The fourfold
# reduction is assumed, not inferred from the apparent Km values.
route = SialateSulfation(active=active, donor=paps, spent=pap, acceptor=gm1b, product=sulfated)
parts: tuple[Component, ...] = (
    LipidTransfer(active=b4galnt1, site=laccer, donor=galnac, product=ga2,
                  released=udp, activity=0.25 / (U * U * T)).named("b4galnt1_ga2"),
    LipidTransfer(active=b3galt4, site=ga2, donor=gal, product=ga1,
                  released=udp).named("b3galt4_ga1"),
    LipidTransfer(active=st3gal1, site=ga1, donor=sialic, product=gm1b,
                  released=cmp).named("st3gal1_gm1b"),
    route,
    synthesis(active, 0 * U / T, source="Conditional mature WSCD1 pulse."),
    degradation(active, 0.05 / T, source="Borrow 20 T Golgi enzyme lifetime."),
)
# Compare Gal3ST1 sulfatide production across WSCD1 pulses with finite
# PAPS. Include all four states in the lactosylceramide balance.
# From LacCer each final product costs two UDP sugars, one CMP-Neu5Ac
# and one PAPS, yielding two UDP, one CMP and one PAP.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, ga2, ga1, gm1b, sulfated)}
