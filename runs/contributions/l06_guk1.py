"""R-HSA-110133, GUK1 runs guanylate kinase backwards: (d)GDP + ADP
gives (d)GMP + ATP. l03_pde1a has GUK1 phosphorylate the GMP that PDE1A
makes from cGMP, in the forward direction only, and l10_ndpk_dg says in
its own first line that GUK1 supplies cytosolic dGDP without any
reaction doing so. This adds the reverse guanylate transfer and both
directions of the deoxy branch on that same enzyme, as l10_cmp_return
did for CMPK1.

What limits the step: active GUK1, shared with the cGMP recovery route
of l03_pde1a, and the adenylate ratio, since each transfer trades one
ATP for one ADP or the other way round. How that changes the next use
of the products: GDP is the pool every GTPase cycle of this cell
reloads from (l10_cyclase) and the one GTP is made from, so draining it
back to GMP at high ADP lowers GTP charging, while in the other
direction the GMP that PDE1A, NT5C2 and the GMPR route leave is
recovered into it; dGDP is what NDP kinase charges to dGTP for
replication and for the RNR feedback in l10_ndpk_dg, so supplying it
from dGMP is what connects deoxyguanosine salvage (l10_dck, l08_pync2)
to that branch at last.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_pde1a import gmp, guk1
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l10_dck import dgmp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_ndpk_dt import NdpKinaseReturn
from runs.contributions.l10_pyruvate import dgdp


class GuanylateTransfer(NdpKinaseReturn):
    source = (
        "R-HSA-110133 and R-HSA-73788 with PMID 8663313 and the older "
        "kinetic reports as their references, as recalled and not "
        "re-read here: human guanylate kinase works on GMP and dGMP "
        "and is freely reversible. No equilibrium constant is taken "
        "from them. Borrowed: the 1/(U U T) nucleotide-kinase "
        "coefficient of l10_ndpk_dt, used in both directions so the "
        "exchange is balanced at equal pools, which is the same "
        "convention l10_cmp_return uses for CMPK1. Assumed: equal "
        "coefficients for the ribose and deoxyribose substrates, "
        "which no measurement here separates, and magnesium buffered. "
        "The forward GMP reaction keeps its owner in l03_pde1a at its "
        "own 0.5/(U U T), so this module does not repeat it."
    )


# No new stock. GUK1 and GMP keep their owner (l03_pde1a), GDP keeps
# l10_cyclase with the share in l11_mon1a, dGMP keeps l10_dck with the
# policy in l08_pync2, dGDP keeps l10_pyruvate with the policy in
# l10_dck, and the adenylates keep l10_exchange.
parts: tuple[Component, ...] = (
    GuanylateTransfer(mobile=guk1, donor=gdp, spent=gmp, acceptor=adp_c,
                      product=atp_c).named("l06_guk1_gdp_reverse"),
    GuanylateTransfer(mobile=guk1, donor=atp_c, spent=adp_c, acceptor=dgmp,
                      product=dgdp).named("l06_guk1_dgmp_forward"),
    GuanylateTransfer(mobile=guk1, donor=dgdp, spent=dgmp, acceptor=adp_c,
                      product=atp_c).named("l06_guk1_dgdp_reverse"),
)
start: dict[Stock, Quantity] = {}
