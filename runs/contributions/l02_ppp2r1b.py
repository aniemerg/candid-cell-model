"""P30154 PPP2R1B, the A-beta scaffold of PP2A.

Measured in human cell lines (PMID 12370081): A-beta is expressed at a
much lower and more variable level than A-alpha, both are mainly
cytoplasmic with a half-life near 10 h, and tagged A-beta is a
markedly weaker binder of catalytic C and regulatory B subunits.
PMID 12670497: the PP2A A subunit binds importin 9 and importin beta.
PMID 21172653 places PR65-beta with UNC5B and DAPK in rafts, a route
with no stocks in this cell and not modeled.

What sets activity is the catalytic chain and its loading. Free
A-beta pairs with unassembled cytosolic PP2Ac, the pool IGBP1 holds
latent in l06_igbp1. The pair enters the nucleus as one apo scaffold
set of l02_ptpa, where PTPA and ATP make an active A/C core. The
consumers are B56 alpha on MYC, PR70 and LCMT1 with B55, which all
draw on that core. A-beta thus competes with IGBP1 for new C and
turns it into nuclear phosphatase supply.

Scaffold identity is lost in the shared apo sets and core. The weaker
B-subunit binding of A-beta is therefore not carried downstream, which
overstates what its cores do there. Count A-beta across free, paired
and imported forms, and C across unassembled, latent, paired and
nuclear forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_ptpa import latent as apo_sets
from runs.contributions.l06_igbp1 import unassembled
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AbetaPairing(SkaPairing):
    source = (
        "Assumed. Unit encounter as for IGBP1 capture of PP2Ac and a "
        "1 T residence, half the 2 T of the IGBP1 pair, standing for "
        "the weaker C binding in PMID 12370081. No affinity mapped."
    )


class PairImport(Component):
    source = (
        "PMID 12670497 importin binding to the A subunit. Assume a "
        "slow 0.1/T first-order entry for a mainly cytoplasmic "
        "scaffold. Importin, Ran and GTP use are lumped and unbilled."
    )
    pair: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    entry = parameter(0.1 / T, nonnegative=True)
    enter = flow(source=pair, target=nuclear, rate=entry * pair, publish_total=True)


scaffold, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cytosolic_ppp2r1b", "ppp2r1b_pp2ac_pair",
))
# PMID 12370081 half-life near 10 h for total A-beta. Apply to the free
# scaffold on the 10 min/T sensitivity mapping l02_dnajc3 borrows, 60 T.
# Supply is set to rest at 0.1 U, an assumed low level for an isoform
# reported as much less abundant than A-alpha. No copy number is used.
loss = 0.693147 / 60
parts: tuple[Component, ...] = (
    Access(pool=scaffold).named("l02_ppp2r1b_free_access"),
    Access(pool=pair).named("l02_ppp2r1b_pair_access"),
    AbetaPairing(first=scaffold, second=unassembled, pair=pair, off=1 / T).named("l02_ppp2r1b_pp2ac_pairing"),
    PairImport(pair=pair, nuclear=apo_sets).named("l02_ppp2r1b_pair_import"),
    synthesis(scaffold, 0.1 * loss * U / T, source="Assumed supply resting at 0.1 U free scaffold."),
    degradation(scaffold, loss / T, source="Cell-line total half-life proxy as above."),
)
start: dict[Stock, Quantity] = {scaffold: 0.1 * U, pair: 0 * U}
