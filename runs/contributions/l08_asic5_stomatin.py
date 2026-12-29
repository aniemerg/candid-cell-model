"""Let ASIC5 take surface stomatin sites away from GLUT1.

R-HSA-8863494 has ASICs bind stomatin (STOM, P27105) and STOML3. Both
sides are already here: l11_asic5 owns the apical BASIC/ASIC5 cohort and
its bile-gated sodium passage, and l11_stom owns the finite pool of
accessible surface stomatin sites, which it uses to halve the turnover
of the GLUT1 it pairs with. Nothing connects them, and the connection is
the point of the question: stomatin sites are the free partner that
becomes limiting, and the competing reaction that sees it is glucose
influx through stomatin-bound GLUT1, with G6P supply behind it.

Direction of the effect, honestly bounded. The firm measurements are on
other paralogues: stomatin strongly reduces acid-evoked ASIC3 current and
speeds desensitisation of ASIC2 and heteromeric channels (Price,
Thompson, Eshcol, Wemmie and Benson, J Biol Chem 279:53886, 2004, PMID
15471860, heterologous expression). The event's own reference (Lapatsina
et al., Open Biology 2:120096, 2012, PMID 22773952) places a
stomatin/STOML3 complex in a mobile vesicle pool that regulates ASICs in
sensory neurons, and reports no ASIC5 result. No ASIC5-specific
measurement was found, so only the sign is borrowed across the family,
as l05_ip4_chloride borrows a sign for ANO sensitivity, and the size is
set to the same halving l11_stom applies to bound GLUT1 rather than
fitted. Desensitisation is not modelled here: l11_asic5 has no
desensitised state, so a reduced passage coefficient on the bound
channel is the available limiting case, and it absorbs both a smaller
current and a faster decay.

Opposing changes. Free stomatin sites fall and the paired ASIC5 state
rises; the pair is released again at the same rate the GLUT1 contact
uses, so stomatin is conserved over free, GLUT1-paired and
ASIC5-paired. Bound channels still conduct, at half the passage, so a
bile pulse moves less external sodium inward per channel and the Na/K
ATPase of l10_nak has less to repay, while the sites spent here are
sites the GLUT1 contact cannot use.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_mrgprx4 import dca
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_asic5 import BileSensitivePassage, channel
from runs.contributions.l11_stom import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChannelContact(SkaPairing):
    source = (
        "PMID 15471860 and PMID 22773952. Assume one effective stomatin "
        "site per channel, the same reading l11_stom makes for GLUT1; the "
        "stoichiometry on a trimer is not resolved. Borrow that module's "
        "transient contact at 1/(U T) and release at 0.5/T, so the two "
        "contacts compete on equal terms for one pool."
    )


paired = cell.stock(cytosol, "surface_stomatin_asic5", U)
parts: tuple[Component, ...] = (
    ChannelContact(first=site, second=channel, pair=paired).named("l08_asic5_stomatin_contact"),
    # The bound channel keeps the gating, selectivity and partners of
    # l11_asic5: reuse that component rather than restate them, at half
    # its 0.5/(U T) passage. Half is the sensitivity value l11_stom uses
    # for bound GLUT1, not an ASIC5 measurement.
    BileSensitivePassage(channel=paired, bile=dca, inside=sodium_in, outside=sodium_out,
                         passage=0.25 / (U * T)).named("l08_asic5_stomatin_passage"),
)
# No loss term for the paired state: l11_asic5 retires only free channel,
# as l11_stom retires only free GLUT1, so a channel is conserved over
# free, paired and that retirement. Sodium totals are unchanged in form.
# Illustrative comparison, not a prediction: with the l11_asic5 channel
# pulse and a DCA pulse supplied, vary surface stomatin sites and read
# sodium entry against glucose influx through paired GLUT1. Implemented
# without execution; no run has exercised this.
start: dict[Stock, Quantity] = {paired: 0 * U}
