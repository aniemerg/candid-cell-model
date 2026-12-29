"""R-HSA-735702. SLC35A2 carries UDP-GalNAc as well as UDP-Gal.

The record gives one transporter two nucleotide sugars against the same
counter-substrate: UDP-Gal and UDP-GalNAc in, UMP out. l03_gale builds
the UDP-Gal arm on the Golgi SLC35A2 pool it declares, exchanging
cytosolic UDP-galactose for lumenal UMP and feeding the donor that
B4GALT1 uses in l12_lactose and l11_b4galt1, and l08_er_slc35a2 adds the
UGT8-retained ER cohort. Neither carries the second sugar, so the Golgi
UDP-GalNAc donor that GALNT1 in l01_galnt1 and the other GALNT
transferases draw had no supply at all: it was declared and consumed and
never filled.

Evidence by kind. Measured: PMID 11784306 (Segawa et al. 2002, Eur J
Biochem) found that the human and Drosophila UDP-galactose transporters
transport UDP-N-acetylgalactosamine in addition to UDP-galactose, which
is the whole basis of this leg and of the record's two-sugar cargo;
PMID 8889805 (Miura et al. 1996) cloned the human UDP-galactose
translocator, and the PMIDs l03_gale already cites support its exchange
with UMP. Borrowed: every rate. The exchange coefficient is the
1/(U U T) low-occupancy value l03_gale uses for the UDP-Gal arm and that
l08_er_slc35a2 borrowed in turn, so all three legs of this transporter
stay on one scale. Assumed: equal coefficients for the two sugars, which
Segawa et al. do not give, and that they do not compete for the site. Both
legs read the same Golgi SLC35A2 amount and each is first order in its
own cytosolic sugar, so one transporter unit can run both at once, which
overstates it when both cytosolic pools are loaded. Giving the two legs
one shared occupancy denominator would change the UDP-Gal arm too, so it
belongs in l03_gale with its own comparison. Unknown, not zero: no Km,
turnover number or relative preference between the two sugars is used.

What changes and who sees it. The cytosolic UDP-GalNAc pool of
l02_slc35d1 and the lumenal UMP of l03_gale fall together while the
Golgi UDP-GalNAc donor and the cytosolic UMP of l02_dolichol rise, one
for one in both pairs, so each pair moves against the other and the
exchange stops when the lumenal counter-substrate runs out. Only the
inward arm is traced, as l03_gale states for the UDP-Gal leg. The
lumenal UMP had two draws once this leg is added and no allocation
policy, so one is added at its declaration in l03_gale. The cytosolic
sugar already carries the policy l02_slc35d1 put on it, where SLC35D1
competes for the same pool, so ER delivery of UDP-GalNAc and this Golgi
delivery now draw one source.

What uses the delivered cargo and recycles the counter-substrate. The
Golgi donor is consumed by GALNT1 and the other polypeptide
N-acetylgalactosaminyltransferases, which initiate mucin-type O-glycans
and each release one lumenal UDP; this file does not regenerate lumenal
UMP from that UDP, exactly as l03_gale says of its own arm, so the ENTPD
step that would close the cycle stays outside both files and the lumenal
UMP remains a supplied input. The displaced UMP leaves to the cytosolic
pool of l02_dolichol, where the dolichol cycle accounts for it. The
transporter is read and retained, and l03_gale owns its stock, its
supply and its loss, so changing SLC35A2 there moves both sugars.

Count each sugar across its cytosolic and Golgi pools and the
transferase extents, and one UMP displaced per sugar delivered. Compare
Golgi UDP-GalNAc, GALNT1 transfer and Golgi UDP-Gal at matched SLC35A2
as cytosolic UDP-GalNAc varies, including zero, and at 0 against 1 U
lumenal UMP as l03_gale suggests for its arm. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_galnt1 import donor as golgi_galnac
from runs.contributions.l02_dolichol import ump
from runs.contributions.l02_slc35d1 import galnac_c
from runs.contributions.l03_gale import carrier, counter


class SugarExchange(Component):
    """One SLC35A2 site exchanging a cytosolic nucleotide sugar for lumenal UMP."""

    source = (
        "R-HSA-735702 with PMID 11784306 for UDP-GalNAc as a substrate "
        "of the human UDP-galactose transporter. Borrow the 1/(U U T) "
        "low-occupancy exchange coefficient of l03_gale, inward arm "
        "only, one UMP displaced per sugar, carrier read and retained. "
        "No competition with the UDP-Gal leg is represented."
    )
    carrier: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    transport = cycle(
        rate=exchange * carrier * sugar * counter,
        per_cycle=[spend(1, sugar), spend(1, counter), form(1, lumen), form(1, exported)],
        publish_extent=True,
    )


# No new stock: the transporter, both UDP-GalNAc pools and both UMP pools
# are declared elsewhere, so this file declares nothing and starts nothing.
parts: tuple[Component, ...] = (
    SugarExchange(carrier=carrier, sugar=galnac_c, lumen=golgi_galnac, counter=counter,
                  exported=ump).named("l08b_slc35a2_udp_galnac_exchange"),
)
start: dict[Stock, Quantity] = {}
