"""GP-P22830-0006783. Holofrataxin hands ferrochelatase its iron.

PMID 15123683 (Yoon and Cowan 2004, human proteins in vitro; abstract
read) reports that the ferrochelatase crystal structure shows a
candidate iron-donor binding site on the matrix face of the homodimer,
that human holofrataxin is a high-affinity iron binding partner of
ferrochelatase, and that it both delivers iron to the enzyme and
mediates the terminal step of heme synthesis. The paper argues that
the different affinities of holofrataxin for ferrochelatase and for
ISCU let it direct iron between heme and cluster synthesis.

l03_fech inserts iron into protoporphyrin IX straight from the shared
ferrous pool of l01_niaufx, and l03_fxn_iron loads mature frataxin
with ferrous iron but deliberately hands it to nobody. The donation is
the missing link. Here the ferrous monomer docks on a competent FECH
site, its iron goes into the ring in one lumped step, and the empty
monomer returns to the mature pool of l03_mpp_fxn.

Another component sees two things. Heme b, and so the HCCS-accessible
heme of l03_cyc1, can now be made from frataxin-carried iron while the
free ferrous pool is low, and iron on frataxin acquires a committed
heme fate instead of only cycling back to the pool that NIAUFX and the
assembled ferroxidase of l03_fxn draw on. The two FECH routes compete
for the same sites and the same ring.

Docking and transfer are lumped, as the abstract resolves no
intermediate, and the ISCU arm of that discrimination stays open, as
l03_fxn_iron notes. Iron is conserved: one ferrous ion leaves the
monomer per heme formed. Protoporphyrin IX starts empty, so the
default cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_fech import active, product, ring
from runs.contributions.l03_fxn_iron import occupied
from runs.contributions.l03_mpp_fxn import mature
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class FrataxinDonation(Component):
    source = (
        "PMID 15123683 for the partnership, the direction and the "
        "competence of the holoprotein; the abstract gives no rate. "
        "Assumed: the 1/T saturating turnover and the independent 1 U "
        "midpoints of l03_fech, so a unit of holofrataxin and a unit of "
        "free ferrous iron deliver at the same rate, and the high "
        "affinity reported for the donor is not turned into a lower "
        "midpoint. Docking, transfer and ring metalation are one step. "
        "Two released protons stay buffered, as in l03_fech. The "
        "enzyme is read and retained."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    insert = cycle(
        rate=turnover * enzyme * donor / (1 * U + donor) * ring / (1 * U + ring),
        per_cycle=[spend(1, donor), form(1, empty), spend(1, ring), form(1, product)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    FrataxinDonation(enzyme=active, donor=occupied, empty=mature, ring=ring,
                     product=product).named("l03b_fech_frataxin_donation"),
)
# Sites, ring, heme b and the frataxin pools keep their owners' policies
# in l03_fech, l03_fxn_iron and l03_mpp_fxn. Illustrative: pulse
# protoporphyrin IX with low free iron and compare heme b with and
# without loaded frataxin.
start: dict[Stock, Quantity] = {}
