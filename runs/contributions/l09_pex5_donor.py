"""R-HSA-8953917, PMID 18359941 and PMID 21554508.
Use the post-import site already containing PEX5 and PEX13/14/2/10/12.
Recruit one intact cytosolic E2D conjugate as an alternative to
loading from the pooled activated package on site. PEX5S use is
inferred from PEX5L. Count one of UBE2D1/2/3 per conjugate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_pex5l_tag import occupied as pts2, bound as pts2_bound
from runs.contributions.l08_pts1 import retained, bound
from runs.contributions.l09_uba1 import charged
from runs.contributions.l09_turnover import Access


class ReceptorDonorBinding(Component):
    source = (
        "Borrow PTS1 engagement time 1 T with unit charged E2D. "
        "The corresponding transfer step returns the free E2 and leaves "
        "one Ub on PEX5. Keep the import site intact through extraction, "
        "without converting hepatocyte PEX14 half-life to site turnover."
    )
    site: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * site * donor,
                 per_cycle=[spend(1, site), spend(1, donor), form(1, engaged)],
                 publish_extent=True)


# Compare availability for KLHDC10 at matched UBA1 charging and ACOT4 input.
parts: tuple[Component, ...] = (
    # R-HSA-9033485, PMID 19208625. In PTS2 the bound intermediate
    # also holds PEX7. Reuse l08_pex5l_tag for the Cys11 transfer
    # and recovery of idle UBE2D. Each event draws only one Ub.
    # Compare PEX5L:PEX7 extraction at matched PTS1 demand.
    ReceptorDonorBinding(site=pts2, donor=charged, engaged=pts2_bound).named("pts2_donor_binding"),
    Access(pool=pts2).named("pts2_retained_pex5l_access"),
    ReceptorDonorBinding(site=retained, donor=charged, engaged=bound),
    Access(pool=retained).named("pts1_retained_pex5_access"),
)
start: dict[Stock, Quantity] = {}
