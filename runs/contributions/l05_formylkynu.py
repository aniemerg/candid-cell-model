"""Human-GEM MAR04218 and MAR04219 propose an alternative order
for two hydrolyses of the TDO2 product. KYNU first gives alanine
and N-formylanthranilate, which l06_formylanthranilate supplies to
AFMID. The usual AFMID-first route passes through kynurenine.
Select this model hypothesis for a dilute hepatic pulse. The human
KYNU study doi:10.1111/j.1432-1033.1996.0460u.x supports weak
kynurenine activity but does not calibrate the N-formyl substrate.

At matched precursor input vary the alternative coefficient and
compare KMO supply and LAT2 alanine access. Both complete routes
conserve 11 carbons as 3 alanine, 7 anthranilate and 1 formate.
No extra formate on the KYNU step. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l02_afmid import precursor
from runs.contributions.l05_kynu import KynurenineCleavage, active, alanine
from runs.contributions.l06_formylanthranilate import amide
from runs.contributions.l09_turnover import Access


class FormylCleavage(KynurenineCleavage):
    source = (
        "Q16719 model assignment only. Borrow l05_kynu weak substrate "
        "coefficient 1/250 per U per T under low combined occupancy. "
        "Set slope to zero to exclude the proposed branch."
    )


parts: tuple[Component, ...] = (
    Access(pool=precursor).named("formylkynurenine_access"),
    FormylCleavage(active=active, kyn=precursor, alanine=alanine, anthranilate=amide),
)
start: dict[Stock, Quantity] = {}
