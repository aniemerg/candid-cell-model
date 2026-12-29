"""Share the ZNF692 S470 route with the beta1 AMPK cohort.

OPM-Q9Y478-Q9BU19. PMID 17097062 supports direct AMPK action,
without establishing a beta preference. Select alpha1-beta1-gamma2
as in the HNF4α comparison. PRKAB1 is the scaffold, with phosphate
transfer by alpha1. Total liver beta1 cannot calibrate this active
fraction. Assume rapid access to both free and DNA-bound ZNF692.
Use the same rate and ATP and AMP scales as the eEF2K route.

With alpha2 absent compare 0 and 0.4 U active trimer at positive
PCK1 input. Additional ATP demand coincides with reduced active
PCK1 supply and thus reduced GTP demand for PEP. Either trimer
spends one ATP per S470 transition. Both draw from the same free
and neutral stocks, with no duplicate phosphorylation of a chain.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l07_znf692 as z
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l10_ampk import active, atp_c, adp_c, amp


parts: tuple[Component, ...] = tuple(
    AMPKInput(trimer=active, kinase=x, marked=y, atp=atp_c, adp=adp_c,
              signal=amp, boost=9).named("beta1_arebp_" + name)
    for name, x, y in (("free", z.plain, z.marked), ("bound", z.p.neutral, z.p.silenced))
)
start: dict[Stock, Quantity] = {}
