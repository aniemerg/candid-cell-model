"""Recruitment exposes the same HDAC1 pool to H3K18ac and H3K27ac.

Q13547 RHEA:58196. eLife 57663 mononucleosome data at 100 nM,
37 °C give CoREST(RCOR1) V/E 0.062 and 0.093 per minute for K18ac
and K27ac. Use their ratio for the RCOR3-associated HDAC1 of CPX-9068
as an explicit paralog approximation. Free HDAC1 activity was not
detected on these nucleosomes. No extra free enzyme flux. Restrict the
K18 cohort to the l07_k18 sites, excluding the UHRF1 allocation.

With 0.1 U RCOR3 docking sites compare free complex supply at equal
nuclear acetyl-CoA. Follow K18-directed YEATS4 and K27-directed BRD4.
Gross removal returns a site for CREBBP and EP300 and releases one
acetate per event. CPX-9068 supply and turnover remain in l10_corest.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_k18 import k18, k18ac
from runs.contributions.l07_sin3b import acetate
from runs.contributions.l10_corest import bound


class RcorK18Removal(Component):
    source = (
        "doi:10.7554/eLife.57663. Scale the existing K27 coefficient "
        "by the measured mononucleosome ratio. Assume simultaneous "
        "dilute substrates, buffered water and intact zinc-loaded enzyme."
    )
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter((0.4 * 0.093 / 0.0077 * 0.062 / 0.093) / (U * T), nonnegative=True)
    erase = cycle(
        rate=activity * active * marked,
        per_cycle=[move(1, marked, site), form(1, product)], publish_extent=True,
    )


erase = RcorK18Removal(active=bound, marked=k18ac, site=k18, product=acetate)
parts: tuple[Component, ...] = (erase,)
start: dict[Stock, Quantity] = {}
