"""Optional local DNA breathing at otherwise recruitable rDNA promoters.

R03 CPX-25754, ComplexTab 1757, ECO:0000353. Each modeled promoter in
the wrapping scenario has one stable H2A type 1 nucleosome near its edge.
Count promoter conformations only, with no histone exchange or change to
the global open fraction. SL1 capacity stays assigned while occluded.
Reconstituted rDNA with mouse nuclear extract (PMCID PMC2938192) motivates
blocking initiation but leaving elongation alone. The variant and position
on human rDNA are assumptions.

Li et al. PMID 15580276 measured ~250 ms wrapped and ~10–50 ms exposed
in model nucleosomes by fluorescence. Borrow only the 0.04–0.2 ratio of
exposure to rewrapping rates. Set rewrapping to 1/T in the comparison,
with unwrapping 0.1/T as a central illustration. T is uncalibrated.
Reference templates have no overlapping nucleosome by construction.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l07_sl1 import sl1_ready
from runs.nuclear_inventory import cell, nucleus


class PromoterWrapping(Component):
    source = (
        "CPX-25754 Description and PMID 15580276. Spontaneous conformational "
        "exchange shares the unoccupied slots with Pol I and eNoSC."
    )
    exposed: Stock = reads_amount(U)
    wrapped: Stock = reads_amount(U)
    rewrap = parameter(0 / T, nonnegative=True)
    unwrap = parameter(0.1 / T, nonnegative=True)
    occlude = flow(source=exposed, target=wrapped, rate=rewrap * exposed, publish_total=True)
    expose = flow(source=wrapped, target=exposed, rate=unwrap * wrapped, publish_total=True)


wrapped = cell.stock(nucleus, "wrapped_rdna_promoters", U)
start: dict[Stock, Quantity] = {wrapped: 0 * U}
breathing = PromoterWrapping(exposed=sl1_ready, wrapped=wrapped)
parts: tuple[Component, ...] = (breathing,)
