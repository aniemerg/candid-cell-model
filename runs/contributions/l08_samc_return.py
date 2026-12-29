"""MAR07769. PMID 14674884 reconstituted human SLC25A26
supports counterexchange. l03_samc supplies the inward SAM trip
and TIM22-dependent carrier delivery. Add the opposing gross
request. Assume equal effective volumes, no directional bias and
dilute substrates. No additional donor supply or uniport.

At fixed matrix donor and low matrix SAH compare METTL8 and
AHCY turnover as nucleocytosolic SAH rises. Each outward SAM
returns one SAH. Transport conserves SAM plus SAH separately on
each side and total SAM across the two sides. Include downstream
methyl transfers separately. Matrix SAM allocation in l06_trmt11.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_samc import MatrixSAMImport, active, inside, outside
from runs.contributions.l09_turnover import Access


class MatrixSAMReturn(MatrixSAMImport):
    source = (
        "Mirror l03_samc 0.25/(U² T) coefficient with both sides "
        "exchanged. Net transport vanishes at equal SAM/SAH ratios "
        "in the absence of allocation constraints."
    )


reverse = MatrixSAMReturn(carrier=active, outside_sam=inside.sam, inside_sah=outside.sah,
                          inside_sam=outside.sam, outside_sah=inside.sah)
parts: tuple[Component, ...] = (
    reverse, Access(pool=outside.sah).named("nucleocytosolic_sah_access"),
)
start: dict[Stock, Quantity] = {}
