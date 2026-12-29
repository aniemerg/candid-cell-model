"""MAR08770. GGT1 transfers the glutamyl group to alanine outside.
After uptake GGCT releases one alanine for LAT2 and one oxoproline
for OPLAH. Compare OPLAH ATP use and GSS access to glutamylcysteine
at matched extracellular GSH and alanine, varying uptake from zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_ggct import ga
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ggt1 import ala_pair


class RenalDipeptideEntry(Component):
    source = (
        "PMID 3997870 mouse kidney evidence for intact gamma-glutamyl "
        "amino acid transport. PMID 18515354 human GGCT substrate. "
        "Human renal carrier identity and alanine-conjugate permeability "
        "unresolved. Default off, compare 0.1/T net entry (one surface "
        "GGT1 lifetime) during external loading with constant driving "
        "conditions. No specific cotransported ion assigned."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    uptake = parameter(0 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=uptake * outside, publish_total=True)


route = RenalDipeptideEntry(outside=ala_pair, inside=ga)
parts: tuple[Component, ...] = (route, Access(pool=ala_pair).named("external_glutamylalanine_access"))
start: dict[Stock, Quantity] = {}
