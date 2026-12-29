"""Q9Y490, PMID 15070891. Vinculin recognizes exposed talin
rod sites. Test a tension-permissive alphaVbeta3 adhesion cohort.
Vary tenascin at matched competent vinculin and follow competing
paxillin and cadherin engagement. Count one TLN1, tenascin site,
integrin and vinculin in the retained state.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_vcl import free
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_tenascin import adhesion
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TalinRetention(ProteoglycanRetention):
    source = (
        "Use one effective open contact per ligated talin, with "
        "1 T unit capture and 4 T residence. Assume occupancy delays "
        "adhesion release and partitions from MAGI1-positive sites. "
        "No direct MAGI1 displacement or force measurement inferred."
    )


held = cell.stock(cytosol, "tnc_itgav_itgb3_tln1_vcl", U)
parts: tuple[Component, ...] = (TalinRetention(core=free, partner=adhesion, bound=held),)
start: dict[Stock, Quantity] = {held: 0 * U}
