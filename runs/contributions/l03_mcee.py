"""Q96PE7 RHEA:20553 and Reactome R-HSA-71020.4 support
reversible matrix epimerization. Interpret the original l10_propionyl
MCEE flux as the forward limb from PCC product D (S) to MMUT
substrate L (R). Use that same fixed active metal-loaded enzyme
for the opposite limb over the short acyl pulse.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyl import AcylIsomerization, d_methylmalonyl, l_methylmalonyl, mcee


class EpimerReturn(AcylIsomerization):
    source = (
        "PMID 11481338. Assume dilute kinetics and equal forward "
        "and reverse coefficients of 0.5/(U T), giving equal epimer "
        "amounts in an isolated pair at equilibrium by assumption. "
        "No change of acyl carbon count or release of free CoA."
    )


reverse = EpimerReturn(active=mcee, substrate=l_methylmalonyl,
                        product=d_methylmalonyl).named("mcee_reverse")
# At fixed L input compare active MCEE vs absence. Rapid return
# withholds substrate from MMUT. D plus L plus cumulative MMUT
# turnover equals initial inventory plus cumulative PCC delivery.
parts: tuple[Component, ...] = (
    reverse, Access(pool=l_methylmalonyl).named("methylmalonyl_r_access"),
)
start: dict[Stock, Quantity] = {}
