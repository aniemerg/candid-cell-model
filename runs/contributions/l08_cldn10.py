"""P78369-1 RHEA:34963, cation-selective CLDN10b. TAL model
doi:10.1152/physrev.00055.2017, lumen-positive voltage supports
paracellular sodium reabsorption alongside NKCC2. Exclude the
distinct anion-selective isoform.

At equal ROMK, NKCC2 and tubular ions compare sodium partition
between paracellular flux and pump-dependent uptake. Both draw on
the same finite lumen. Include interstitial and intracellular Na.
Vary the voltage bias separately, without deriving voltage from
the existing ROMK flux or predicting electrical balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_nkcc2 import na
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TalJunction(Component):
    source = (
        "Assume complete junctional pores and equal volumes. Borrow "
        "CLDN16/19 permeability at zero voltage. Weight luminal drive "
        "by exp(F V/RT), about 1.45 for an illustrative +10 mV at "
        "310 K. Before allocation, net flux reverses at electrochemical "
        "balance. No approximation to the full current-voltage curve."
    )
    channels: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    interstitium: Stock = reads_amount(U)
    bias = parameter(1.45, within=(0.001, 1000))
    permeability = parameter(0.05 / (U * T), nonnegative=True)
    absorb = flow(source=lumen, target=interstitium, rate=permeability * channels * bias * lumen,
                  publish_total=True)
    return_na = flow(source=interstitium, target=lumen, rate=permeability * channels * interstitium,
                     publish_total=True)


channels = cell.stock(cytosol, "tal_junction_cldn10b", U)
route = TalJunction(channels=channels, lumen=na, interstitium=sodium_out)
parts: tuple[Component, ...] = (
    route, Access(pool=na).named("tal_luminal_sodium_access"),
    synthesis(channels, 0 * U / T, source="Optional TAL junction cohort."),
    degradation(channels, 0.1 / T, source="Borrow CLDN15 10 T lifetime."),
)
start: dict[Stock, Quantity] = {channels: 0 * U}
