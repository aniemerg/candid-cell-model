"""Extend the l10_etf medium-chain pulse without consuming free CoA.

Q99714 GO:0003857 IDA 639454-56 and 639458, RHEA:22432. Human UniProt
Q99714 describes short and medium straight chains with preference for C4.
Test C8 as a possible substrate, without assuming HSD17B10 dominates this
step. Human ECHS1 UniProt P30084 motivates trans-2 hydration to the 3S
form. Keep ER and peroxisomal 3R species separate. Buffer water and
protons. Count only catalytically available enzyme outside RNA complexes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l10_etf import octenoyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MediumChainOxidation(Component):
    source = (
        "Forward pulse approximation before thiolysis. Assume 1 T hydration "
        "and slower 2 T oxidation at unit pools. l10_idh3 shares NAD. "
        "Follow l10_complex_i oxidation and the sum of C8 thioesters."
    )
    hydratase: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    hydration = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    hydrate = flow(source=enoyl, target=hydroxy, rate=hydration * hydratase * enoyl)
    oxidize = cycle(
        rate=activity * enzyme * hydroxy * oxidized,
        per_cycle=[spend(1, hydroxy), spend(1, oxidized), form(1, keto), form(1, reduced)],
        publish_extent=True,
    )


echs1 = cell.stock(matrix, "active_echs1", U)
active = cell.stock(matrix, "active_hsd17b10", U)
hydroxy = cell.stock(matrix, "hydroxyoctanoyl_coa_3s", U)
keto = cell.stock(matrix, "oxooctanoyl_coa_3", U)
reaction = MediumChainOxidation(hydratase=echs1, enzyme=active, enoyl=octenoyl,
                                hydroxy=hydroxy, keto=keto, oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (
    reaction,
    *(part for enzyme in (echs1, active) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume import balances initial enzyme loss."),
        degradation(enzyme, 0.1 / T, source="Illustrative lifetime 10 T."),
    )),
)
# Synthetic equal enzyme stocks, products enter only through this pulse.
start: dict[Stock, Quantity] = {echs1: 1 * U, active: 1 * U, hydroxy: 0 * U, keto: 0 * U}
