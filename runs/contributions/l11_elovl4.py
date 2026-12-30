"""Follow a single very-long-chain elongation round at the ER.

Compare ELOVL3 and FASN malonyl-CoA availability and HACD1 product
with and without ELOVL4. Each condensation retains the incoming chain,
adds two carbons, releases CO2 and frees one of the two CoAs. Full
completion via TECR consumes two NADPH in total.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_fasn import malonyl
from runs.contributions.l02_hacd1 import hydroxy
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l12_hsd17b12 import hsd
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VeryLongCondensation(Component):
    source = (
        "Q9GZR5 RHEA:32727 PMID 20937905 human elongase specificity, "
        "PMC2525561 mammalian ELOVL4 products. Select a saturated "
        "C26 to C28 round, using l02_hacd1 generic VL stocks for C28 "
        "only in this pulse. Assume shared HSD17B12 at low occupancy "
        "and access to existing HACD1. Borrow l10_pparg condensation "
        "and l12_hsd17b12 reduction scales of 1/T at unit inputs. "
        "Buffer protons. Exclude another round for the product."
    )
    enzyme: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    extender: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    condensation = parameter(1 / (U * U * T), nonnegative=True)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(rate=condensation * enzyme * chain * extender,
                   per_cycle=[move(1, chain, keto), spend(1, extender), form(1, released), form(1, co2)],
                   publish_extent=True)
    reduce = cycle(rate=reduction * reductase * keto * donor,
                   per_cycle=[move(1, keto, alcohol), move(1, donor, spent)], publish_extent=True)


active = cell.stock(cytosol, "er_active_elovl4", U)
chain = cell.stock(cytosol, "hexacosanoyl_coa", U)
keto = cell.stock(cytosol, "three_oxooctacosanoyl_coa", U)
route = VeryLongCondensation(enzyme=active, reductase=hsd, chain=chain, extender=malonyl, keto=keto,
                             alcohol=hydroxy, released=coa, co2=gas, donor=nadph, spent=nadp)
supply = synthesis(active, 0.1 * U / T, source="Assume steady ER insertion at unit abundance.")
loss = degradation(active, 0.1 / T, source="Borrow HSD17B12 10 T mean lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, chain: 0 * U, keto: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l11_elovl4_active_access"),
)
