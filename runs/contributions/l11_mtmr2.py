"""MTMR5 changes competition between two endosomal MTMR2 substrates.

At fixed MTMR2 compare SPG11 recruitment and PI5P available to PI5P4Ks
after adding MTMR5. Each event preserves a PI backbone and releases
one phosphate, independent of the chain chosen.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_mtmr6 import bis, five, plain
from runs.contributions.l09_spg11 import patch
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RegulatedMyotubularin(Component):
    source = (
        "Q13614 RHEA:39019. PMC153583 reports 4.6 and 3.4 fold activity "
        "increases in vitro with MTMR5 for PI3P and PI(3,5)P2 respectively "
        "(data not shown). Treat these as limiting gains in a conditional "
        "late endosome cohort with excess regulator and rapid association "
        "at assumed 1 U midpoint. Borrow MTM1 1/T turnover, assume equal "
        "1 U effective substrate midpoints. Buffered water."
    )
    enzyme: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    affinity = parameter(1 * U, within=(0.001, 1000))
    midpoint = parameter(1 * U, within=(0.001, 1000))
    _fraction = regulator / (affinity + regulator)
    _rate = activity * enzyme / (midpoint + mono + pair)
    clear = cycle(rate=_rate * mono * (1 + 3.6 * _fraction),
                  per_cycle=[move(1, mono, product), form(1, pi)], publish_extent=True)
    convert = cycle(rate=_rate * pair * (1 + 2.4 * _fraction),
                    per_cycle=[move(1, pair, remaining), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "endosomal_active_mtmr2", U)
regulator = cell.stock(cytosol, "endosomal_mtmr5", U)
parts: tuple[Component, ...] = (
    RegulatedMyotubularin(enzyme=enzyme, regulator=regulator, mono=patch, pair=bis,
                           product=plain, remaining=five, pi=phosphate_c),
    # MTMR2 is now also spent into the 2:2 MTMR2:SBF2 tetramer of
    # l06b_mtmr2_sbf2, the catalyst R-HSA-6809944 names, following PMID
    # 16399794. Retirement here and that assembly both draw on this pool,
    # so it needs one shared ceiling, declared with the stock. No import
    # of that module is added here, so nothing points back into it.
    Access(pool=enzyme).named("endosomal_mtmr2_access"),
    *(part for stock in (enzyme, regulator) for part in (
        synthesis(stock, 0 * U / T, source="Optional endosomal protein pulse."),
        degradation(stock, 0.05 / T, source="Borrow MTM1 mean 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, regulator: 0 * U}
