"""A finite pterin pulse links cytosolic NADPH to tyrosine supply.

R03 CPX-26768 Identifiers P35270(2), ECO:0000353, Description and
Complex properties. Human-GEM MAR04166 and MAR04167 specify two successive
cytosolic reductions. Count a lactoyl intermediate as an accounting state
internal to the route. It cannot supply other pathways. Treat both steps
as unsaturated with negligible occupancy of the shared active SPR dimer.
Ignore buffered protons. The competing thioredoxin reaction shares the
same NADPH supply. All rates and amounts are illustrative.

In a PAH-expressing cell, one pass of phenylalanine hydroxylation supplies
the existing L-tyrosine pool for YARS1. No pterin recycling or salvage
in this cohort. Supply NADPH to the shared pool and 6-pyruvoyl precursor
to this route to compare Tyr charging and thioredoxin reduction.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions import l05_txnrd1 as redox
from runs.contributions.l05_dtd1 import l_tyr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PterinReduction(Component):
    source = (
        "CPX-26768 and Human-GEM MAR04166/7. Assume equal effective rates "
        "matching the illustrative TXNRD1 coefficient per active dimer. "
        "Split a synthetic two turnovers per T of NADPH proportionally."
    )
    enzyme: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    first = parameter(1 / (U * U * T), nonnegative=True)
    second = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(nadph, capacity=ceiling * nadph, grant=proportional)
    reduce = cycle(
        rate=first * enzyme * precursor * nadph,
        per_cycle=[spend(1, precursor), spend(1, nadph), form(1, intermediate), form(1, nadp)],
        publish_extent=True,
    )
    finish = cycle(
        rate=second * enzyme * intermediate * nadph,
        per_cycle=[spend(1, intermediate), spend(1, nadph), form(1, product), form(1, nadp)],
        publish_extent=True,
    )


class PhenylalanineHydroxylation(Component):
    source = (
        "UniProt P00439 catalytic activity. Assume buffered oxygen and "
        "iron-loaded PAH with no allosteric lag. One turnover per T at "
        "unit substrates, retaining enzyme and the hydroxylated pterin."
    )
    enzyme: Stock = reads_amount(U)
    phenylalanine: Stock = reads_amount(U)
    bh4: Stock = reads_amount(U)
    tyrosine: Stock = reads_amount(U)
    carbinolamine: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * phenylalanine * bh4,
        per_cycle=[spend(1, phenylalanine), spend(1, bh4), form(1, tyrosine), form(1, carbinolamine)],
        publish_extent=True,
    )


dimer = cell.stock(cytosol, "active_spr_dimer", U)
pah = cell.stock(cytosol, "active_pah", U)
precursor = cell.stock(cytosol, "pyruvoyltetrahydropterin", U)
intermediate = cell.stock(cytosol, "spr_lactoyltetrahydropterin", U)
bh4 = cell.stock(cytosol, "tetrahydrobiopterin", U)
carbinolamine = cell.stock(cytosol, "4a_hydroxytetrahydrobiopterin", U)
phe = cell.stock(cytosol, "l_phenylalanine", U)
spr = PterinReduction(
    enzyme=dimer, nadph=redox.nadph, nadp=redox.nadp, precursor=precursor,
    intermediate=intermediate, product=bh4,
)
hydroxylation = PhenylalanineHydroxylation(
    enzyme=pah, phenylalanine=phe, bh4=bh4, tyrosine=l_tyr, carbinolamine=carbinolamine,
)
# SPR turnover. PMID 29449567 Data 2 row 7463 gives 290.101 and 249.216 h
# in nondividing primary human hepatocytes, gene-level match, measured in
# another sample. Borrow the 10 min/T convention of l03_cpt2_reverse. This
# replaces the earlier illustrative 10 T lifetime. PMID 35579278 EV2 Tab3
# row 4157 estimates 5.75e5 SPR copies per hepatocyte. No copies per U
# mapping is adopted, so the 0.5 U dimer scale stays synthetic.
spr_loss = 0.693147 / (269.6585 * 6 * T)
parts: tuple[Component, ...] = (
    spr, hydroxylation,
    synthesis(dimer, spr_loss * (0.5 * U), source="Balance 0.5 U active dimer against the loss above."),
    degradation(dimer, spr_loss, source="Hepatocyte half-life proxy above. Free dimer only."),
    # l10_spr_nas also draws free dimer into an inhibited state.
    Access(pool=dimer).named("active_spr_dimer_access"),
    synthesis(pah, 0.05 * U / T, source="Synthetic assembled supply balancing 0.5 U."),
    degradation(pah, 0.1 / T, source="Borrow the illustrative TXNRD1 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    dimer: 0.5 * U, pah: 0.5 * U, precursor: 0 * U, intermediate: 0 * U,
    bh4: 0 * U, carbinolamine: 0 * U, phe: 1 * U,
}
