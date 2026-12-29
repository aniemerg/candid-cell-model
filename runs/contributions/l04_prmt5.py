"""Methylate a small SmD1 cohort committed to U1 assembly.

CPX-696 roster (4 each O14744, P54105, Q9BQA1) and Description. Track
active CLNS1A-PRMT5 complexes in cytosol. Rapid exchange lets this route
draw on the shared nuclear SAM pool. Count two separate SAM transfers
to one representative SmD1 arginine. Human pICln complex studies
(PMID 11747828) support enhanced SMN association after dimethylation.
R-HSA-191790. Count one prepared Sm allotment per tracked SmD1.
Supply other Sm proteins implicitly. Both forms now occupy the same
finite SMN slots as preprocessed Sm sets. A supplied U1 RNA and ATP
are required by l01_smn before import. Compare 0 vs 1 U active PRMT5
at matched U1 RNA input, tracking prepared Sm waiting for SMN and U1
delivery. Each load removes one allotment and one free complex, and
only the existing assembly step releases SMN.

Assume turnover of the active methylosome over 10 T. Each methyl step
runs at 1/T at one U enzyme and four U SAM before competition. The twofold
assembly preference is illustrative, without a measured kinetic ratio.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l01_smn as smn, l07_kmt2a as pool
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmTransfer(Component):
    source = "CPX-696. One enzyme-retaining transfer per encounter, one SAH per SAM."
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * donor * substrate,
        per_cycle=[spend(1, donor), spend(1, substrate), form(1, spent), form(1, product)],
        publish_extent=True,
    )


class U1Supply(Component):
    source = "PMID 11747828. Faster SMN capture of symmetric dimethylarginine."
    plain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(plain, capacity=ceiling * plain, grant=proportional)
    # Preserve nominal 0.5 and 1 per T hazards at 0.25 U free SMN.
    basal = parameter(2 / (U * T), nonnegative=True)
    favored = parameter(4 / (U * T), nonnegative=True)
    direct = cycle(rate=basal * plain * available,
                   per_cycle=[spend(1, plain), spend(1, available), form(1, loaded)],
                   publish_extent=True)
    assisted = cycle(rate=favored * modified * available,
                     per_cycle=[spend(1, modified), spend(1, available), form(1, loaded)],
                     publish_extent=True)


enzyme = cell.stock(cytosol, "active_clns1a_prmt5", U)
plain = cell.stock(cytosol, "u1_smd1_unmodified", U)
mono = cell.stock(cytosol, "u1_smd1_mma", U)
di = cell.stock(cytosol, "u1_smd1_sdma", U)
assembly = U1Supply(plain=plain, modified=di, available=smn.smn, loaded=smn.loaded)
parts: tuple[Component, ...] = (
    assembly,
    synthesis(enzyme, 0.1 * U / T, source="Effective cytosolic methylosome assembly."),
    degradation(enzyme, 0.1 / T, source="Slow loss of active PRMT5 complexes."),
    *(SmTransfer(
        enzyme=enzyme, donor=pool.sam, spent=pool.sah, substrate=a, product=b,
    ).named(name) for a, b, name in ((plain, mono, "smd1_first"), (mono, di, "smd1_second"))),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, plain: 0.1 * U, mono: 0 * U, di: 0 * U}
