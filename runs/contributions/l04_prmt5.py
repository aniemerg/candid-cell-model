"""Methylate a small SmD1 cohort committed to U1 assembly.

CPX-696 roster (4 each O14744, P54105, Q9BQA1) and Description. Track
active CLNS1A-PRMT5 complexes in cytosol. Rapid exchange lets this route
draw on the shared nuclear SAM pool. Count two separate SAM transfers
to one representative SmD1 arginine. Human pICln complex studies
(PMID 11747828) support enhanced SMN association after dimethylation.
Allow slower basal assembly from untreated material. Assume other Sm
proteins, U1 RNA, SMN and import available. Count only extra U1 furnished
by a closed precursor pulse one tenth the preassembled U1 cohort.

Assume turnover of the active methylosome over 10 T. Each methyl step
runs at 1/T at one U enzyme and four U SAM before competition. The twofold
assembly preference is illustrative, without a measured kinetic ratio.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_u1 as u1, l07_kmt2a as pool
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
    source = "PMID 11747828. Lump SMN handoff, assembly and nuclear arrival."
    plain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(plain, capacity=ceiling * plain, grant=proportional)
    basal = parameter(0.5 / T, nonnegative=True)
    favored = parameter(1 / T, nonnegative=True)
    direct = flow(source=plain, target=particle, rate=basal * plain, publish_total=True)
    assisted = flow(source=modified, target=particle, rate=favored * modified, publish_total=True)


enzyme = cell.stock(cytosol, "active_clns1a_prmt5", U)
plain = cell.stock(cytosol, "u1_smd1_unmodified", U)
mono = cell.stock(cytosol, "u1_smd1_mma", U)
di = cell.stock(cytosol, "u1_smd1_sdma", U)
assembly = U1Supply(plain=plain, modified=di, particle=u1.free_u1)
parts: tuple[Component, ...] = (
    assembly,
    synthesis(enzyme, 0.1 * U / T, source="Effective cytosolic methylosome assembly."),
    degradation(enzyme, 0.1 / T, source="Slow loss of active PRMT5 complexes."),
    *(SmTransfer(
        enzyme=enzyme, donor=pool.sam, spent=pool.sah, substrate=a, product=b,
    ).named(name) for a, b, name in ((plain, mono, "smd1_first"), (mono, di, "smd1_second"))),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, plain: 0.1 * U, mono: 0 * U, di: 0 * U}
