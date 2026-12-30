"""PGM2L1 links the GAPDH product to PGM1 priming.

Q6PCE3 RHEA:16769, PMID 17804405. Human glucose 1,6-bisphosphate
synthase activity with glucose 1-phosphate Km 0.32 mM, or 3.2 U at
the PGM1 100 µM/U scale. The 1.45 µmol/min/mg specific Vmax is not
a rate per model enzyme U. Donating the C1 phosphate of 1,3-BPG
bypasses PGK1 ATP formation but preserves the 3-PG output.
UniProt P36871 supports Ser117 priming yielding G6P. Only a separately
provided dephosphorylated cohort is recruited. Existing primed PGM1
supply and loss continue unchanged. Include the new enzyme phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_gapdh import bpg, pg3
from runs.contributions.l10_pgm1 import active
from runs.contributions.l01_pnp import ribose as r1p
from runs.contributions.l10_tymp import sugar as dr1p
from runs.contributions.l12_mpi import one as m1p
from runs.contributions.met_ribose15 import r15bp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlucoseBisphosphateSupply(Component):
    source = (
        "Assume independent saturation and 1 U 1,3-BPG midpoint, "
        "1/T maximum as for PGM1, followed by low-load phosphate "
        "transfer with 1 T delay at unit unprimed PGM1 and excess Mg."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    unprimed: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    # Q6PCE3, PMID 17804405. Four more acceptors for the same donor
    # and active sites. The new apparent midpoint and turnover fractions
    # are assumptions relative to G1P. A phosphate is moved from 1,3-BPG
    # to the acceptor. Only the glucose product primes PGM1 here.
    # Ignore individual sugar anomers and buffer protons.
    r1p: Stock = reads_amount(U)
    r15bp: Stock = reads_amount(U)
    dr1p: Stock = reads_amount(U)
    dr15bp: Stock = reads_amount(U)
    m1p: Stock = reads_amount(U)
    m16bp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    other_half = parameter(6.4 * U, within=(0.001, 1000))
    _demand = 1 + sugar / (3.2 * U) + (product + r1p + dr1p + m1p) / other_half
    _capacity = turnover * enzyme * donor / (1 * U + donor) / _demand
    # RHEA:70911
    relative_g6p = parameter(0.5, within=(0, 1))
    accept_g6p = cycle(
        rate=_capacity * relative_g6p * product / other_half,
        per_cycle=[move(1, product, intermediate), move(1, donor, spent)],
        publish_extent=True,
    )
    # RHEA:70899
    relative_r1p = parameter(0.25, within=(0, 1))
    accept_r1p = cycle(
        rate=_capacity * relative_r1p * r1p / other_half,
        per_cycle=[move(1, r1p, r15bp), move(1, donor, spent)],
        publish_extent=True,
    )
    # RHEA:70903
    relative_dr1p = parameter(0.25, within=(0, 1))
    accept_dr1p = cycle(
        rate=_capacity * relative_dr1p * dr1p / other_half,
        per_cycle=[move(1, dr1p, dr15bp), move(1, donor, spent)],
        publish_extent=True,
    )
    # RHEA:70907
    relative_m1p = parameter(0.1, within=(0, 1))
    accept_m1p = cycle(
        rate=_capacity * relative_m1p * m1p / other_half,
        per_cycle=[move(1, m1p, m16bp), move(1, donor, spent)],
        publish_extent=True,
    )
    transfer = parameter(1 / (U * T), nonnegative=True)
    produce = cycle(
        rate=_capacity * sugar / (3.2 * U),
        per_cycle=[move(1, sugar, intermediate), move(1, donor, spent)],
        publish_extent=True,
    )
    prime = cycle(
        rate=transfer * unprimed * intermediate,
        per_cycle=[move(1, unprimed, primed), move(1, intermediate, product)],
        publish_extent=True,
    )


pgm2l1 = cell.stock(cytosol, "active_pgm2l1", U)
glc16 = cell.stock(cytosol, "glucose_1_6_bisphosphate", U)
unprimed = cell.stock(cytosol, "unprimed_pgm1", U)
dr15bp = cell.stock(cytosol, "deoxyribose_1_5_bisphosphate", U)
m16bp = cell.stock(cytosol, "mannose_1_6_bisphosphate", U)
reaction = GlucoseBisphosphateSupply(
    r1p=r1p, r15bp=r15bp, dr1p=dr1p, dr15bp=dr15bp, m1p=m1p, m16bp=m16bp,
    enzyme=pgm2l1, donor=bpg, spent=pg3, sugar=g1p, intermediate=glc16,
    unprimed=unprimed, primed=active, product=g6p,
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=bpg).named("bpg13_access"),
    synthesis(pgm2l1, 0.05 * U / T, source="Assume steady 1 U delivery as for PGM1."),
    degradation(pgm2l1, 0.05 / T, source="Borrow PGM1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    pgm2l1: 1 * U, glc16: 0 * U, unprimed: 0 * U, dr15bp: 0 * U, m16bp: 0 * U,
}
