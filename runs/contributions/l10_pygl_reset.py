"""OPM-Q16816-P06737 cites PMID 22225877 for PhK and PP1 control.
The study supports GL recruitment, without establishing a PHKG1
requirement in liver. Keep hepatic activation in l10_phkg2 and
muscle PHKG1 separate. Compare UDP-glucose-sensitive glycogen
breakdown at equal Ca and increasing G6P. Sum hepatic a and b
before turnover. Each completed cycle takes one ATP to ADP and Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ppp1r3e import ppp1ca, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_phkg2 import pygl, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HepaticReset(Component):
    source = (
        "PMID 26519772 liver GL (PPP1R3B) and PP1. PMID 12765941 "
        "G6P stimulation of phosphorylase dephosphorylation. Assume "
        "fixed acetylation, buffered water and available granules. "
        "Borrow R3E unit-scale assembly and catalytic hazard. Assume "
        "twofold maximal stimulation with 1 U G6P midpoint. One "
        "activating Ser15 phosphate per PYGL subunit (NCBI Gene 5836)."
    )
    regulator: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * catalytic * regulator,
                    per_cycle=[move(1, regulator, bound), spend(1, catalytic)])
    dissociate = cycle(rate=release * bound,
                       per_cycle=[move(1, bound, regulator), form(1, catalytic)])
    reset = cycle(rate=activity * bound * active * (1 + sugar / (1 * U + sugar)),
                  per_cycle=[move(1, active, resting), form(1, pi)], publish_extent=True)


gl = cell.stock(cytosol, "granule_ppp1r3b", U)
bound = cell.stock(cytosol, "ppp1ca_r3b", U)
parts: tuple[Component, ...] = (
    HepaticReset(regulator=gl, catalytic=ppp1ca, bound=bound, sugar=g6p,
                 active=pygl, resting=resting, pi=phosphate_c),
    Access(pool=pygl).named("pygl_a_access"),
    Access(pool=gl).named("hepatic_gl_access"),
    synthesis(gl, 0 * U / T, source="Conditional liver GL pulse only."),
    degradation(gl, 0.05 / T, source="Assume free GL lifetime equal to PYGL."),
)
start: dict[Stock, Quantity] = {gl: 0 * U, bound: 0 * U}
