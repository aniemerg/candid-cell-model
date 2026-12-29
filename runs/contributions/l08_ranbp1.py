"""Complex Portal CPX-26763, human 1:1:1. PMID 14585972 examines
RanBP1 effects on Ran-GAP association and hydrolysis in vitro. Model
the assisted branch only, without requiring RanBP1 for all hydrolysis.

Compete for cytosolic Ran-GTP with membrane recruitment and transportin
displacement. Return GDP-bound Ran to RCC1. Count soluble catalytic
monomers separately from the envelope SUMO-RanGAP1 dimer cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ran_fusion import ran
from runs.contributions.l08_ran_nup import gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SolubleRanReset(Component):
    source = (
        "Assume sequential capture at the TNPO1 unit-input rate. "
        "Use 1 T for bound hydrolysis plus dissociation, lumping rapid "
        "chemistry and partner release. Ignore spontaneous hydrolysis."
    )
    loaded: Stock = reads_amount(U)
    bp: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(gap, capacity=ceiling * gap, grant=proportional)
    bind = cycle(rate=capture * loaded * bp, per_cycle=[move(1, loaded, pair), spend(1, bp)])
    assemble = cycle(rate=capture * pair * gap,
                     per_cycle=[move(1, pair, ternary), spend(1, gap)], publish_extent=True)
    reset = cycle(rate=release * ternary,
                  per_cycle=[move(1, ternary, gdp), form(1, pi), form(1, gap), form(1, bp)],
                  publish_extent=True)


bp, pair, gap, ternary = (
    cell.stock(cytosol, name, U) for name in
    ("ranbp1", "ran_gtp_ranbp1", "soluble_rangap1", "ran_gtp_ranbp1_rangap1")
)
route = SolubleRanReset(loaded=gtp, bp=bp, pair=pair, gap=gap, ternary=ternary, gdp=ran, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(gap, 0.05 * U / T, source="Assume steady supply at 1 U free soluble GAP."),
    degradation(gap, 0.05 / T, source="Borrow 20 T free lifetime from unmodified dimer."),
)
# Conserved RanBP1 pulse. Include pair and ternary in both Ran and RanBP1 totals.
start: dict[Stock, Quantity] = {bp: 1 * U, pair: 0 * U, gap: 1 * U, ternary: 0 * U}
