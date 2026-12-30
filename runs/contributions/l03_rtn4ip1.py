"""Q8WWV3 RHEA:83235. PMID 37884807 in vitro reduction of
3-demethylubiquinone. Treat access to the late COQ7 product
in vivo as conditional. Choose NADH in this comparison. Retain
COQ3 on the bound ring until methylation in either redox state.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_coq7 import bound, late, sam, sah, nadh, nad
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import ubiquinol
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class RingReduction(Component):
    source = (
        "Choose matrix-side active RTN4IP1 with buffered protons. "
        "Assume unit-input 1/T reduction competing with direct "
        "COQ3 methylation, then use the same methylation coefficient "
        "for the hydroquinone. Preserve both electrons in QH2."
    )
    enzyme: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    reduce = cycle(
        rate=reduction * enzyme * ring * donor,
        per_cycle=[move(1, ring, reduced), move(1, donor, spent)], publish_extent=True,
    )
    finish = cycle(
        rate=transfer * reduced * sam,
        per_cycle=[spend(1, reduced), move(1, sam, sah), form(1, free), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_rtn4ip1", U)
reduced = cell.stock(matrix, "late_coq_with_3_demethyl_q10h2", U)
route = RingReduction(enzyme=active, ring=bound, reduced=reduced, donor=nadh,
                      spent=nad, sam=sam, sah=sah, free=late, product=ubiquinol)
# PMID 29449567 row 4172 primary human nondividing hepatocytes,
# 82.855 and 93.307 h. Assume mean for matrix activity at 10 min/T.
loss = 0.693147 / (88.081 * 6 * T)
# RTN4IP1 (UniProt Q8WWV3, RHEA:83235) supplies the matrix pool read by RingReduction.
# Combine matrix entry and maturation into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "RTN4IP1", active, 0 * U / T,
    source='Optional active matrix cohort.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    route, Access(pool=bound).named("demethyl_q10_access"),
    *expression_birth.parts,
    degradation(active, loss, source="Hepatocyte turnover proxy above."),
)
# Compare complex III input after equal demethoxy-Q pulses.
# NADH used here equals residual reduced ring plus QH2 delivered.
start: dict[Stock, Quantity] = {active: 0 * U, reduced: 0 * U}
start.update(expression_birth.start)
