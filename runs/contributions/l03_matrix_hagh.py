"""MAR08511, Q16775 mitochondrial glyoxalase II. PMID 24333633
radiotracer uptake and hydrolysis in isolated mitochondria support
an alternative GSH supply. Represent this as optional effective
permeability, without assigning the carrier or a human uptake rate.
Keep D-lactate distinct from the cytosolic L-lactate pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l02_glrx2 import reduced
from runs.contributions.l03_hagh import ester
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixGlyoxalase(Component):
    source = (
        "Assume dilute entry at one tenth the reference cytosolic "
        "clearance scale with inward trapping. Borrow l03_hagh 2/T "
        "and 1 U half-saturation for the mature mitochondrial enzyme. "
        "Buffer water, metal and H+."
    )
    enzyme: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    gsh: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    entry = parameter(0.1 / T, nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # HAGH Q16775, human apparent Km 187 uM for S-D-lactoylglutathione, PMID 8550579.
    # Assume 1000 micromolar per U for s_d_lactoylglutathione. Replace the assumed midpoint and retain the limiting rate.
    apparent_hagh_inside = parameter(0.187 * U, within=(1e-8, 100000))
    uptake = flow(source=outside, target=inside, rate=entry * outside, publish_total=True)
    recover = cycle(rate=turnover * enzyme * inside / (apparent_hagh_inside + inside),
                    per_cycle=[spend(1, inside), form(1, gsh), form(1, acid)], publish_extent=True)


active = cell.stock(matrix, "active_mitochondrial_hagh", U)
cargo = cell.stock(matrix, "s_d_lactoylglutathione", U)
acid = cell.stock(matrix, "d_lactate", U)
# Mathieson PMID 29449567 Data 2 row 1945, nondividing human
# hepatocytes 312.463 and 315.779 h. Use whole protein as a
# matrix proxy. Assume 10 min/T as for CPT2.
loss = 0.693147 / (314.121 * 6 * T)
parts: tuple[Component, ...] = (
    MatrixGlyoxalase(enzyme=active, outside=ester, inside=cargo, gsh=reduced, acid=acid),
    Access(pool=ester).named("cytosolic_lactoylglutathione_access"),
    synthesis(active, loss * (0.1 * U), source="Assume matrix cohort one tenth cytosolic."),
    degradation(active, loss, source="Use total HAGH turnover as a matrix proxy."),
)
# At matched GLO1 input vary entry. Every diverted ester holds one
# cytosolic GSH equivalent until it appears in the matrix as free GSH.
start: dict[Stock, Quantity] = {active: 0.1 * U, cargo: 0 * U, acid: 0 * U}
