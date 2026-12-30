"""Q9Y5R4 RHEA:42896 PMID 35260756 supports MTRF1L methylation
and reports no large bulk translation defect in glucose-grown cells.
Interpret incoming l03_gfm1 release factor as initially unmodified.
Keep its activity intact. Compare equal termination rates as a null
model, separating donor consumption from changes in stop clearance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_gfm1 import after, chain, release
from runs.contributions.l03_gfm2 import post
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class ReleaseFactorMethylation(Component):
    source = "Borrow METTL8 unit methylation and GFM1 route release scales. Buffer H+ and water."
    writer: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    stop: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    methylate = cycle(rate=k * writer * bare * donor,
                      per_cycle=[move(1, bare, marked), move(1, donor, spent)], publish_extent=True)
    terminate = cycle(rate=cleavage * marked * stop,
                      per_cycle=[move(1, stop, empty), form(1, peptide)], publish_extent=True)


active = cell.stock(matrix, "active_hemk1", U)
marked = cell.stock(matrix, "methylated_mtrf1l", U)
# HEMK1 (UniProt Q9Y5R4, RHEA:42896) supplies the matrix pool read by
# ReleaseFactorMethylation.
# Combine matrix entry and maturation into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "HEMK1", active, 0 * U / T,
    source='Optional HEMK1 cohort.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    ReleaseFactorMethylation(writer=active, bare=release, marked=marked,
                             donor=sam, spent=sah, stop=after, empty=post, peptide=chain),
    Access(pool=release).named("mtrf1l_access"),
    Access(pool=after).named("terminal_arg_release_access"),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow MTRF1L mean lifetime."),
    degradation(marked, 0.1 / T, source="Equal turnover of both forms."),
)
# At fixed GFM1 input vary HEMK1. One SAH for each marked
# factor including subsequent losses, independent of release count.
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
start.update(expression_birth.start)
