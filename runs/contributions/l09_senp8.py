"""Q96LD8, PMID 28475037. Model cis modification of loaded Ubc12.

Separate the UBE2M thioester from the less productive lysine-linked
conjugate. Assume the latter is fully unavailable for cullin transfer
until SENP8 acts. Count a single NEDD8 per affected E2. The 51 nM Km
(PMID 12759362) is for NEDD8-AMC and does not specify Ubc12 affinity.
No direct editing of assembled cullins. Recovery releases mature NEDD8
without restoring E1 activation or undoing upstream ATP cost.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l09_ube2m import free, loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class Ubc12Editing(Component):
    source = (
        "PMID 28475037 Fig 3. Assume a minor cis diversion at one tenth "
        "of the unit CUL3 transfer hazard. Set half saturation at one "
        "quarter of the starting E2 cohort and match 1/T recovery there "
        "at unit SENP8. Buffer water."
    )
    thioester: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    diversion = parameter(0.1 / T, nonnegative=True)
    half = parameter(0.25 * U)
    turnover = parameter(0.5 / T, nonnegative=True)
    auto = flow(source=thioester, target=conjugate, rate=diversion * thioester)
    edit = cycle(rate=turnover * enzyme * conjugate / (half + conjugate),
                 per_cycle=[move(1, conjugate, recovered), form(1, modifier)], publish_extent=True)


active = cell.stock(cytosol, "active_senp8", U)
blocked = cell.stock(cytosol, "isopeptide_nedd8_ube2m", U)
mature = cell.stock(cytosol, "mature_free_nedd8", U)
route = Ubc12Editing(thioester=loaded, conjugate=blocked, enzyme=active, recovered=free, modifier=mature)
# SENP8 (UniProt Q96LD8, GO:0019784) supplies the cytosol pool read by Ubc12Editing.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "SENP8", active, 0.1 * U / T,
    source='Assume unit SENP8 abundance at steady state.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow UBE2M illustrative lifetime."),
)
# Compare KEAP1 renewal at matched preactivated donor. Include blocked
# in E2 totals and blocked plus mature in NEDD8 totals.
start: dict[Stock, Quantity] = {active: 1 * U, blocked: 0 * U, mature: 0 * U}
start.update(expression_birth.start)
