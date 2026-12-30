"""Q9BRF8 RHEA:20629. PMID 23799035 and PMC8366450 support
AKT1 Ser473 dephosphorylation. Assume the singly marked cytosolic
intermediate is accessible before PDPK1 action. Exclude dual-marked
AKT1 to preserve its Thr308 phosphate. Assume permissive metal and
buffered water. Match the unit mTORC2 priming hazard of 1/T with
2/T total intermediate access. Compare eIF4B marking and ATP
spent on renewed priming at matched PIP3."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move, share, proportional
from runs.contributions.l05_ins_eif4b import inactive, primed
from runs.contributions.l10_nak import phosphate_c


class PrimingReset(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(primed, capacity=ceiling * primed, grant=proportional)
    reset = cycle(rate=activity * active * primed,
                  per_cycle=[move(1, primed, inactive), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_cpped1", U)
reaction = PrimingReset(
    active=active,
    primed=primed,
    inactive=inactive,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}


# CPPED1 (UniProt Q9BRF8, RHEA:20629) supplies the cytosol pool read by PrimingReset.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CPPED1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
