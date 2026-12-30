"""P24666 RHEA:10684. PMID 9299573 supports active-site-mediated
association of low molecular weight PTP with the receptor beta chain
in a murine fibroblast model. Use the human isoform 1 activity as a
conditional accessible fraction. Assume a single exposed INSR mark,
buffered water, rapid membrane encounters and the LAR reference
hazard 1/T at unit phosphatase. Retain ligand and release one Pi.
Use the LAR allocation for competition with receptor uptake and
follow active receptor available for GLUT12 recruitment."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l02_ptprf import active as receptor, bound, phosphate_c


class SolubleInsrReset(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=activity * active * receptor,
                   per_cycle=[move(1, receptor, bound), form(1, pi)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_acp1_isoform1", U)
reaction = SolubleInsrReset(
    active=active,
    receptor=receptor,
    bound=bound,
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


# ACP1 (UniProt P24666, RHEA:10684) supplies the cytosol pool read by SolubleInsrReset.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ACP1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
