"""O43813 PMID 33932340. Use the reported human MEK1
dehydroalanine adduct as a defined protein substrate in place of
generic RX. Assume a pre-existing aging-related cohort with one
available damaged site per chain, separate from native MEK1.
Track only cytosolic GSH commitment, without modeling damage
generation or signaling by damaged protein. One GSH per stable
C-linked adduct, no GSSG generated. Compare free GSH for glutathione
peroxidases over a short pulse. Assume dilute 1/T capture at unit
GSH and enzyme, with slow retirement of competent LANCL1."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l06_cth import gsh


class DamageCapping(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    gsh: Stock = reads_amount(U)
    attachment = parameter(1 / (U * U * T), nonnegative=True)
    cap = cycle(rate=attachment * active * damaged * gsh,
                per_cycle=[move(1, damaged, capped), spend(1, gsh)],
                publish_extent=True)


active = cell.stock(cytosol, "active_lancl1", U)
damaged = cell.stock(cytosol, "mek1_dha_sites", U)
capped = cell.stock(cytosol, "mek1_c_glutathionylated_sites", U)
reaction = DamageCapping(
    active=active,
    damaged=damaged,
    capped=capped,
    gsh=gsh,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    damaged: 0 * U,
    capped: 0 * U,
}


# LANCL1 (UniProt O43813, RHEA:16437) supplies the cytosol pool read by DamageCapping.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "LANCL1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
