"""P62068. PMC4668950, mammalian cell and neuronal data support
GluA1 deubiquitination and receptor stabilization by USP46.
Follow an optional tagged endosomal homotetramer through editing
or diversion. The l08_gria1 recycling cohort retains one tetramer
equivalent per recovered input. No direct gating effect assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l08_gria1 import internal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GluA1Recovery(Component):
    source = (
        "One K63 tag set per eligible receptor, no inferred chain "
        "length or free monomer yield. Include partner availability "
        "in active USP46. Borrow 1 T rescue at unit hydrolase from "
        "ADRB2 editing. Assume slow irreversible internal sorting "
        "at the 0.2/T basal return scale of l12_prrt1."
    )
    enzyme: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    diverted: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    diversion = parameter(0.2 / T, nonnegative=True)
    rescue = cycle(rate=activity * enzyme * tagged,
                   per_cycle=[move(1, tagged, internal), form(1, released)], publish_extent=True)
    sort = flow(source=tagged, target=diverted, rate=diversion * tagged)


active, tagged, released, diverted = (
    cell.stock(cytosol, name, U) for name in (
        "endosomal_active_usp46", "tagged_endosomal_gria1", "gria1_tag_sets", "gria1_sorted_for_loss",
    )
)
parts: tuple[Component, ...] = (
    GluA1Recovery(enzyme=active, tagged=tagged, internal=internal, released=released, diverted=diverted),
    Access(pool=tagged).named("tagged_gria1_access"),
    synthesis(active, 0 * U / T, source="Optional neuronal USP46 cohort."),
    degradation(active, 0.05 / T, source="Borrow USP33 20 T endosomal lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, tagged, released, diverted)}
