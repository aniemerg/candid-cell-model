"""Q8TEY7. PMC2699358, human cell-line beta2AR trafficking.
Select the USP33-dependent fraction of internalized tagged receptors.
Deubiquitination precedes entry to the existing recycling pool.
No assumption about the contribution of USP20 in other cells.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l09_dio2 import dub
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_adrb2 import internal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AdrenergicRescue(Component):
    source = (
        "Assume rapid exchange of the optional cytoplasmic-face "
        "USP33 cohort with 2 T mean stay at either compartment. "
        "Borrow unit encounter from DIO2. Assume ESCRT commitment "
        "on the same 1 T scale as cleavage at unit enzyme. Retain "
        "the tag on diverted receptors. Count a detached tag set "
        "without assuming a particular number of free Ub monomers."
    )
    er: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    diverted: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    exchange = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    sorting = parameter(1 / T, nonnegative=True)
    recruit = flow(source=er, target=enzyme, rate=exchange * er)
    return_er = flow(source=enzyme, target=er, rate=exchange * enzyme)
    commit = flow(source=tagged, target=diverted, rate=sorting * tagged)
    rescue = cycle(rate=cleavage * enzyme * tagged,
                   per_cycle=[move(1, tagged, ready), form(1, released)], publish_extent=True)


enzyme, tagged, diverted, released = (
    cell.stock(cytosol, name, U) for name in (
        "endosomal_usp33", "tagged_endosomal_adrb2", "adrb2_committed_to_mvb", "adrb2_tag_sets",
    )
)
parts: tuple[Component, ...] = (
    AdrenergicRescue(er=dub, enzyme=enzyme, tagged=tagged, diverted=diverted,
                     released=released, ready=internal),
    Access(pool=dub).named("usp33_er_access"),
    Access(pool=enzyme).named("usp33_endosome_access"),
    Access(pool=tagged).named("tagged_adrb2_access"),
    degradation(enzyme, 0.05 / T, source="Same lifetime as ER USP33. Supply stays in l09_dio2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, tagged, diverted, released)}
