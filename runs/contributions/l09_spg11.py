"""Can occupancy away from autolysosomes slow recovery of fusion slots?

R03 Q96JI7 GO:0005770 (IPI 616993) and GO:0097753 (NAS 616983).
PMID 33464297 reports PI3P/Rag coincidence, enhanced recruitment with
GDP-locked RagC and inhibition by GTP-locked RagA. Restrict the extra
binding sites here to late endosomes separate from spent autolysosomes.
Only this diversion is hypothesized to withhold machinery from reformation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_gator import gdp
from runs.contributions.l08_ragc import permissive
from runs.contributions.l09_reformation import machinery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalOccupancy(Component):
    source = (
        "Use the shared RagA/B GDP and RagC GDP marginals as independent "
        "permissive fractions of their respective 1 U cohorts. This "
        "simplifies the nucleotide-state dependence and assumes rapid "
        "sampling without consuming Rags. Assume one PI3P patch per complex "
        "and 1 T mean residence, comparable to lysosome tubule initiation."
    )
    available: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ab: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=association * available * patch * ab * c,
        per_cycle=[spend(1, available), spend(1, patch), form(1, held)],
        publish_extent=True,
    )
    unbind = cycle(
        rate=dissociation * held,
        per_cycle=[spend(1, held), form(1, available), form(1, patch)],
    )


# Separate from PI3P at the early phagophore. Only unoccupied machinery
# undergoes the basal turnover already owned by l09_reformation.
patch = cell.stock(cytosol, "late_endosomal_pi3p_patches", U)
held = cell.stock(cytosol, "endosome_bound_ap5_spg11_spg15", U)
binding = EndosomalOccupancy(available=machinery, patch=patch, held=held, ab=gdp, c=permissive)
parts: tuple[Component, ...] = (
    binding, Access(pool=machinery).named("spg11_access"),
    # MTMR6:MTMR9, INPP4B, MTMR8:MTMR9, the MTMR2:SBF2 tetramer, free MTMR2
    # and the MTMR2:MTMR12 heterodimer of l11b_mtmr2_mtmr12 all clear this
    # patch pool. It carried no allocation policy for those simultaneous
    # draws; the owner holds the one ceiling for it.
    Access(pool=patch).named("late_endosomal_pi3p_patch_access"),
)
# Compare an added patch cohort at equal spent lysosomes using reform.return_slots.total.
start: dict[Stock, Quantity] = {patch: 0 * U, held: 0 * U}
