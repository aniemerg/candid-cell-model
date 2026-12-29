"""At fixed UCN2 compare CRHR2 occupancy and Gs activation with
a UCN1 pulse. Both ligands compete for free surface receptors. Count
surface-bound and internal pairs in receptor and UCN1 totals, and
deposited in ligand totals alone. No transcellular transport inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ucn2 import UrocortinResponse, receptor, beta2, partner, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UcnOneResponse(UrocortinResponse):
    source = (
        "P55089 PMID 17170072 CRHR2-dependent UCN endocytosis and "
        "cAMP response in HEK293 cells. Select CRHR2-expressing "
        "cohort. Use matched UCN2 association, release and Gs "
        "activation rates as a null comparison."
    )


class UcnEntry(Component):
    source = (
        "PMID 17170072. Assume loss of Gs access upon internalization, "
        "1 T entry and 0.4/T surface return like Cubam. Hold ligand "
        "internally after separation, without assigning degradation."
    )
    occupied: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    uptake = parameter(1 / T, nonnegative=True)
    recycling = parameter(0.4 / T, nonnegative=True)
    entry = flow(source=occupied, target=internal, rate=uptake * occupied, publish_total=True)
    return_site = cycle(rate=recycling * internal,
                        per_cycle=[move(1, internal, surface), form(1, deposited)])


ligand, occupied, internal, deposited = (
    cell.stock(cytosol, name, U) for name in (
        "outside_ucn1", "ucn1_crhr2", "internal_ucn1_crhr2", "deposited_ucn1",
    )
)
parts: tuple[Component, ...] = (
    UcnOneResponse(receptor=receptor, ligand=ligand, occupied=occupied, trimer=beta2.trimer,
                   alpha=beta2.active, pair=partner, donor=gtp, released=gdp),
    UcnEntry(occupied=occupied, internal=internal, deposited=deposited, surface=receptor),
    Access(pool=occupied).named("ucn1_crhr2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ligand, occupied, internal, deposited)}
