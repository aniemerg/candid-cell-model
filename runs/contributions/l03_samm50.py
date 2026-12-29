"""R-HSA-1268025 (PMIDs 15644312 and 17510655). Represent
SAMM50 and metaxin assistance by one effective insertion capacity,
without assuming a fixed metaxin stoichiometry. Use cytosol for
outer membrane sites and tethered intermediates as in pink1_tom.
The input has reached the IMS side, still requiring insertion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pink1_tom import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BarrelInsertion(Component):
    source = (
        "Assume 1 T for capture at unit SAM, insertion and assembly "
        "at unit partner sets, matching TOM transit. A set contains "
        "one each of TOMM5, TOMM6 and TOMM7. Ignore oligomer pairing."
    )
    sam: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    barrel: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    # Q15388 PMID 40080546. Human PINK1 complexes show TOM20
    # contacts. Count one membrane receptor per newly available
    # PINK1 site. Treat all shared entry sites as receptor-equipped
    # for this pulse, leaving dynamic exchange unresolved.
    # Q9NS69, human dimer doi:10.1038/s41421-020-00198-2.
    # Count one TOMM22 per TOMM40. Assume the core forms
    # before TOMM20 docking and remains stable in this pulse.
    anchor: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    pores: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * sam * client,
                    per_cycle=[spend(1, sam), move(1, client, bound)])
    insert = cycle(rate=insertion * bound,
                   per_cycle=[form(1, sam), move(1, bound, barrel)], publish_extent=True)
    completion = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=completion * barrel * partners * anchor,
                     per_cycle=[move(1, barrel, core), spend(1, partners), spend(1, anchor)],
                     publish_extent=True)
    finish = cycle(rate=binding * core * receptor,
                   per_cycle=[move(1, core, pores), spend(1, receptor)], publish_extent=True)


active, incoming, bound, inserted, rest = (
    cell.stock(cytosol, name, U) for name in (
        "available_samm50_metaxin_sites", "ims_presented_tomm40", "sam_bound_tomm40",
        "inserted_tomm40", "tom_sets_lacking_tomm40",
    )
)
# Mathieson PMID 29449567 Data 2 row 2840. Borrow MTX1 mean
# nondividing hepatocyte half-life for available sites at 10 min/T.
loss = 0.693147 / (121.225 * 6 * T)
tomm20 = cell.stock(cytosol, "membrane_tomm20_unpaired", U)
anchor = cell.stock(cytosol, "membrane_tomm22_unpaired", U)
core = cell.stock(cytosol, "tom_core_awaiting_tomm20", U)
# PMID 29449567 Data 2 row 4993. Average human nondividing
# hepatocyte total half-lives in h as free TOMM22 proxy, 10 min/T.
anchor_loss = 0.693147 / (((119.408 + 110.591) / 2) * 6 * T)
parts: tuple[Component, ...] = (
    Access(pool=anchor).named("tomm22_access"),
    degradation(anchor, anchor_loss, source="Unpaired receptor loss during this closed supply pulse."),
    BarrelInsertion(anchor=anchor, core=core, sam=active, client=incoming, bound=bound, barrel=inserted, partners=rest, receptor=tomm20, pores=free),
    Access(pool=active).named("samm50_access"),
    synthesis(active, loss * (1 * U), source="Balance one assumed U of free sites."),
    degradation(active, loss, source="MTX1 proxy. Bound sites protected."),
)
# Only completed barrels add to the PINK1 free + occupied site sum.
start: dict[Stock, Quantity] = {active: 1 * U, incoming: 0 * U, bound: 0 * U, inserted: 0 * U, rest: 0 * U}
# Hold inserted barrel and partner inputs fixed, vary TOMM20 and
# compare captured PINK1 with TOMM40 precursor passage. Sum free
# receptor and completion extent for the new receptor cohort.
# The standing pool already carries TOMM20. Total hepatocyte copies
# (Niu PMID 35579278) cannot specify unpaired receptor.
start[tomm20] = 1 * U
# Limit anchor at fixed TOMM20. Count anchor in free, lost,
# core and completed sites including those stalled with PINK1.
start.update({anchor: 1 * U, core: 0 * U})
