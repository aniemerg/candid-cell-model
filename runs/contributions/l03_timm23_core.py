"""O14925 PMID 10339406, doi:10.1515/hsz-2020-0101,
R-HSA-1299480 and R-HSA-1299487. Count one preinserted
TIMM23 with TIMM17B and TIMM50 per new functional core.
Represent two alternative partner sets, one with TIMM21 and
ROMO1 and one with TIMM44, PAM16 and DNAJC19. Free HSPA9 is
already charged during matrix import. Select TIMM17B only.
Do not infer a measured oligomer stoichiometry or an absolute
TM conduction role for any individual chain.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_p5cs import slots
from runs.contributions.l03_timm23_sort import free as sorting
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class CoreAssembly(Component):
    source = (
        "Assume one assembly per T at unit mature chains. "
        "Allocate only the added cohort, retaining the "
        "preassembled slots over a short import pulse."
    )
    channel: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=k * channel * partner * receptor,
                     per_cycle=[move(1, channel, core), spend(1, partner), spend(1, receptor)],
                     publish_extent=True)


class Allocation(Component):
    source = (
        "Assume matched recruitment rates at equal partner "
        "abundance, on the unit SORT capture timescale. "
        "No accessory exchange during this interval."
    )
    core: Stock = reads_amount(U)
    set_available: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    allocate = cycle(rate=k * core * set_available,
                     per_cycle=[spend(1, core), spend(1, set_available), form(1, competent)],
                     publish_extent=True)


timm23, timm17b, timm50, core, lateral, pam = (
    cell.stock(matrix, name, U) for name in (
        "inserted_timm23", "inserted_timm17b", "inserted_timm50", "unallocated_tim23_core",
        "timm21_romo1_sort_set", "timm44_pam16_dnajc19_set",
    )
)
parts: tuple[Component, ...] = (
    CoreAssembly(channel=timm23, partner=timm17b, receptor=timm50, core=core),
    Access(pool=core).named("tim23_core_access"),
    Allocation(core=core, set_available=lateral, competent=sorting).named("tim23_sort_allocation"),
    Allocation(core=core, set_available=pam, competent=slots).named("tim23_pam_allocation"),
)
# At fixed TIMM23 limit TIMM21:ROMO1. Compare COX4I1 sorting
# with ATP5F1B import. Count one core per newly allocated slot
# even while cargo-bound. PMID 35579278 row 2145 total protein
# cannot identify the preinserted unassembled fraction.
start: dict[Stock, Quantity] = {s: 0 * U for s in (timm23, timm17b, timm50, core, lateral, pam)}
