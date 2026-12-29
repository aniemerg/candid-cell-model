"""Optional germ-cell comparison with an added assembly cohort.

CPX-9021 roster and Complex properties: one common set represents two
copies each of the 13 shared subunits, completed by two PSMA7 or two
PSMA8. No hybrid or postassembly exchange. Assume maturation and 19S
availability for both cohorts. The pre-existing nuclear pool stays intact.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_spop as n, l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class CoreCompletion(Component):
    source = (
        "CPX-9021 inferred human roster. Count paired alpha supplies in "
        "individual subunit equivalents. Assume paired fraction constant "
        "and 1 T completion at 2 U alpha and identical recruitment rates "
        "to isolate competition. Core lifetime exceeds the short pulse."
    )
    common: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    joining = parameter(0.5 / (U * T), nonnegative=True)
    finish = cycle(
        rate=joining * common * alpha,
        per_cycle=[spend(1, common), spend(2, alpha), form(1, assembled)],
        publish_extent=True,
    )


common = cell.stock(nucleus, "shared_26_subunit_sets", U)
standard = cell.stock(nucleus, "assembly_ready_psma7", U)
variant = cell.stock(nucleus, "assembly_ready_psma8", U)
free = cell.stock(nucleus, "available_s20s_19s", U)
occupied = cell.stock(nucleus, "s20s_19s_daxx", U)
constitutive = CoreCompletion(
    common=common, alpha=standard, assembled=n.nuclear_slots,
).named("constitutive_20s")
specialized = CoreCompletion(common=common, alpha=variant, assembled=free).named("spermatoproteasome")
# PMID 35377789 found preferential 19S binding and higher peptide
# activities in vitro. Keep encounter and processing parameters separate
# but initially matched: no measured advantage for whole tagged DAXX.
# Use it only as a shared nuclear tracer, without assigning specificity.
delivery = Delivery(extracted=n.tagged, available=free, occupied=occupied).named("s20s_daxx")
processing = p.Process(bound=occupied, free=free, products=n.products).named("process_s20s_daxx")
parts: tuple[Component, ...] = (
    constitutive, specialized, delivery, processing,
    p.Access(pool=common).named("common_20s_access"),
    p.Access(pool=n.tagged).named("daxx_core_access"),
    p.Access(pool=free).named("s20s_free_access"),
    degradation(free, 0.01 / T, source="Assume slow 100 T idle lifetime, occupied cores protected."),
)
# Supply common sets with either or both alpha pulses. Trace each route via
# finish.extent. Specialized capacity is free plus occupied less any future loss.
start: dict[Stock, Quantity] = {
    common: 0 * U, standard: 0 * U, variant: 0 * U, free: 0 * U, occupied: 0 * U,
}
