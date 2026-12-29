"""Optional germ-cell comparison with an added assembly cohort.

CPX-9021 roster and Complex properties: one common set represents two
copies each of the 13 shared subunits, completed by two PSMA7 or two
PSMA8. No hybrid or postassembly exchange. Share 19S cap supply
with standard cytosolic cores. The pre-existing nuclear pool stays intact.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_spop as n, l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.nuclear_inventory import cell, nucleus
from runs.expression_inventory import cytosol
from runs.contributions.l09_psmg3 import available, support, pomp, fragments, cap, psmd5, psmd10, paaf1
from runs.protein_turnover import degradation


# R-HSA-9908764. Count one matched pair of outer rings plus
# reserved beta kits. Assume rapid access of assembly inputs to
# the cytosolic chaperones and immediate nuclear delivery on
# capping. The nuclear index of the input kits labels their
# destination. Apply the same assumption to both variants.
class CoreCompletion(Component):
    source = (
        "CPX-9021 inferred human roster. Count paired alpha supplies in "
        "individual subunit equivalents. Assume paired fraction constant "
        "and 1 T completion at 2 U alpha and identical recruitment rates "
        "to isolate competition. Core lifetime exceeds the short pulse."
    )
    common: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    pac12: Stock = reads_amount(U)
    pac34: Stock = reads_amount(U)
    rings: Stock = reads_amount(U)
    # R-HSA-9908775. Extrapolate standard human core behavior
    # (PMIDs 38600324, 39792683) to both optional variants.
    # Count the two reserved beta sets as incorporated here,
    # returning PAC3:PAC4 before final maturation. Assume rapid
    # completion of both rings once POMP is available at each.
    factor: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    # R-HSA-9908777. Keep variants separate during joining.
    # Carry one POMP and PAC1:PAC2 per half. Borrow standard
    # second-order pairing with identical-particle correction.
    joining_halves = parameter(0.5 / (U * T), nonnegative=True)
    inner: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    loading = parameter(4 / (U * U * T), nonnegative=True)  # 1/T at 0.5 U POMP
    assembled: Stock = reads_amount(U)
    # Scale recruitment to 0.5 U free of each PAC pair.
    joining = parameter(2 / (U * U * U * T), nonnegative=True)
    # R-HSA-9908780. Assume PSMA8 substitution preserves the
    # POMP-dependent PAC release sequence resolved for canonical
    # cores (PMID 39792683). Match all three l09_psmg3 stage
    # hazards so the two reserved cohorts differ only in supply.
    activated: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    maturation = parameter(3 / T, nonnegative=True)
    recruit = cycle(
        rate=joining * common * alpha * pac12 * pac34,
        per_cycle=[spend(1, common), spend(2, alpha), spend(2, pac12),
                   spend(2, pac34), form(1, rings)],
    )
    load = cycle(
        rate=loading * rings * factor * factor,
        per_cycle=[spend(1, rings), spend(2, factor), form(2, pac34), form(2, half)],
        publish_extent=True,
    )
    join = cycle(
        rate=joining_halves * half * half,
        per_cycle=[spend(2, half), form(1, inner)],
        publish_extent=True,
    )
    activate = cycle(rate=maturation * inner,
                     per_cycle=[spend(1, inner), form(1, activated)])
    degrade_pomp = cycle(rate=maturation * activated,
                         per_cycle=[spend(1, activated), form(2, fragments), form(1, cleared)])
    finish = cycle(
        rate=maturation * cleared,
        per_cycle=[spend(1, cleared), form(2, pac12), form(1, assembled)],
        publish_extent=True,
    )


class NuclearCapping(Component):
    source = (
        "R-HSA-9908800, PMID 35377789. Assume one 19S cap sufficient "
        "per new core, matched 1/(U T) association for both variants "
        "as in l09_psmg3. Omit any intrinsic PSMA8 advantage. Return "
        "one S5b, p28 and Rpn14 with each engagement."
    )
    core: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    s5b: Stock = reads_amount(U)
    p28: Stock = reads_amount(U)
    rpn14: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=association * cap * core,
                   per_cycle=[spend(1, cap), spend(1, core), form(1, slots),
                              form(1, s5b), form(1, p28), form(1, rpn14)], publish_extent=True)


ordinary_core = cell.stock(cytosol, "uncapped_reserved_psma7_core", U)
alternate_core = cell.stock(cytosol, "uncapped_reserved_psma8_core", U)
common = cell.stock(nucleus, "shared_26_subunit_sets", U)
standard = cell.stock(nucleus, "assembly_ready_psma7", U)
variant = cell.stock(nucleus, "assembly_ready_psma8", U)
free = cell.stock(nucleus, "available_s20s_19s", U)
occupied = cell.stock(nucleus, "s20s_19s_daxx", U)
ordinary = cell.stock(cytosol, "reserved_psma7_outer_ring_pair", U)
alternate = cell.stock(cytosol, "reserved_psma8_outer_ring_pair", U)
standard_half = cell.stock(cytosol, "reserved_psma7_half_core", U)
variant_half = cell.stock(cytosol, "reserved_psma8_half_core", U)
standard_inner = cell.stock(cytosol, "paired_psma7_inner_rings", U)
variant_inner = cell.stock(cytosol, "paired_psma8_inner_rings", U)
active7, cleared7, active8, cleared8 = (
    cell.stock(cytosol, "reserved_core_" + state, U)
    for state in ("active7", "cleared7", "active8", "cleared8")
)
constitutive = CoreCompletion(activated=active7, cleared=cleared7,
    factor=pomp, fragments=fragments, inner=standard_inner, half=standard_half,
    pac12=support, pac34=available, rings=ordinary,
    common=common, alpha=standard, assembled=ordinary_core,
).named("constitutive_20s")
specialized = CoreCompletion(activated=active8, cleared=cleared8,
                             factor=pomp, fragments=fragments, inner=variant_inner, half=variant_half,
                             pac12=support, pac34=available, rings=alternate,
                             common=common, alpha=variant, assembled=alternate_core).named("spermatoproteasome")
# PMID 35377789 found preferential 19S binding and higher peptide
# activities in vitro. Keep encounter and processing parameters separate
# but initially matched: no measured advantage for whole tagged DAXX.
# Use it only as a shared nuclear tracer, without assigning specificity.
delivery = Delivery(extracted=n.tagged, available=free, occupied=occupied).named("s20s_daxx")
processing = p.Process(bound=occupied, free=free, products=n.products).named("process_s20s_daxx")
parts: tuple[Component, ...] = (
    constitutive, specialized, delivery, processing,
    p.Access(pool=cap).named("shared_19s_access"),
    *(NuclearCapping(core=c, slots=s, cap=cap, s5b=psmd5, p28=psmd10, rpn14=paaf1).named(label)
      for c, s, label in ((ordinary_core, n.nuclear_slots, "cap_reserved_psma7"),
                          (alternate_core, free, "cap_reserved_psma8"))),
    p.Access(pool=common).named("common_20s_access"),
    p.Access(pool=n.tagged).named("daxx_core_access"),
    p.Access(pool=free).named("s20s_free_access"),
    degradation(free, 0.01 / T, source="Assume slow 100 T idle lifetime, occupied cores protected."),
)
# Supply common sets with either or both alpha pulses. Trace each route via
# finish.extent. Uncapped plus free plus occupied plus retired equals specialized completion.
start: dict[Stock, Quantity] = {
    ordinary_core: 0 * U, alternate_core: 0 * U,
    active7: 0 * U, cleared7: 0 * U, active8: 0 * U, cleared8: 0 * U,
    standard_half: 0 * U, variant_half: 0 * U,
    ordinary: 0 * U, alternate: 0 * U, standard_inner: 0 * U, variant_inner: 0 * U,
    common: 0 * U, standard: 0 * U, variant: 0 * U, free: 0 * U, occupied: 0 * U,
}
