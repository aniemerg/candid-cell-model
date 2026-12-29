"""OPR-Q01484-P11532. Ankyrin-B is the adaptor that puts dystrophin on
the sarcolemma, so it is where the available pool comes from.

PMID 19109891 (Ayalon et al. 2008, Cell; skeletal muscle, depletion
and binding assays): dystrophin binds ankyrin-B and ankyrin-G;
dystrophin and beta-dystroglycan stay intracellular in
ankyrin-B-depleted muscle, while ankyrin-G is required for retention
at costameres rather than for delivery; a Becker muscular dystrophy
mutation that reduces ankyrin binding impairs sarcolemmal
localization of Dp71. So the step behind the positive edge is
ankyrin-B-dependent delivery to the membrane, not synthesis, and the
entry's peptide-biosynthesis context is not supported.

Coded here: an intracellular dystrophin cohort reaches the available
dystrophin pool of l12_dystrophin only with ankyrin-B, which is
retained and reused. That pool had no source at all and is spent by
the actin anchor there, by the type 221, nidogen and ligand variants
of the complex, and by the synemin and keratin-19 routes; it carried
no allocation policy either, and one is added for all of them in its
owner's file.

What changes downstream of dystrophin: every one of those routes
scales with the delivered pool, so the actin-anchored
dystroglycan-laminin complex, the dystrobrevin and syntrophin
assemblies built on it and the intermediate filament links all rise
and fall with ankyrin-B.

Not coded: ankyrin-G, which the same paper separates as the retention
adaptor at costameres, since this cell has no costamere retention
state to attach it to; the beta-dystroglycan arm, which is delivered
by its own route in l02_sarcolemma; and the dynactin-4 contact and
the sarcolemmal microtubules that go with it. Each is unknown here,
not zero. Assumed: one ankyrin-B per delivery, a 1/(U T) coefficient
and a 20 T adaptor lifetime, none of them measured. Both cohorts are
conditional and absent by default, which leaves the existing
comparisons, where the available pool is supplied by hand, unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dystrophin import linker
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AnkyrinDelivery(Component):
    source = (
        "PMID 19109891 ankyrin-B-dependent sarcolemmal localization of "
        "dystrophin. Assume a 1/(U T) delivery coefficient at unit "
        "adaptor, so unit ankyrin-B gives a 1 T mean wait, and the "
        "adaptor is retained. No rate was measured."
    )
    adaptor: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    delivery = parameter(1 / (U * T), nonnegative=True)
    deliver = flow(source=internal, target=available,
                   rate=delivery * adaptor * internal, publish_total=True)


ank2 = cell.stock(cytosol, "available_ank2", U)
internal = cell.stock(cytosol, "intracellular_dystrophin", U)
parts: tuple[Component, ...] = (
    Access(pool=ank2).named("l02_available_ank2_access"),
    Access(pool=internal).named("l02_intracellular_dystrophin_access"),
    AnkyrinDelivery(adaptor=ank2, internal=internal,
                    available=linker).named("l02_ank2_dystrophin_delivery"),
    synthesis(internal, 0 * U / T, source="Conditional intracellular dystrophin cohort. Assumed."),
    synthesis(ank2, 0 * U / T, source="Conditional ankyrin-B cohort. Assumed."),
    degradation(ank2, 0.05 / T, source="Assume a 20 T adaptor lifetime. Not measured."),
)
# Count dystrophin across the intracellular cohort, the available pool
# and every complex built on it. Vary ankyrin-B at a fixed intracellular
# cohort and compare the anchored complex and the syntrophin assemblies.
start: dict[Stock, Quantity] = {ank2: 0 * U, internal: 0 * U}
