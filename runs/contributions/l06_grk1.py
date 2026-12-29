"""Optional GRK1 rod pulse. Count one chromophore per marked pigment
and one ATP per transfer. Compare transducin activation and residual
unmodified quench. Retain phosphates through this short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions import l03_rho as rod
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RodKinase(Component):
    source = (
        "Q15835 RHEA:56552 PMID 15946941 GRK1 assay Km 3.5 uM "
        "rhodopsin and 10.6 uM ATP. Assume 10 uM/U locally for each "
        "and rapid ATP equilibration. Separable saturation with one "
        "denominator for competing pigments. Assume turnover 4/T to "
        "compete with native decay. PMC2638115 graded arrestin binding. "
        "Assume tight capture after three transfers at unit encounter "
        "and halved transducin activation per phosphate."
    )
    kinase: Stock = reads_amount(U)
    light: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    arrestin: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    turnover = parameter(4 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    _hazard = turnover * kinase * atp / (1.06 * U + atp) / (0.35 * U + light + one + two)
    first = cycle(rate=_hazard * light, per_cycle=[move(1, light, one), move(1, atp, adp)], publish_extent=True)
    second = cycle(rate=_hazard * one, per_cycle=[move(1, one, two), move(1, atp, adp)], publish_extent=True)
    third = cycle(rate=_hazard * two, per_cycle=[move(1, two, three), move(1, atp, adp)], publish_extent=True)
    _effective = 0.5 * one + 0.25 * two + 0.125 * three
    exchange = cycle(rate=rod.pulse.activation * _effective * trimer * gtp,
                     per_cycle=[move(1, trimer, active), move(1, gtp, gdp)], publish_extent=True)
    quench = cycle(rate=binding * three * arrestin,
                   per_cycle=[move(1, three, held), spend(1, arrestin)], publish_extent=True)


class PigmentDecay(Component):
    source = "Retain phosphate count after intrinsic decay at the basal 1/T."
    marked: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    decay = flow(source=marked, target=inactive, rate=rod.pulse.decay * marked)


kinase, arrestin, held, one, two, three = (
    cell.stock(rod.cilium, name, U) for name in (
        "active_grk1", "rod_arrestin", "arrestin_rod_p3", "rod_meta_p1", "rod_meta_p2", "rod_meta_p3",
    )
)
retired = tuple(cell.stock(rod.cilium, f"rod_inactive_p{i}", U) for i in (1, 2, 3))
parts: tuple[Component, ...] = (
    RodKinase(kinase=kinase, light=rod.excited, one=one, two=two, three=three, atp=atp_c, adp=adp_c,
              arrestin=arrestin, held=held, trimer=rod.trimer, active=rod.active, gtp=rod.gtp, gdp=rod.gdp),
    Access(pool=rod.trimer).named("rod_transducin_access"),
    Access(pool=rod.excited).named("rod_meta_access"),
    # Free arrestin is also drawn by self-association in l05_sag. One policy, owned here.
    Access(pool=arrestin).named("rod_arrestin_access"),
    *(rule for i, s in enumerate((one, two, three)) for rule in (
        Access(pool=s).named(f"rod_p{i+1}_access"),
        PigmentDecay(marked=s, inactive=retired[i]).named(f"rod_p{i+1}_decay"),
    )),
    synthesis(kinase, 0 * U / T, source="Optional membrane-active GRK1 input."),
    degradation(kinase, 0.05 / T, source="Assume 20 T active residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (kinase, arrestin, held, one, two, three, *retired)}
