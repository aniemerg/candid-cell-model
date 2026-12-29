"""Optional growing motile cilium. Replace preloaded undocked sets with
cytosolic RS1, RS2 and RS3. Compare delivery at fixed spokes and
different ARMC2. Count each spoke in its train, delivered pool,
matched intermediates, completed sets and installed repeats. Each train
holds one adapter until release and one motor and launch equivalent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_kif3 import motor
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cplane import slots
from runs.contributions.l12_ccdc39 import incoming
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SpokeTrain(Component):
    source = (
        "R-HSA-9995385, R-HSA-9995388, R-HSA-9995391. Assume common "
        "adapter access for all three human cargoes. RS3 specificity "
        "is uncertain. PMID 34982025, Chlamydomonas ARMC2 and RSP3 "
        "cotransport and mostly diffusive adapter return. Assume conserved "
        "loading and 2 T effective return (twice outbound duration). "
        "Borrow l01_dnah7 launch, ATP budget and travel at unit inputs. "
        "One effective adapter per cargo, protected on train and return."
    )
    cargo: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    kinesin: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    train: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    launch = cycle(rate=capture * cargo * adapter * kinesin * slot,
                   per_cycle=[move(1, cargo, train), spend(1, adapter), spend(1, kinesin), spend(1, slot)])
    unload = cycle(rate=transit * train * atp,
                   per_cycle=[move(1, train, delivered), form(1, returning), form(1, kinesin),
                              form(1, slot), move(1, atp, adp), form(1, pi)], publish_extent=True)


class AdapterReturn(Component):
    source = "PMID 34982025. Assume 2 T diffusive return and equal access up to 2/T."
    adapter: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    diffusion = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(adapter, capacity=ceiling * adapter, grant=proportional)
    recycle = flow(source=returning, target=adapter, rate=diffusion * returning)


class SpokeMatch(Component):
    source = (
        "Match RS2 with RS3 then RS1 for l12_ccdc39 accounting. "
        "No physical trimer implied. Assume 1 T matching at unit inputs "
        "as for spoke insertion. Buffer final maturation factors."
    )
    one: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    match = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=match * one * pair,
                 per_cycle=[move(1, one, complete), spend(1, pair)], publish_extent=True)


adapter = cell.stock(cytosol, "free_armc2", U)
cargo = cell.stock(cytosol, "assembled_radial_spoke_1", U)
train = cell.stock(cilium, "armc2_rs1_train", U)
returning = cell.stock(cilium, "returning_armc2", U)
one = cell.stock(cilium, "delivered_rs1", U)
pair = cell.stock(cilium, "delivered_rs2_rs3_pairs", U)
second = cell.stock(cytosol, "assembled_radial_spoke_2", U)
train2 = cell.stock(cilium, "armc2_rs2_train", U)
two = cell.stock(cilium, "delivered_rs2", U)
three = cell.stock(cilium, "delivered_rs3", U)
third = cell.stock(cytosol, "assembled_radial_spoke_3", U)
train3 = cell.stock(cilium, "armc2_rs3_train", U)


def shipment(source, vehicle, product, name):
    return SpokeTrain(cargo=source, adapter=adapter, kinesin=motor, slot=slots, train=vehicle,
                      returning=returning, delivered=product, atp=atp_c, adp=adp_c,
                      pi=phosphate_c).named(name)


parts: tuple[Component, ...] = (
    AdapterReturn(adapter=adapter, returning=returning),
    shipment(cargo, train, one, "rs1_delivery"),
    shipment(second, train2, two, "rs2_delivery"),
    shipment(third, train3, three, "rs3_delivery"),
    SpokeMatch(one=two, pair=three, complete=pair).named("match_rs2_rs3"),
    SpokeMatch(one=one, pair=pair, complete=incoming).named("complete_spoke_set"),
    synthesis(adapter, 0 * U / T, source="Optional motile cilium assembly pulse."),
    degradation(adapter, 0.05 / T, source="Assume free lifetime tenfold return time."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (adapter, cargo, train, returning, one, pair, second, train2, two,
                       third, train3, three)
}
