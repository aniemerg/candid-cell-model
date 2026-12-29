"""Optional growing motile cilium. Replace preloaded undocked sets with
cytosolic RS1 and complementary ciliary RS2/3 pairs. Compare delivery
at fixed spokes and different ARMC2. Count one RS1 in each train,
delivered RS1, completed set and installed repeat. Each occupied train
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
        "R-HSA-9995385. PMID 34982025, Chlamydomonas ARMC2 and RSP3 "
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
    diffusion = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(adapter, capacity=ceiling * adapter, grant=proportional)
    launch = cycle(rate=capture * cargo * adapter * kinesin * slot,
                   per_cycle=[move(1, cargo, train), spend(1, adapter), spend(1, kinesin), spend(1, slot)])
    unload = cycle(rate=transit * train * atp,
                   per_cycle=[move(1, train, delivered), form(1, returning), form(1, kinesin),
                              form(1, slot), move(1, atp, adp), form(1, pi)], publish_extent=True)
    recycle = flow(source=returning, target=adapter, rate=diffusion * returning)


class SpokeSet(Component):
    source = (
        "Match one RS1 to one RS2/3 complement for l12_ccdc39 accounting. "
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
parts: tuple[Component, ...] = (
    SpokeTrain(cargo=cargo, adapter=adapter, kinesin=motor, slot=slots, train=train,
               returning=returning, delivered=one, atp=atp_c, adp=adp_c, pi=phosphate_c),
    SpokeSet(one=one, pair=pair, complete=incoming),
    synthesis(adapter, 0 * U / T, source="Optional motile cilium assembly pulse."),
    degradation(adapter, 0.05 / T, source="Assume free lifetime tenfold return time."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adapter, cargo, train, returning, one, pair)}
