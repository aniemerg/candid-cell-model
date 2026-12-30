"""Optional MYO1C maturation through the cytosolic HSP90 dimer.

PMC5716280 reports UNC45A proximity and reduced MYO1C abundance upon
UNC45A loss in U2OS. Folding evidence is strongest for nonmuscle
myosin II. Model a candidate assisted branch for MYO1C using Q9H3U1
co-chaperone function. Supply matched nascent MYO1C plus its reserved
light-chain complement as one set, identical in composition to the
l11_myo1c output. Compare RALA-dependent delivery and FKBP8 capture
as UNC45A varies. Each occupied complex holds one set, one UNC45A
and two HSP90AA1 monomers. Existing free motor loss still applies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_myo1c import motor
from runs.contributions.l12_fkbp8 import empty
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MotorFolding(Component):
    source = (
        "Lump capture on one empty dimer. Borrow 1 T unit encounter and "
        "one effective ATP hydrolysis per completion from l12_hsp90. "
        "Assume direct reopening, competing abort at half the unit ATP "
        "rate, and 2/T access limits. No inference of obligatory HSP90."
    )
    client: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(helper, capacity=limit * helper, grant=proportional)
    exit_access = share(bound, capacity=limit * bound, grant=proportional)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=bind * client * helper * dimer,
                 per_cycle=[move(1, client, bound), spend(1, helper), spend(1, dimer)])
    abort = cycle(rate=release * bound,
                  per_cycle=[move(1, bound, client), form(1, helper), form(1, dimer)])
    fold = cycle(rate=activity * bound * atp,
                 per_cycle=[move(1, bound, mature), form(1, helper), form(1, dimer),
                            move(1, atp, adp), form(1, pi)], publish_extent=True)


helper, client, bound = (cell.stock(cytosol, name, U) for name in
                         ("unc45a", "nascent_myo1c_calm_set", "unc45a_hsp90_myo1c_set"))
parts: tuple[Component, ...] = (
    MotorFolding(client=client, helper=helper, dimer=empty, bound=bound, mature=motor,
                 atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(helper, 0 * U / T, source="Optional finite co-chaperone pulse."),
    degradation(helper, 0.1 / T, source="Borrow motor 10 T lifetime, no hepatocyte hour mapping."),
)
start: dict[Stock, Quantity] = {helper: 0 * U, client: 0 * U, bound: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_unc45a = measured_lifetime("UNC45A", helper)
parts = life_unc45a.renew(parts)
start.update(life_unc45a.start)
