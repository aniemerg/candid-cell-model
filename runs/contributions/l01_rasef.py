"""Compare BICD2 transport at matched dynein and dynactin during
a Rab45 pulse. Count Rab45-marked membrane units before and after
arrival without assigning another Rab's cargo. Each moving unit holds
one dynein and dynactin. GTP stays bound until reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab45Positioning(Component):
    source = (
        "Q8IZ41 isoform 1. PMID 17448446 supports nucleotide-dependent "
        "perinuclear localization in HeLa. PMID 30814157 supports Rab45 "
        "as a dynein adaptor. Assume a preloaded GTP site per tracked "
        "membrane unit, no specific cargo protein or calcium dependence. "
        "Borrow BICD2 assembly and movement scales. One ATP represents "
        "a trip. Assume a 4 T post-arrival GTP lifetime before GDP "
        "retention on Rab45. No nucleotide exchange in this pulse."
    )
    peripheral: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter(0.5 / (U * U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    recruit = cycle(rate=assembly * peripheral * motor * scaffold,
                    per_cycle=[move(1, peripheral, moving), spend(1, motor), spend(1, scaffold)])
    deliver = cycle(rate=transit * moving * atp,
                    per_cycle=[move(1, moving, arrived), form(1, motor), form(1, scaffold),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)
    reset = cycle(rate=hydrolysis * arrived,
                  per_cycle=[move(1, arrived, resting), form(1, pi)], publish_extent=True)


free, moving, arrived, resting = (
    cell.stock(cytosol, name, U) for name in (
        "peripheral_rab45_gtp", "rab45_gtp_dynein_dynactin", "perinuclear_rab45_gtp", "rab45_gdp",
    )
)
parts: tuple[Component, ...] = (
    Rab45Positioning(peripheral=free, motor=dynein, scaffold=dynactin, moving=moving,
                     arrived=arrived, resting=resting, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, moving, arrived, resting)}
