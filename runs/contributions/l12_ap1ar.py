"""AP1AR Q63HQ0. PMID 19706427 reports AP-1 and KIF5 binding and
peripheral redistribution of Tf/Rab4-positive vesicles in cultured
cells. Track one TFRC-apo unit per vesicle equivalent. Rab4 marks the
cohort, without implying direct binding to Gadkin or GTP hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_rab15 import waiting
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_clvs1 import adaptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab4a import rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GadkinTraffic(Component):
    source = (
        "Assume AP1A and mobile kinesin-1 represent the compatible pools. "
        "One of each partner per load, unit encounters at 1 U over 1 T. "
        "One ATP represents one productive step with half access at 1 U "
        "polymer. Assume 4 T peripheral residence before rejoining the ERC. "
        "Surface delivery remains with the existing recycling routes."
    )
    linker: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    marker: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    pack = parameter(1 / (U * U * U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    return_rate = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=capture * linker * coat,
                 per_cycle=[move(1, linker, pair), spend(1, coat)])
    separate = cycle(rate=release * pair,
                     per_cycle=[move(1, pair, linker), form(1, coat)])
    attach = cycle(rate=pack * pair * motor * marker * cargo,
                   per_cycle=[move(1, cargo, loaded), spend(1, pair), spend(1, motor), spend(1, marker)])
    detach = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, cargo), form(1, pair), form(1, motor), form(1, marker)])
    outward = cycle(rate=travel * loaded * atp * track / (1 * U + track),
                    per_cycle=[move(1, loaded, distal), form(1, pair), form(1, motor), form(1, marker),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)
    mix = flow(source=distal, target=cargo, rate=return_rate * distal)


free, paired, loaded, distal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "gadkin", "gadkin_ap1a", "gadkin_ap1a_kif5_rab4a_tfrc_apo", "peripheral_gadkin_route_tfrc_apo",
))
parts: tuple[Component, ...] = (
    GadkinTraffic(linker=free, coat=adaptor, pair=paired, motor=mobile, marker=rab,
                  cargo=waiting, loaded=loaded, distal=distal, track=polymer,
                  atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=paired).named("gadkin_pair_access"),
    Access(pool=loaded).named("gadkin_load_access"),
)
# At fixed ERC input compare Rab12 sorting across Gadkin pulses.
# Both loaded and distal retain one receptor and one apo-transferrin.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
