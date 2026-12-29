"""UPB-P51151-Q9NXR1. NDE1 loads Rab9A late endosomes onto dynein.

PMID 34793709 (Zhang et al. 2022, Structure 30:386; crystal structure,
binding assays and cultured cells). GTP-bound Rab9A uses Nde1 as an
effector. Rab9A mutants that cannot bind Nde1 also lose dynein, Lis1
and dynactin, so Nde1 tethers Rab9 late endosomes to the motor for
retrograde transport to the trans-Golgi network.

l11_rhobtb3 starts with MPR carriers already beside the TGN. Add the
step before it. A peripheral carrier with the same preloaded Rab9A-GTP
and TIP47 binds available NDE1 and is carried along microtubules to
become the existing mobile carrier. RHOBTB3 docking and GCC185
tethering in l11_rhobtb3 and MPR reuse in l11_mpr_reuse then see
carriers at a rate set by NDE1, free dynein and ATP.

Peripheral carriers and NDE1 are supplied inputs, absent by default.
Compare MPR arrival at the TGN as NDE1 varies at matched peripheral
carriers and dynein. The Rab9A nucleotide cycle stays with l09_rab9a,
after TIP47 release. No hydrolysis is added on peripheral carriers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_dynactin import dynein
from runs.contributions.l11_rhobtb3 import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomeLoading(Component):
    source = (
        "PMID 34793709, qualitative. No affinity or rate was taken "
        "from it. Assumed on the illustrative U, T scale: one NDE1 per "
        "carrier, 1 T unit encounter and 2 T residence. Borrow the "
        "l11_dynactin delivery of one cargo U per T at unit inputs "
        "with one ATP equivalent per trip, which absorbs many motor "
        "steps. Free dynein is read with a 1 U half effect and is not "
        "held. That read absorbs LIS1 and dynactin engagement and motor "
        "release on arrival. Tracks are assumed available. NDE1 "
        "returns on arrival. NDEL1 is a separate cohort in l01_ndel1."
    )
    carrier: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(loaded, capacity=limit * loaded, grant=proportional)
    half = parameter(1 * U, within=(0.001, 1000))
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * carrier * effector,
                 per_cycle=[move(1, carrier, loaded), spend(1, effector)])
    leave = cycle(rate=off * loaded,
                  per_cycle=[move(1, loaded, carrier), form(1, effector)])
    carry = cycle(rate=transit * loaded * atp * motor / (half + motor),
                  per_cycle=[move(1, loaded, arrived), form(1, effector), move(1, atp, adp)],
                  publish_extent=True)


peripheral, effector, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "peripheral_rab9a_gtp_mpr", "available_nde1", "nde1_rab9a_gtp_mpr",
))
parts: tuple[Component, ...] = (
    EndosomeLoading(carrier=peripheral, effector=effector, loaded=loaded, arrived=mobile,
                    motor=dynein, atp=atp_c, adp=adp_c).named("l12_rab9a_nde1_loading"),
)
# Peripheral and loaded join the closed MPR carrier and Rab9A totals of
# l11_rhobtb3, each with one TIP47. Loaded also holds one NDE1. Measured
# hepatocyte RAB9A (PMID 35579278: 2.69e5 copies per cell) is a whole-cell
# total over all nucleotide states and sets no carrier amount here.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
