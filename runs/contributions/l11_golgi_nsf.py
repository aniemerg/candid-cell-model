"""At fixed COG load compare BET1L return and TGN NSF occupancy.

Count one Golgi cis set (STX5, doubly prenylated YKT6, BET1L, GOSR1),
three SNAP adaptor equivalents and one NSF hexamer in each particle.
The primed intermediate retains the set and all three SNAPs without
the hexamer. Compare its accumulation when TGN demands rise.
Represent disassembled partners by one available set. Its BET1L
component can redistribute via l08_bet1l. Count both background
l11_cog and explicit resets in total disassembly. Seed additional
free adaptor only for the explicit route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cog import nsf, cis, ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiDisassembly(Component):
    source = (
        "R-HSA-8847638 one ATP round per cis bundle, buffered water, "
        "PMID 25814585 in vitro NSF disassembly. Use three SNAPs per "
        "event as curated and select alpha-SNAP only. Keep this local "
        "monomer cohort separate from preassembled TGN four-adaptor "
        "coats. R-HSA-8847637 and doi:10.1152/physrev.00007.2012 "
        "support SNAP loading before NSF. Pool three SNAPs into one "
        "cooperative loading step at 1/T with 3 U free adaptors. "
        "Assume 2 T primed residence and 1 T NSF capture at unit supply. "
        "Share cis above two pools/T. l11_tgn_snap owns NSF supply and "
        "access. Hold SNAP stable for the pulse. Hepatocyte NAPA totals "
        "and 47.139/51.75 h half-lives (PMIDs 35579278, 29449567) "
        "lack Golgi fraction and U or T calibration."
    )
    adaptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(cis, capacity=limit * cis, grant=proportional)
    primed_access = share(primed, capacity=limit * primed, grant=proportional)
    # l11_copi_cis_tether loads the same free alpha-SNAP onto BET1 bundles.
    adaptor_access = share(adaptor, capacity=limit * adaptor, grant=proportional)
    assembly = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=assembly * cis * adaptor / 3,
                  per_cycle=[move(1, cis, primed), spend(3, adaptor)])
    leave = cycle(rate=escape * primed,
                  per_cycle=[move(1, primed, cis), form(3, adaptor)])
    bind = cycle(rate=capture * motor * primed,
                 per_cycle=[move(1, primed, particle), spend(1, motor)], publish_extent=True)
    reset = cycle(rate=turnover * particle * atp,
                  per_cycle=[move(1, particle, ready), form(1, motor), form(3, adaptor),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)


adaptor = cell.stock(cytosol, "golgi_available_napa_monomers", U)
primed = cell.stock(cytosol, "golgi_cis_three_snap", U)
particle = cell.stock(cytosol, "golgi_cis_three_snap_nsf", U)
parts: tuple[Component, ...] = (
    GolgiDisassembly(adaptor=adaptor, motor=nsf, cis=cis, primed=primed, particle=particle, ready=ready,
                     atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {adaptor: 0 * U, primed: 0 * U, particle: 0 * U}
