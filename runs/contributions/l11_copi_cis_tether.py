"""Cis-Golgi matrix and COG tether arriving COPI-positive ERGIC carriers.

With a GM130:GRASP65 pulse compare proCTSZ arrival in the Golgi, free COG
sites left for retrograde vesicles and matrix left for COPII carriers and
AKAP450. Each tethered carrier holds one matrix pair and one COG site and
returns both on escape or fusion. Tethered fusion turns one complete BET1
set into a cis bundle that needs three alpha-SNAP, one NSF hexamer and
one ATP round before BET1, STX5:GOSR2 and SEC22B are free again. A
tethered carrier can instead pair with a ready YKT6 set, which the COG
retrograde vesicles also need, leaving an intra-Golgi cis set. Compare
BET1 set recovery and intra-Golgi or TGN disassembly as free alpha-SNAP
or NSF varies. The untethered l12_ergic_motor fusion stays available
with its lumped SNARE reuse, so without matrix nothing changes.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lman1 import golgi
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_bet1 import complete, free as bet1, partners, sec22b
from runs.contributions.l11_cog import cis, cog, nsf, ready
from runs.contributions.l11_golgi_nsf import adaptor
from runs.contributions.l11_proctsc_tether import matrix
from runs.contributions.l12_ergic_motor import arrived
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CisCarrierTether(Component):
    source = (
        "R-HSA-6809006. PMID 9150144 p115 binds GM130, PMID 11306556 "
        "Rab1B binds GM130, PMID 10679020 blocking the GM130 N terminus "
        "in interphase cells releases p115 from Golgi membranes, which "
        "motivates keeping an untethered route. Giantin on the carrier "
        "binds p115. Count the acceptor side: one GM130:GRASP65 pair from "
        "l11_proctsc_tether and one COG site from l11_cog per carrier, "
        "effective capacities, not octamer or golgin copy numbers. "
        "Carrier giantin, p115 and Rab1 assumed permissive and not "
        "counted. The Golgi giantin sites of l11_acbd3 are not drawn. "
        "Borrow the COPII p115 docking 1/(U² T) and the matrix 0.5/T "
        "escape. Assume tethered carriers pair with BET1 sets three "
        "times faster than the l12_ergic_motor 1.6/(U T), after "
        "Shorter et al. 2002 J Cell Biol 157:45 on p115-assisted "
        "SNARE assembly, fold not measured here. Each tethered fusion "
        "uses one complete set and leaves one cis bundle. ARCN1 and the "
        "other coat, motor "
        "and ankyrin roles of the event stay with l11_copi and "
        "l12_ergic_motor, which release them before arrival. "
        "PMID 35579278 and PMID 29449567 ARCN1 values are whole-cell "
        "and set nothing here. R-HSA-6809011, event references "
        "PMID 12388752 and PMID 14742712: cis-Golgi t-SNAREs bind YKT6 "
        "on the tethered vesicle. Zhang and Hong 2001 J Biol Chem "
        "276:27480 describe YKT6 with syntaxin 5, GS28 and BET1 late in "
        "ER to Golgi transport. That BET1 set is not separate here. "
        "Pool it with the doubly prenylated YKT6, STX5, GOSR1, BET1L "
        "ready sets of l11_ykt6 and l11_cog as one alternative to the "
        "SEC22B set, borrowing the COG fusion 2/(U T). One ready set "
        "becomes one intra-Golgi cis set per fusion and is reset by the "
        "existing NSF routes. COG1 and the other lobe subunits stay "
        "inside the effective COG site."
    )
    carrier: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    destination: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    alternate: Stock = reads_amount(U)
    used: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    alternate_fusion = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    fusion = parameter(4.8 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * carrier * matrix * sites,
                 per_cycle=[move(1, carrier, tethered), spend(1, matrix), spend(1, sites)],
                 publish_extent=True)
    unbind = cycle(rate=escape * tethered,
                   per_cycle=[move(1, tethered, carrier), form(1, matrix), form(1, sites)])
    fuse = cycle(rate=fusion * tethered * snare,
                 per_cycle=[move(1, tethered, destination), form(1, matrix), form(1, sites),
                            move(1, snare, spent)],
                 publish_extent=True)
    fuse_ykt6 = cycle(rate=alternate_fusion * tethered * alternate,
                      per_cycle=[move(1, tethered, destination), form(1, matrix), form(1, sites),
                                 move(1, alternate, used)],
                      publish_extent=True)


class CisBundleDisassembly(Component):
    source = (
        "R-HSA-6809014 cis-Golgi STX5, GOSR2, BET1, SEC22B bundle with "
        "NSF and SNAPs, and R-HSA-6809015 its ATP-driven dissociation, "
        "the reset below, which empties the 20S-like particle pool and "
        "frees NSF, alpha-SNAP and the three SNARE pools for reuse. "
        "PMID 8221884 SNAP and NSF bind assembled SNAREs "
        "and ATP hydrolysis takes them apart. Reuse the l11_golgi_nsf "
        "law and values: three alpha-SNAP in one cooperative 1/T "
        "loading step at 3 U free adaptor, 2 T primed residence, 1 T "
        "NSF capture at unit supply, one pooled ATP round per bundle "
        "after PMID 25814585. Draw the same Golgi alpha-SNAP monomers "
        "and NSF hexamers as the intra-Golgi and TGN routes. NAPB and "
        "NAPG alternatives and BET1L, which belongs to the intra-Golgi "
        "set there, are not separate here. Released SEC22B returns to "
        "the available pool, lumping its retrieval. Hepatocyte copies "
        "and half-lives of BET1, GOSR2, NAPA and NAPG (PMID 35579278, "
        "PMID 29449567) lack Golgi fraction and U or T mapping. Supply "
        "and loss of every protein keep their existing owners."
    )
    adaptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    bet1: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    vesicular: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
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
                  per_cycle=[spend(1, particle), form(1, bet1), form(1, partners), form(1, vesicular),
                             form(1, motor), form(3, adaptor), move(1, atp, adp), form(1, pi)],
                  publish_extent=True)


tethered, bundle, primed, particle = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cis_tethered_proctsz_gm130_grasp65_cog", "cis_golgi_bet1_cis_bundle",
    "cis_golgi_bet1_bundle_three_snap", "cis_golgi_bet1_bundle_three_snap_nsf",
))
parts: tuple[Component, ...] = (
    CisCarrierTether(carrier=arrived, matrix=matrix, sites=cog, tethered=tethered, snare=complete,
                     destination=golgi, spent=bundle, alternate=ready,
                     used=cis).named("l11b_copi_cis_tether"),
    CisBundleDisassembly(adaptor=adaptor, motor=nsf, cis=bundle, primed=primed, particle=particle,
                         bet1=bet1, partners=partners, vesicular=sec22b, atp=atp_c, adp=adp_c,
                         pi=phosphate_c).named("l11b_cis_bet1_bundle_disassembly"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
