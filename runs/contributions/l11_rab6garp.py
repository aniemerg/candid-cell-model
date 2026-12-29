"""Reversible GARP capture on a Rab6-positive TGN patch.

Compare VPS26B cargo delivery and BICD2 loading while varying membrane
GARP. Both new states retain one GARP and one pre-budding Rab6A-GTP
patch. Held also counts one VPS26B carrier. Fusion returns both partners
and leaves the usual cis set for NSF.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ap5 import ready, cis
from runs.contributions.l11_arl5b import membrane
from runs.contributions.l11_ric1 import mobile
from runs.contributions.l11_vps26b import mobile as carrier, arrived
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab6Tether(Component):
    source = (
        "R-HSA-6811431. Model the GARP arm independently of COG. "
        "PMID 19620288 supports consecutive mammalian GARP tethering "
        "and SNARE assembly. Assume access to VPS26B carriers and one "
        "GARP unit per Rab6A patch. Use 1 T unit binding and 2 T "
        "residence per ARL5B, AP5 pairing and two unit binding hazards "
        "of shared access. BLTP3B already allocates free membrane GARP."
    )
    rab: Stock = reads_amount(U)
    garp: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    rab_access = share(rab, capacity=ceiling * rab, grant=proportional)
    dock_access = share(docked, capacity=ceiling * docked, grant=proportional)
    cargo_access = share(carrier, capacity=ceiling * carrier, grant=proportional)
    bind = cycle(rate=binding * rab * garp,
                 per_cycle=[move(1, rab, docked), spend(1, garp)])
    detach = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, rab), form(1, garp)])
    tether = cycle(rate=capture * docked * carrier,
                   per_cycle=[move(1, docked, held), spend(1, carrier)])
    fuse = cycle(rate=pairing * held * ready,
                 per_cycle=[move(1, held, arrived), form(1, rab), form(1, garp),
                            move(1, ready, cis)], publish_extent=True)


docked = cell.stock(cytosol, "tgn_rab6a_garp", U)
held = cell.stock(cytosol, "tgn_rab6a_garp_vps26b_carrier", U)
route = Rab6Tether(rab=mobile, garp=membrane, docked=docked, carrier=carrier,
                   held=held, ready=ready, cis=cis, arrived=arrived)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {docked: 0 * U, held: 0 * U}
