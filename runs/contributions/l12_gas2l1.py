"""Q99501. PMID 32289147 reports G2/M NEK2 phosphorylation at
GAS2L1 Ser352 relieving CH-GAR autoinhibition. Track simultaneous
contacts with centrosomal microtubules and F-actin in the existing
mitotic pool. No inference of separation force or spindle geometry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_nek2 import nek2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LinkerOpening(Component):
    source = (
        "Assume full autoinhibition before one transfer and persistent "
        "mark through this pulse. Assume 1 T release of inhibition "
        "at unit kinase and ATP. NEK2 turnover remains in l07_nek2."
    )
    kinase: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    expose = cycle(rate=activity * kinase * closed * atp,
                   per_cycle=[move(1, closed, exposed), move(1, atp, adp)], publish_extent=True)


class DualContact(SkaPairing):
    source = (
        "Borrow l01_gas2l3 lattice-first order, 1/(U T) capture and "
        "2 T residence. Assume one polymer unit protected at each "
        "contact, without requiring tubulin acetylation."
    )


closed, exposed, docked, bridge = states = tuple(cell.stock(cytosol, key, U) for key in (
    "closed_gas2l1", "gas2l1_ps352", "gas2l1_ps352_lattice", "gas2l1_ps352_lattice_actb",
))
parts: tuple[Component, ...] = (
    LinkerOpening(kinase=nek2, closed=closed, exposed=exposed, atp=atp_c, adp=adp_c),
    DualContact(first=exposed, second=polymer, pair=docked).named("gas2l1_lattice"),
    Access(pool=docked).named("gas2l1_lattice_access"),
    DualContact(first=docked, second=filament, pair=bridge).named("gas2l1_actin"),
)
# Compare available filament and spindle motor loading across NEK2
# inputs. Docked and bridge each hold one dimer. Bridge adds one ACTB.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
