"""Q86VK4. PMID 33301730 reports two regulatory clusters and
positive CHD4 transcription in human erythroid cells. Collapse
both into one effective footprint and one competent ZNF410 unit.
Restrict to an optional nucleated erythroid comparison. Follow
the existing GATAD2A-MBD3 motor into IKZF1-GATA1 occupancy of
HBG1. No ZNF410 contact at globin promoters or new globin flux.

Compare ZNF410 pulses at 0.001 U residual Pol II weight, available
CHD4 partners and matched IKZF1. Follow motor retention and HBG1
message delivery. Count one factor per occupied footprint. Each
new CHD4 goes through the original supply and can partition into
NuRD or ChAHP. Only the existing free nuclear loss retires it.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_chahp2 as motor, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Chd4Site(PromoterBinding):
    source = "Borrow KLF1-ALAD open-dependent 1/(U T) capture and 2 T residence."


class Chd4Output(MNTTemplate):
    source = "Assume one processed transcript per occupied promoter completion and rapid export."


class MotorDelivery(Component):
    source = (
        "Assume translation and nuclear arrival implicit in effective "
        "supply, 0.001 U message midpoint and an extra 0.05 U/T at "
        "saturation to balance existing loss at 1 U unbound motor."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.05 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


factor, vacant, occupied = (
    cell.stock(nucleus, key, U) for key in ("znf410_units", "chd4_regulatory_site", "chd4_znf410")
)
message = cell.stock(cytosol, "chd4_induced_message", U)
inactive = cell.stock(cytosol, "chd4_inactive_message", U)
supply, = (p for p in motor.parts if isinstance(p, pt.Synthesis) and p.protein.key == motor.chd4.key)
parts: tuple[Component, ...] = (
    Chd4Site(free=factor, vacant=vacant, bound=occupied, opened=ac.opened, closed=ac.closed),
    Chd4Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("chd4_message_decay"),
    MotorDelivery(message=message, supply=supply.produce),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, vacant, occupied, message, inactive)}
