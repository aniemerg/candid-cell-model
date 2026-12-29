"""R-HSA-5577237 and PMID 10219239. Select a MiRP1-associated
population without assigning obligatory KCNE2 occupancy to other
Kv11.1 channels. Use the existing closed pool as eligible delivered
tetramers. Assume assembly before a coarse-grained depolarization
step which ends in inactivation. Retain auxiliary units through
the tail. One contact set represents unknown auxiliary stoichiometry.

Vary auxiliary input at matched RNF207 maturation and imposed pulse.
Compare net outward K and Na/K pump recovery. Count four KCNH2
per tetramer and one KCNE2 set across paired states. Include both
gross flows in each potassium balance. No voltage calibration.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_kcnh2 import TailCurrent, closed, potassium_in, potassium_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MirpAssembly(BAF45Binding):
    source = "Assume 1/(U T) capture and 20 T residence of the closed pair."


class PriorDrive(Component):
    source = "Assume optional 1 T mean delay to inactivation at unit drive. Default no preceding pulse."
    ready: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    drive = parameter(0 / T, nonnegative=True)
    prime = flow(source=ready, target=inactive, rate=drive * ready)


aux, ready, inactive, opened = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("kcne2_sets", "kcnh2_kcne2_closed", "kcnh2_kcne2_inactive", "kcnh2_kcne2_open")
)
parts: tuple[Component, ...] = (
    Access(pool=closed).named("kcnh2_closed_access"),
    Access(pool=ready).named("mirp1_closed_access"),
    MirpAssembly(scaffold=closed, partner=aux, assembled=ready, release=0.05 / T),
    PriorDrive(ready=ready, inactive=inactive),
    TailCurrent(inactive=inactive, opened=opened, closed=ready,
                inside=potassium_in, outside=potassium_out).named("mirp1_tail"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
