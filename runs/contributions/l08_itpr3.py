"""Q14573 RHEA:29671. PMID 37898605 structural calcium
titration of IP3R3 supports high-affinity activation and inhibition
at higher calcium. Treat conformational bias qualitatively without
mapping particle counts to transition rates.

Compare store release and SERCA turnover across priming Ca pulses
at fixed IP3. Include four chains per refractory tetramer. Released
Ca enters the existing cytosolic pool, activating PLCD1 and ITPKA.
Assume sparse channels with negligible Ca and IP3 sequestration.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_itpr1 import Ip3Release, calcium, ip3, stored
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeThreeRelease(Ip3Release):
    source = (
        "Borrow IP3R1 tetramer assembly, four-site IP3 dependence, "
        "basal closing and permeability. Assume activating Ca midpoint "
        "0.1 U and inhibitory 1 U on PLCD1 scale. Assume inhibition "
        "up to four times basal closure with 2 T recovery at low Ca."
    )
    refractory: Stock = reads_amount(U)
    high_affinity = parameter(0.1 * U, within=(0.001, 1000))
    low_affinity = parameter(1 * U, within=(0.001, 1000))
    inhibition = parameter(4 / T, nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    _pair = Ip3Release.occupancy * Ip3Release.occupancy
    gate = flow(source=Ip3Release.closed, target=Ip3Release.opened,
                rate=Ip3Release.activation * Ip3Release.closed * _pair * _pair
                * Ip3Release.cytoplasm / (high_affinity + Ip3Release.cytoplasm))
    inhibit = flow(source=Ip3Release.opened, target=refractory,
                   rate=inhibition * Ip3Release.opened * Ip3Release.cytoplasm / (low_affinity + Ip3Release.cytoplasm))
    reset = flow(source=refractory, target=Ip3Release.closed,
                 rate=recovery * refractory * low_affinity / (low_affinity + Ip3Release.cytoplasm))


single, closed, opened, refractory = (
    cell.stock(cytosol, "itpr3_" + stage, U)
    for stage in ("subunits", "closed", "open", "refractory")
)
route = TypeThreeRelease(single=single, closed=closed, opened=opened, refractory=refractory,
                         ligand=ip3, store=stored, cytoplasm=calcium)
parts: tuple[Component, ...] = (route, Access(pool=opened).named("itpr3_open_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (single, closed, opened, refractory)}
