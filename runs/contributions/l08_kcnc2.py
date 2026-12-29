"""Q96PR1 RHEA:29463. Optional neuronal Kv3.2 tetramers.
PMC2290075 estimates 27% inhibition of a Kv3.1/3.2-like current
component in rat interneurons with cAMP elevation. Transfer this
fraction as a proxy for a fully marked Kv3.2 cohort, not a measured
human phosphorylation effect. Lump PKA-dependent modification into
one effective mark per tetramer. Omit reversal and protein renewal
during the short depolarized pulse.

Compare pump recovery as PKIG sequesters PKA. Each marked channel
retains one ATP-derived phosphate and releases one ADP. Count four
chains in either state and one bath K gained per cytosolic K lost.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Kv32(Component):
    source = (
        "Borrow Kv3.1 marking scale at unit active kinase and ATP "
        "and its averaged outward permeability at fixed depolarization. "
        "Treat voltage, Mg and proton buffering as external."
    )
    kinase: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    residual = parameter(0.73, within=(0, 1))
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    modify = cycle(rate=activity * kinase * unmarked * donor,
                   per_cycle=[move(1, unmarked, marked), move(1, donor, spent)], publish_extent=True)
    efflux = flow(source=inside, target=outside, rate=permeability * (unmarked + residual * marked) * inside,
                  publish_total=True)


surface = cell.stock(cytosol, "surface_kv32", U)
marked = cell.stock(cytosol, "surface_kv32_pka_mark", U)
route = Kv32(kinase=pka, unmarked=surface, marked=marked, donor=atp_c, spent=adp_c,
             inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {surface: 0 * U, marked: 0 * U}
