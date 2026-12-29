"""Partition finite AK8 between two accessible axonemal populations.

Q8N1V2, PMID 33139725 supports CFAP52 association with AK8 and
CFAP45. Resolve the binary AK8 encounter at CFAP52 sites lacking
local CFAP45, without requiring steric competition. Compare CFAP45
accessory AMP occupancy at fixed AK8 input and varied available
CFAP52. Include the new pair once per partner. Only mobile kinase
undergoes retirement. No extra AMP site inferred on this pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_ak8 import AdenylateBuffer, active, amp, adp_c, atp_c
from runs.nuclear_inventory import cell


class AxonemalKinaseDock(Component):
    source = (
        "Borrow CFAP45 1 T unit encounters and 2 T residence, assuming "
        "one accessible site per CFAP52 and fast ciliary access. Keep "
        "the l12_ak8 shared catalytic denominator, 4.1 micromolar AMP "
        "Km under the same scale and assumed 0.3/T turnover."
    )
    site: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=bind * site * kinase,
                    per_cycle=[move(1, kinase, pair), spend(1, site)])
    release = cycle(rate=off * pair,
                    per_cycle=[move(1, pair, kinase), form(1, site)])


site = cell.stock(cilium, "accessible_cfap52", U)
pair = cell.stock(cilium, "cfap52_ak8", U)
parts: tuple[Component, ...] = (
    AxonemalKinaseDock(site=site, kinase=active, pair=pair),
    AdenylateBuffer(enzyme=pair, mono=amp, di=adp_c, tri=atp_c).named("cfap52_ak8_buffer"),
)
start: dict[Stock, Quantity] = {site: 0 * U, pair: 0 * U}
