"""SGK1 shifts proton sensitivity of the existing apical K recycling arm.

OPM-Q9HBY8-P48048 lists SGK2. PMID 12878206 studied SGK1 with NHERF2
in Xenopus oocytes, wild-type ROMK1 current midpoint pH 7.05 vs 6.95.
Use SGK1 and assume permissive NHERF2. Transfer just the relative
proton midpoint ratio 10**0.10 to fully marked human tetramers, with
equal log shifts per S44. This occupancy mapping is assumed. Keep
surface delivery and maximal permeability fixed to isolate gating.

At equal TAL ROMK and NKCC2 vary SGK1. Follow luminal K and coupled
chloride entry. Count tetramers across five forms, one ATP per added
phosphate. Retire marks with their channels. No reversal over pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l08_nkcc2 as tal, l08_sgk1 as sgk
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class RomkTransfer(Component):
    source = "Assume independent sites, SGK1 scale 1/(U² T) per unmarked chain."
    enzyme: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    sites = parameter(4, within=(1, 4))
    k = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=k * sites * enzyme * before * atp,
                 per_cycle=[move(1, before, after), move(1, atp, adp)], publish_extent=True)


class MarkedCurrent(Component):
    source = "Match l08_nkcc2 clamped voltage, PIP2 gating, rectification and effective volumes."
    channel: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    tubular: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.01, 100))
    bias = parameter(2, within=(0.001, 1000))
    permeability = parameter(0.4 / (U * T), nonnegative=True)
    _rate = permeability * channel * lipid / (1 * U + lipid) / (1 + protons / half)
    recycle = flow(source=internal, target=tubular,
                   rate=0.5 * _rate * tal.downhill.of(internal, bias * tubular), publish_total=True)
    inward = flow(source=tubular, target=internal,
                  rate=_rate * tal.downhill.of(bias * tubular, internal), publish_total=True)


states = (tal.romk, *(cell.stock(cytosol, f"apical_romk_s44p_{i}", U) for i in range(1, 5)))
start: dict[Stock, Quantity] = {s: 0 * U for s in states[1:]}
parts: tuple[Component, ...] = ()
for i, channel in enumerate(states[1:], 1):
    parts += (
        RomkTransfer(enzyme=sgk.active, before=states[i-1], after=channel, atp=sgk.atp_c,
                     adp=sgk.adp_c, sites=5-i).named(f"romk_sgk1_{i}"),
        MarkedCurrent(channel=channel, internal=tal.potassium_in, tubular=tal.k, protons=tal.h_in,
                      lipid=tal.pip2, half=10**(0.025*i) * U).named(f"romk_current_{i}"),
        tal.Access(pool=states[i-1]).named(f"romk_substrate_{i}"),
        degradation(channel, 0.1 / T, source="Match unmarked ROMK 10 T lifetime."),
    )
