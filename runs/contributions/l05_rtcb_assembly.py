"""CPX-6411 one RTCB and two Mn(II), CHEBI:29035. Human tRNA
ligase core doi:10.1038/s41467-026-77450-y motivates a conditional
DDX1, CGI99 and FAM98B assembly set. Unresolved accessory counts
and alternative FAM98 forms are not extra RTCB. Move the selected
amount from initial l07_rtcb.active to unassembled input. Retain
steady replacement and retirement there. Borrow 1/T assembly and
metal capture at unit inputs. Assume sequential loading with rapid
nucleocytosolic Mn exchange. Two Mn leave accounting with each
retired holocomplex. Trace ligation of TSEN products against CLP1
and PYROXD1 capture, and remaining Mn for Golgi uptake."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.contributions.l07_rtcb import active
from runs.contributions.l09_tmem165 import mn


class LigaseAssembly(Component):
    source = __doc__
    rtcb: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    mn: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * rtcb * scaffold,
                     per_cycle=[spend(1, rtcb), spend(1, scaffold), form(1, apo)])
    prime = cycle(rate=loading * apo * mn,
                  per_cycle=[spend(1, apo), spend(1, mn), form(1, single)])
    complete = cycle(rate=loading * single * mn,
                     per_cycle=[spend(1, single), spend(1, mn), form(1, active)],
                     publish_extent=True)


rtcb = cell.stock(nucleus, "unassembled_rtcb", U)
scaffold = cell.stock(nucleus, "ddx1_cgi99_fam98b_sets", U)
apo = cell.stock(nucleus, "apo_rtcb_ligase", U)
single = cell.stock(nucleus, "rtcb_ligase_one_mn", U)
reaction = LigaseAssembly(
    rtcb=rtcb,
    scaffold=scaffold,
    apo=apo,
    single=single,
    active=active,
    mn=mn,
).named("rtcb_assembly_ligaseassembly")
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    rtcb: 0 * U,
    scaffold: 0 * U,
    apo: 0 * U,
    single: 0 * U,
}
