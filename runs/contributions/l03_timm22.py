"""Q9Y584. Human Tim29 assembly and stability PMC5016092,
human TIM22 structure PMC8027037. Use one inserted TIMM22,
one TIMM29 and one AGK plus associated small TIM complement
per new groove. Keep resident partners separate from itinerant
client slots. Assume membrane insertion after TOM passage is
rapid at permissive potential. Matrix indexes the inner membrane.
l03_agk forms the complement from one AGK and the l03_timm10b hexamer.

UPM-Q9Y584 disulfide. UniProt Q9Y584 PTM, PMID 27265872 (yeast
and human Tim22 variants): TIMM22 carries an intramolecular
disulfide on its intermembrane side, Cys69 to Cys141 as recalled
from the UniProt entry and not rechecked, and without it TIMM22 is
poorly built into the TIM22 complex. TOM passage now delivers a
reduced form. Oxidized CHCHD4 of l02_gfer forms the disulfide, one
CHCHD4 turnover per chain, and only the oxidized chain joins
TIMM29 and the AGK complement. TIM22 assembly, and with it carrier
insertion, then waits on the same CHCHD4 relay as the small TIMs,
COX17 and MICU1, and on GFER and cytochrome c to recharge it.
CHCHD4 as the oxidant is assumed from its IMS role. The paper
shows the bond and its need for assembly. Reduced chains are
lost faster, an assumption. TIMM22 message starts empty, so the
default cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l02_gfer import oxidized, reduced
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.contributions.l03_timm9 import timm22
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Tim22Assembly(Component):
    source = (
        "Lump recruitment of both partners without fixing an "
        "assembly order. Borrow one T for unit inputs from carrier "
        "handoff. No direct catalytic role for AGK lipid kinase."
    )
    insertase: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=assembly * insertase * scaffold * partners,
                 per_cycle=[move(1, insertase, channel), spend(1, scaffold), spend(1, partners)],
                 publish_extent=True)


class DisulfideFormation(Component):
    source = (
        "Assumed. One T at unit oxidized CHCHD4, the l02_gfer TIM9 "
        "slope. One disulfide and one CHCHD4 turnover per chain."
    )
    thiol: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=exchange * ox * thiol,
                    per_cycle=[move(1, ox, red), move(1, thiol, folded)], publish_extent=True)


message, engaged, precursor, transit = (
    cell.stock(cytosol, "timm22_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
# inserted now counts chains with the intramolecular disulfide.
inserted = cell.stock(matrix, "inserted_timm22", U)
thiol = cell.stock(matrix, "ims_reduced_timm22", U)
scaffold = cell.stock(matrix, "available_timm29", U)
partners = cell.stock(matrix, "agk_small_tim_complement", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_timm22"),
    TomTransit(pore=free, cargo=precursor, engaged=transit, delivered=thiol).named("timm22_passage"),
    DisulfideFormation(thiol=thiol, ox=oxidized, red=reduced,
                       folded=inserted).named("l03b_timm22_disulfide"),
    Access(pool=thiol).named("l03b_reduced_timm22_access"),
    degradation(thiol, 0.1 / T, source="Assumed 10 T mean life of a reduced, unassembled chain."),
    Tim22Assembly(insertase=inserted, scaffold=scaffold, partners=partners, channel=timm22),
    degradation(timm22, 0.05 / T, source="Borrow 20 T free lifetime from other inner membrane machinery."),
)
# At equal SLC25A20 input vary available TIMM29. Each completion
# adds one groove counted in free plus all engaged states until loss.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (message, engaged, precursor, transit, inserted, thiol, scaffold, partners)
}
