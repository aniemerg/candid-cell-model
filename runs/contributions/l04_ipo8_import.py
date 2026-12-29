"""Importin-8 carries loaded AGO2 into the nucleus.

Reactome R-HSA-5578744 (release 99): IPO8:AGO2:miRNA (cytosol) +
RAN:GTP -> AGO2:miRNA (nucleoplasm) + IPO8:RAN:GTP. Ohrt et al. 2008
(Nucleic Acids Res 36:6439, PMID 18842624), human cells: loaded
nuclear RISC originates in the cytoplasm. Weinmann et al. 2009 (Cell
136:496, PMID 19167051), HeLa: Imp8 knockdown lowers the nuclear
Ago2 pool. Nishi et al. 2013 (RNA 19:17, PMID 23150874): TNRC6A
carries a nuclear export signal and navigates Argonaute between the
compartments. No import or export rate is given in the abstracts.

Model. The IPO8:AGO2:miR-26 pair of l04_ipo8_ago2 meets shared
nuclear Ran-GTP (l05_xpot). The loaded AGO2 is released inside and
IPO8 leaves as IPO8:Ran-GTP. That carrier returns to the cytosol,
where RanGAP-assisted hydrolysis frees IPO8 and yields Ran-GDP and
phosphate, with the Ipo9Return steps of l05_ipo9. Nuclear loaded
AGO2 goes back to the cytosolic loaded pool by a first-order export
that absorbs the TNRC6A and exportin route. No AGO2, guide or IPO8
is made or lost here.

What changes. Source and destination move in opposite directions:
each passage lowers the cytosolic pair, and so its inactivation of
CDC6 message, and raises nuclear loaded AGO2. The carrier side
draws nuclear Ran-GTP against tRNA export, the importin alpha
returns and every other Ran-dependent delivery, and returns one
Ran-GDP and one phosphate per round. Low Ran-GTP or RanGAP leaves
IPO8 parked as pair or as IPO8:Ran-GTP, so less free IPO8 recruits
loaded AGO2 to message. Sum the cytosolic free and paired states
and nuclear_ago2_mir26 for loaded AGO2.

What uses the cargo. Nothing nuclear yet: promoter and nuclear RNA
targets of the guide are not in the cell, which is unknown, not
zero. For now the nuclear pool is a reserve that guide turnover and
family captures cannot reach.

Assumed. The 1/(U T) Ran-dependent passage of l06_rpl18a, the
0.05/T basal and 1/(U T) RanGAP return of l05_ipo9, and a 2 T
nuclear residence before export. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l05_xpot as x
from runs.contributions.l04_ipo8_ago2 import ipo8, pair
from runs.contributions.l05_ago2 import loaded
from runs.contributions.l05_ipo9 import Ipo9Return
from runs.nuclear_inventory import cell, nucleus


class Ipo8Passage(Component):
    source = (
        "R-HSA-5578744; PMIDs 18842624 and 19167051. One Ran-GTP "
        "releases one loaded AGO2 inside and takes the carrier. Borrow "
        "the 1/(U T) Ran-dependent delivery of l06_rpl18a. Not measured."
    )
    pair: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    transit = parameter(1 / (U * T), nonnegative=True)
    enter = cycle(rate=transit * pair * ran,
                  per_cycle=[move(1, pair, delivered), move(1, ran, returning)],
                  publish_extent=True)


class Ipo8Return(Ipo9Return):
    source = (
        "Borrow the IPO9 return of l05_ipo9: 0.05/T basal and 1/(U T) "
        "RanGAP-assisted release, passage and hydrolysis pooled."
    )


class LoadedAgoExport(Component):
    source = (
        "PMID 23150874: TNRC6A shuttles Argonaute and is exported. "
        "Assume a first-order return after a 2 T nuclear residence. "
        "TNRC6A and exportin are implicit in the rate."
    )
    nuclear: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    export = parameter(0.5 / T, nonnegative=True)
    leave = flow(source=nuclear, target=cytosolic, rate=export * nuclear, publish_total=True)


inside = cell.stock(nucleus, "nuclear_ago2_mir26", U)
returning = cell.stock(nucleus, "ipo8_ran_gtp", U)
parts: tuple[Component, ...] = (
    Ipo8Passage(pair=pair, ran=x.ran_gtp, returning=returning,
                delivered=inside).named("l04_ipo8_ago2_passage"),
    Ipo8Return(returning=returning, carrier=ipo8, gap=x.gap, gdp=x.ran_gdp,
               pi=x.phosphate_c).named("l04_ipo8_return"),
    LoadedAgoExport(nuclear=inside, cytosolic=loaded).named("l04_nuclear_ago2_mir26_export"),
)
start: dict[Stock, Quantity] = {inside: 0 * U, returning: 0 * U}
