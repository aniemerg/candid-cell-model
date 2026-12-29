"""MAR05389. MRI1 and APIP feed ENOPH1. Existing iron ADI1
splits the resulting acireductone into formate and KMTB. Recover
the sulfur-containing C5 skeleton as methionine for MARS1 using
the amino nitrogen of AFMID-derived kynurenine. Kynurenate formation
includes rapid cyclization with water buffered. Keep matrix AADAT
separate and retain the l02_afmid PLP-loaded KYAT1 cohort.

MAR05391 and HMDB0001553 assign an alternative L-glutamate donor
to human TAT. Each transfer sends one C5 skeleton to methionine
and returns another to the 2-oxoglutarate pool for BBOX1 or KYAT1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_afmid import acid, kyn, kyat1
from runs.contributions.l02_enoph1 import product
from runs.contributions.l04_elp3 import met
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l05_tat import tat, hpp
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l09_turnover import Access


class MethionineReturn(Component):
    source = (
        "PMC2474740 Table 1, recombinant human GTK transamination "
        "with L-kynurenine and alpha-keto-gamma-methiolbutyrate. "
        "Borrow 0.5/(U² T) from the alternate acceptor in l02_afmid. "
        "Assume dilute substrate pairs compete for finite kynurenine."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * acceptor,
                     per_cycle=[move(1, donor, spent), move(1, acceptor, recovered)],
                     publish_extent=True)


class GlutamateDonation(Component):
    source = (
        "RHEA:25798 and Human-GEM MAR05391. Assume low KMTB and one "
        "tenth the l05_tat HPP coefficient for the secondary acceptor. "
        "Attenuate with competing HPP at an assumed 1 U midpoint."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    activity = parameter(0.05 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * amino * sulfur / (1 + competitor / (1 * U)),
                     per_cycle=[move(1, amino, acid), move(1, sulfur, recovered)],
                     publish_extent=True)


route = MethionineReturn(enzyme=kyat1, donor=kyn, spent=acid, acceptor=product, recovered=met)
alternative = GlutamateDonation(enzyme=tat, amino=glutamate, acid=keto, sulfur=product,
                                recovered=met, competitor=hpp)
parts: tuple[Component, ...] = (
    route, alternative, Access(pool=kyn).named("cytosolic_kynurenine_access"),
    Access(pool=product).named("cytosolic_kmtb_access"),
)
start: dict[Stock, Quantity] = {}
