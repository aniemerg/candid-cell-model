"""PALI1 exchange redirects SUZ12-containing PRC2.1 from EPOP.

Q15022 PMID 29628311 supports alternative accessory composition.
Choose the long LCOR product PALI1. Keep PHF19, SUZ12, EED and EZH2
in the shared core. Assume internal K1241 methylation while associated.
PMID 34321472 Fig 3a measured EED binding to isolated human PALI1
peptides with Kd 241, 19.0 and 7.49 µM for me1, me2 and me3.
Use relative occupancy at assumed 19 µM effective local concentration,
without converting bulk U to concentration. Assume a twofold limiting
activity enhancement, no separate DNA-binding increment.

At fixed SAM compare added PALI1 with no added partner. Less original
PRC2.1 remains for CDH1 capture. K1241 methylation competes with K27
transfer before it can stimulate production of the PRC1-readable mark.
Count one PALI1 per exchanged complex, one EPOP released per exchange.
Keep K1241 marks on return. Each methyl regardless of target costs one
SAM and releases one SAH. No additional catalytic subunit input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l07_aebp2 as h
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class PaliExchange(Component):
    source = "Assume reversible 1/(U T) accessory exchange for all K1241 states."
    original: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    epop: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    enter = cycle(rate=k * original * partner,
                  per_cycle=[move(1, original, assembled), move(1, partner, epop)])
    leave = cycle(rate=k * assembled * epop,
                  per_cycle=[move(1, assembled, original), move(1, epop, partner)])


class PaliMark(Component):
    source = "Assume intracomplex transfer at 0.3/T at unit SAM as in AEBP2 with unit target."
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(0.3 / (U * T), nonnegative=True)
    write = cycle(rate=k * before * donor, per_cycle=[move(1, before, after), move(1, donor, spent)])


epop = cell.stock(nucleus, "epop_from_pali_exchange", U)
free = tuple(cell.stock(nucleus, f"pali1_k1241_me{i}", U) for i in range(4))
bound = tuple(cell.stock(nucleus, f"prc2_pali1_k1241_me{i}", U) for i in range(4))
start: dict[Stock, Quantity] = {s: 0 * U for s in (epop, *free, *bound)}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=epop).named("pali1_epop_access"),
    RemodelerAccess(pool=h.me1).named("pali1_k27mono_access"),
)
for i, occupancy in enumerate((0, 19 / (19 + 241), 0.5, 19 / (19 + 7.49))):
    parts += (
        PaliExchange(original=h.bound2, partner=free[i], assembled=bound[i], epop=epop)
        .named(f"pali1_exchange_{i}"),
        *(h.AebpTransfer(enzyme=bound[i], site=x, product=y, donor=h.sam, spent=h.sah,
                         activity=(0.3 * (1 + occupancy)) / (U * U * T)).named(f"pali1_{i}_k27_{j}")
          for j, (x, y) in enumerate(((h.unmarked, h.me1), (h.me1, h.me2), (h.me2, h.marked)))),
    )
    if i < 3:
        parts += (
            RemodelerAccess(pool=bound[i]).named(f"pali1_core_access_{i}"),
            PaliMark(before=bound[i], after=bound[i+1], donor=h.sam, spent=h.sah)
            .named(f"pali1_k1241_{i}"),
        )
