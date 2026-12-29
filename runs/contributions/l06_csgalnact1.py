"""Follow the first GalNAc and next GlcA on a finite Golgi linker cohort.

Supply linker and l01_has1.uronate. Compare initiation at equal donor pools
and follow first polymerase transfer, Golgi UDP and HAS1 competition.
Count linker + primed + extended. No complete or sulfated chains inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_galnt1 import donor as galnac
from runs.contributions.l01_has1 import uronate
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


class ChondroitinStart(Component):
    source = (
        "Q8TDX6 GO:0047237 motivates GalNAc transfer to completed linker. "
        "doi:10.1038/s41467-026-73361-0, human backbone polymerase complex, "
        "use assembled CHSY3-CHPF capacity for the next GlcA addition. "
        "Assume sufficient carrier exchange to replace luminal UDP-GlcA "
        "immediately from cytosol. This net debit pools transport, counterion "
        "supply and transfer without placing a Golgi enzyme in cytosol. "
        "Use existing shared uronate allocation and preloaded UDP-GalNAc."
    )
    initiator: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    galnac: Stock = reads_amount(U)
    glca: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    initiation = parameter(1 / (U * U * T), nonnegative=True)
    elongation = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=initiation * initiator * linker * galnac,
        per_cycle=[move(1, linker, primed), move(1, galnac, released)], publish_extent=True,
    )
    extend = cycle(
        rate=elongation * polymerase * primed * glca,
        per_cycle=[move(1, primed, extended), move(1, glca, released)], publish_extent=True,
    )


initiator = golgi_stock("active_csgalnact1")
polymerase = golgi_stock("active_chsy3_chpf")
linker = golgi_stock("gag_linker_tetrasaccharide")
primed = golgi_stock("galnac_primed_linker")
extended = golgi_stock("chondroitin_first_glca")
reaction = ChondroitinStart(initiator=initiator, polymerase=polymerase, linker=linker,
                            primed=primed, extended=extended, galnac=galnac, glca=uronate, released=udp)
# Borrow unit-input HAS1 transfer scales and assumed replacement rates.
parts: tuple[Component, ...] = (reaction, *(
    part for enzyme in (initiator, polymerase) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Effective Golgi assembly and arrival."),
        degradation(enzyme, 0.1 / T, source="Assume slow 10 T turnover."),
    )
))
start: dict[Stock, Quantity] = {
    initiator: 1 * U, polymerase: 1 * U,
    linker: 0 * U, primed: 0 * U, extended: 0 * U,
}
