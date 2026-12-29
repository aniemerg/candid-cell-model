"""Alternate end states of a finite cohort of Golgi chondroitin chains.

Q86X52 GO:0047238 and GO:0050510 support both transfer reactions.
Human co-expression work (doi:10.1038/s41467-025-66787-5) supports
CHSY1-CHPF heterodimers. Count assembled complexes as active units.
Pool UDP-glucuronate transport with transfer, assuming rapid delivery
from the same source used by HAS1. UDP remains in the Golgi pool.
Supply pre-initiated GalNAc ends and a matching GalNAc donor cohort.
Assume equal encounter coefficients at low occupancy, 1/T per end
at unit enzyme and donor amounts. Extents count residues added while
the sum of the two terminal states counts intact chains."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l01_has1 import uronate
from runs.contributions.l03_dystroglycan import udp


class ChondroitinPolymerase(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    gal_end: Stock = reads_amount(U)
    acid_end: Stock = reads_amount(U)
    galnac: Stock = reads_amount(U)
    uronate: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    glucuronyl = parameter(1 / (U * U * T), nonnegative=True)
    galactosaminyl = parameter(1 / (U * U * T), nonnegative=True)
    add_glca = cycle(
        rate=glucuronyl * active * gal_end * uronate,
        per_cycle=[spend(1, gal_end), spend(1, uronate), form(1, acid_end), form(1, udp)],
        publish_extent=True,
    )
    add_galnac = cycle(
        rate=galactosaminyl * active * acid_end * galnac,
        per_cycle=[spend(1, acid_end), spend(1, galnac), form(1, gal_end), form(1, udp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "golgi_chsy1_chpf", U)
gal_end = cell.stock(cytosol, "golgi_cs_galnac_ends", U)
acid_end = cell.stock(cytosol, "golgi_cs_glca_ends", U)
galnac = cell.stock(cytosol, "golgi_udp_galnac", U)
reaction = ChondroitinPolymerase(
    active=active,
    gal_end=gal_end,
    acid_end=acid_end,
    galnac=galnac,
    uronate=uronate,
    udp=udp,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    gal_end: 1 * U,
    acid_end: 0 * U,
    galnac: 1 * U,
}
