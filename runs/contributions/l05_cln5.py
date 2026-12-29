"""O75503 rows 70017 and 70019. PMID 35427157 reports fluorescent
thioester hydrolysis. Treat native substrate access as uncertain.
The established BMP reaction (PMID 37708259) makes it especially
important not to assign all lysosomal CLN5 to thioester turnover.
Use only an effective participating fraction, with no inference about
the relative importance of the two enzyme functions.

Supply a separate luminal palmitoyl-CoA pulse only if accessible.
Cytosolic acyl-CoA cannot be spent across the lysosomal membrane.
Assume equal affinity for both thioesters (1 U midpoint), sharing
one 0.25/T turnover budget below the PPT1 unit reference. Both routes
liberate the same palmitate. Only the peptide route exposes protease
substrate. Water is implicit."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions.l09_ppt1 import acylated, accessible, lipid


class Cln5Thioesters(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    acylated: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    activity = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(acylated, capacity=ceiling * acylated, grant=proportional)
    _available = activity * active / (acylated + donor + 1 * U)
    hydrolyze = cycle(
        rate=_available * donor,
        per_cycle=[spend(1, donor), form(1, coa), form(1, lipid)], publish_extent=True,
    )
    expose = cycle(
        rate=_available * acylated,
        per_cycle=[spend(1, acylated), form(1, accessible), form(1, lipid)], publish_extent=True,
    )


active = cell.stock(lysosome, "thioester_accessible_cln5", U)
donor = cell.stock(lysosome, "luminal_palmitoyl_coa", U)
coa = cell.stock(lysosome, "released_coa", U)
reaction = Cln5Thioesters(
    active=active,
    donor=donor,
    coa=coa,
    acylated=acylated,
    accessible=accessible,
    lipid=lipid,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    donor: 0 * U,
    coa: 0 * U,
}
