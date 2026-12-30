"""R-HSA-1028788. Human FUT8 bound to G0 and GDP (PMID 32080177)
supports selection of biantennary GlcNAc-terminated G0 and transfer to
the innermost GlcNAc. Track the G0F cohort before galactosylation.
Reactome R-ALL-744239 places lumenal GMP in SLC35C1 exchange.
One inward donor per outward GMP in an inward-driven pulse. This
competes with ER entry and feeds cytosolic GMP metabolism. No
regeneration of counter-substrate inferred from GDP alone.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional,
    reads_amount, share,
)
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l06_gfus import donor
from runs.protein_turnover import degradation, synthesis


class CoreFucose(Component):
    source = (
        "Match ER donor entry at 1 U transporter and GMP. Share two "
        "cytosolic pools per T. Use MFNG low occupancy transfer scale "
        "at unit enzyme and donor. Proton exchange implicit."
    )
    transporter: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(outside, capacity=limit * outside, grant=proportional)
    import_rate = parameter(0.5 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(
        rate=import_rate * transporter * outside * counter,
        per_cycle=[move(1, outside, inside), move(1, counter, released)],
        publish_extent=True,
    )
    transfer = cycle(
        rate=activity * enzyme * acceptor * inside,
        per_cycle=[move(1, acceptor, product), move(1, inside, spent)],
        publish_extent=True,
    )


fut8 = golgi_stock("active_fut8")
carrier = golgi_stock("active_slc35c1")
lumen = golgi_stock("gdp_fucose")
counter = golgi_stock("gmp")
gdp = golgi_stock("gdp")
g0 = golgi_stock("g0_nglycan")
g0f = golgi_stock("g0f_nglycan")
parts: tuple[Component, ...] = (
    CoreFucose(transporter=carrier, enzyme=fut8, outside=donor, inside=lumen,
               counter=counter, released=gmp, spent=gdp, acceptor=g0, product=g0f),
    *(part for protein in (fut8, carrier) for part in (
        synthesis(protein, 0.05 * U / T, source="Assume steady Golgi supply at 1 U."),
        degradation(protein, 0.05 / T, source="Borrow MFNG 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {
    carrier: 1 * U, fut8: 1 * U, counter: 1 * U, lumen: 0 * U,
    gdp: 0 * U, g0: 0 * U, g0f: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=gdp).named("bl_l02_fut8_gdp_access"),
)
