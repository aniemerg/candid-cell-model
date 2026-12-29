"""Q53FP2 PMID 26875622 supports NACHO-dependent alpha7 folding,
Golgi maturation and surface expression. Track five CHRNA7 chains
per pentamer. Assume one productive ER encounter per chain, then
two pairs and one free folded chain per assembly event. These pairs
are bookkeeping intermediates. Compare shared coat and pump demand
across NACHO pulses at fixed extracellular ACh in a neuronal cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat, l08_chrna2 as ion
from runs.contributions.l02_calr import CalreticulinPass
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NachoPass(CalreticulinPass):
    source = "Borrow ER chaperone capture 1/(U T) and release 1/T, other folding factors buffered."


class AlphaSeven(Component):
    source = (
        "Unit association with pair symmetry factor. Borrow alpha2beta2 "
        "assembly and effective two-ACh gate, without inferring site "
        "count. Retain two ligands until closure. Approximate early "
        "current before desensitization, fixed drive and same calcium "
        "tracer coefficient as alpha5, no selectivity calibration."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    pentamer: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    assembly = parameter(0.25 / (U * U * T), nonnegative=True)
    opening = parameter(4 / (U * U * T), nonnegative=True)
    closing = parameter(4 / T, nonnegative=True)
    permeability = parameter(0.02 / (U * T), nonnegative=True)
    join = cycle(rate=association * chain * chain, per_cycle=[spend(2, chain), form(1, pair)])
    assemble = cycle(rate=assembly * pair * pair * chain,
                     per_cycle=[spend(2, pair), move(1, chain, pentamer)])
    bind = cycle(rate=opening * closed * ligand * ligand,
                 per_cycle=[move(1, closed, opened), spend(2, ligand)])
    close = cycle(rate=closing * opened, per_cycle=[move(1, opened, closed), form(2, ligand)])
    conduct = cycle(rate=permeability * bath * opened, per_cycle=[move(1, bath, calcium)],
                    publish_extent=True)


active, raw, held, folded, pair, assembled, loaded, outbound, golgi, closed, opened = states = tuple(
    cell.stock(cytosol, "chrna7_" + name, U) for name in (
        "er_nacho_sites", "nascent", "nacho_bound", "folded", "pair", "er_pentamer",
        "copii", "outbound", "golgi", "closed", "opened",
    )
)
parts: tuple[Component, ...] = (
    NachoPass(free=active, client=raw, held=held, released=folded),
    Access(pool=active).named("nacho_access"),
    Access(pool=folded).named("alpha7_chain_access"),
    synthesis(active, 0 * U / T, source="Optional ER NACHO supply."),
    degradation(active, 0.1 / T, source="Assume 10 T free lifetime."),
    AlphaSeven(chain=folded, pair=pair, pentamer=assembled, closed=closed, opened=opened,
               ligand=ion.ligand, bath=ion.bath, calcium=ion.calcium),
    coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("alpha7_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("alpha7_delivery"),
    ion.CationCurrent(opened=opened, na_i=ion.sodium_in, na_o=ion.sodium_out,
                      k_i=ion.potassium_in, k_o=ion.potassium_out).named("alpha7_current"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
