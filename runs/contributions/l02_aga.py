"""P20933 RHEA:11544, PMID 1703489, NCBI Bookshelf NBK599378.

Select fully proteolyzed GlcNAc-Asn. Mature autocleaved AGA releases
aspartate and glycosylamine. Model subsequent spontaneous hydrolysis
separately, with released ammonia protonated in the acidic lumen.
Each completed input adds one GlcNAc to the HexB export route and
one ammonium to SLC12A9. Retain aspartate in the lumen. Water and
proton exchange buffered. No assignment to intact glycoproteins.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l08_slc12a9 import trapped
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_hexb import lumen
from runs.contributions import l09_nagpa as sorting
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycoasparagineCleavage(Component):
    source = (
        "Count mature AGA sites. Match HexB 1/T low-load hazard at "
        "unit enzyme. Assume glycosylamine hydrolysis twice as fast "
        "to distinguish this transient from free GlcNAc."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    aspartate: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(2 / T, nonnegative=True)
    cut = cycle(rate=activity * enzyme * substrate,
                per_cycle=[move(1, substrate, intermediate), form(1, aspartate)],
                publish_extent=True)
    hydrolyze = cycle(rate=hydrolysis * intermediate,
                      per_cycle=[move(1, intermediate, sugar), form(1, ammonium)],
                      publish_extent=True)


class AgaActivation(Component):
    source = (
        "PMIDs 9737998 and 8846222. Pair ER precursors before "
        "autocleavage into two alpha/beta sets. Lump both cuts at "
        "1/T, with 1 T precursor depletion at unit input. Assume "
        "one covered sorting determinant per exported dimer and "
        "1 T post-sorting delivery including later trimming."
    )
    precursor: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    sorted_capped: Stock = reads_amount(U)
    sorted_open: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    transport = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=pairing * precursor * precursor,
                     per_cycle=[spend(2, precursor), form(1, paired)])
    process = flow(source=paired, target=cleaved, rate=cleavage * paired, publish_total=True)
    deliver = cycle(rate=transport * sorted_open,
                    per_cycle=[spend(1, sorted_open), form(2, sites)], publish_extent=True)
    bypass = cycle(rate=transport * sorted_capped,
                   per_cycle=[spend(1, sorted_capped), form(2, sites)], publish_extent=True)


precursor, paired, cleaved, loaded, outbound, covered, exposed, capped, opened = stages = tuple(
    cell.stock(cytosol, "aga_" + label, U) for label in (
        "er_precursor", "er_dimer", "er_cleaved", "loaded", "outbound", "golgi_diester",
        "golgi_m6p", "sorted_diester", "sorted_m6p",
    )
)
active = cell.stock(lysosome, "active_aga_sites", U)
substrate = cell.stock(lysosome, "glcnac_asparagine", U)
amine = cell.stock(lysosome, "glcnac_glycosylamine", U)
asp = cell.stock(lysosome, "aspartate", U)
parts: tuple[Component, ...] = (
    GlycoasparagineCleavage(enzyme=active, substrate=substrate, intermediate=amine,
                            aspartate=asp, sugar=lumen, ammonium=trapped),
    # Redirect prior site supply to precursors. Count two chains per
    # stage from paired through sorted. Only delivered sites see lysosomal
    # substrate. Compare ammonium release as COPII availability varies.
    synthesis(precursor, 0.1 * U / T, source="Assume prior supply before ER processing."),
    AgaActivation(precursor=precursor, paired=paired, cleaved=cleaved,
                  sorted_capped=capped, sorted_open=opened, sites=active),
    Budding(cargo=cleaved, capacity=free, loaded=loaded, outbound=outbound,
            arrived=covered).named("aga_export"),
    Access(pool=covered).named("aga_diester_access"),
    sorting.Uncover(active=sorting.active, covered=covered, exposed=exposed,
                    sugar=sorting.sugar).named("aga_uncover"),
    sorting.HydrolaseSorting(returned=sorting.arrived, covered=covered, exposed=exposed,
                             sorted_diester=capped, sorted_monoester=opened).named("aga_sort"),
    degradation(active, 0.1 / T, source="Borrow HexB mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, **{s: 0 * U for s in (*stages, substrate, amine, asp)},
}
