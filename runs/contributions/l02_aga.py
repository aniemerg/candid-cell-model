"""P20933 RHEA:11544, PMID 1703489, NCBI Bookshelf NBK599378.

Select fully proteolyzed GlcNAc-Asn. Mature autocleaved AGA releases
aspartate and glycosylamine. Model subsequent spontaneous hydrolysis
separately, with released ammonia protonated in the acidic lumen.
Each completed input adds one GlcNAc to the HexB export route and
one ammonium to SLC12A9. Retain aspartate in the lumen. Water and
proton exchange buffered. No assignment to intact glycoproteins.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_slc12a9 import trapped
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_hexb import lumen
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


active = cell.stock(lysosome, "active_aga_sites", U)
substrate = cell.stock(lysosome, "glcnac_asparagine", U)
amine = cell.stock(lysosome, "glcnac_glycosylamine", U)
asp = cell.stock(lysosome, "aspartate", U)
parts: tuple[Component, ...] = (
    GlycoasparagineCleavage(enzyme=active, substrate=substrate, intermediate=amine,
                            aspartate=asp, sugar=lumen, ammonium=trapped),
    synthesis(active, 0.1 * U / T, source="Assume processing and delivery at unit abundance."),
    degradation(active, 0.1 / T, source="Borrow HexB mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, amine: 0 * U, asp: 0 * U}
