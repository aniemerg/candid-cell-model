"""P61278. Select mature extracellular somatostatin-14, separate
from other prosomatostatin products. PMID 35446253 resolves human
SSTR2 bound to SST-14 and Gi. Use the shared membrane Gi2 cohort
as a representative, without claiming isoform selectivity.

At fixed PYY(3-36) compare Y2-dependent nucleotide exchange
and TRPC4 opening across matched SST-14 pulses. Each occupied
receptor retains one peptide while exchanging one GTP for GDP
per switch. Count Gi2 in the shared resting and active states
and competing complexes. No new Gi or hydrolysis pathway.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_spx import SpexinSignal
from runs.contributions.l08_gnai2 import active, resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SomatostatinSignal(SpexinSignal):
    source = (
        "Borrow Y2 effective 1 U half occupancy, 1 T ligand "
        "residence and switch at 1/(U² T). Assume fast Gi2 "
        "encounters, negligible internalization during the pulse."
    )


sst = cell.stock(cytosol, "outside_somatostatin_14", U)
free = cell.stock(cytosol, "surface_sstr2", U)
bound = cell.stock(cytosol, "sst14_sstr2", U)
parts: tuple[Component, ...] = (
    SomatostatinSignal(ligand=sst, receptor=free, complex_=bound, inactive=resting,
                       switched=active, donor=gtp, displaced=gdp),
    Access(pool=free).named("surface_sstr2_access"),
    synthesis(free, 0 * U / T, source="Optional mature surface receptor arrival."),
    degradation(free, 0.05 / T, source="Assume free lifetime of twenty ligand residences."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sst, free, bound)}
