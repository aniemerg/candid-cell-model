"""Reactome R-HSA-8944255 and PMID 3082888. Select assembly-ready
COL7A1 chains. Three chains yield one folded protomer, two exported
protomers can supply one antiparallel dimer and one laminin contact.

PMID 26422332 describes TANGO1 and COPII in procollagen VII export.
Hold exit-site organization fixed in the effective coat rate. Borrow
optional HSP47-assisted sorting kinetics from the I/III model, with
one representative chaperone per held cargo and release at handoff.
Vary COL7A1 supply at fixed type III cargo to follow competition for
free HSP47 and coat. Count a held trimer once in each relevant pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_col7_alignment import trimer
from runs.contributions.l02_hsp47 import TripleHelixSorting, active
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeVIIAssembly(ProcollagenHomotrimer):
    source = "R-HSA-8944255. Assume type III association, 1 U/T at 3 U chains, including folding."


class TypeVIISecretion(Component):
    source = "Borrow type III 2 T mean transit from Golgi to extracellular space."
    cargo: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    deliver = flow(source=cargo, target=secreted, rate=transit * cargo, publish_total=True)


chain, folded, held, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, "procollagen_vii_" + label, U)
    for label in ("er_chain", "er_trimer", "hsp47_bound", "loaded", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    TypeVIIAssembly(chain=chain, trimer=folded),
    TripleHelixSorting(free=active, folded=folded, held=held,
                       coat=free, loaded=loaded).named("hsp47_vii"),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_vii_export"),
    TypeVIISecretion(cargo=golgi, secreted=trimer),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
