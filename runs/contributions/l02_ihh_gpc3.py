"""PMID 23665349 mouse liver GPC3-IHH association. Transfer
GPC3-Hedgehog endocytosis via LRP1 (PMID 22467855) to a human
coexpressing patch with accessible doubly lipidated IHH. Limit
the comparison to one ligand per mobile GPC3. This approximates
partition by patch, without inferring a common WNT binding face.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_gpc3 import free, LigandRetention
from runs.contributions.l11_ihh import surface
from runs.contributions.l11_a1m import receptor, lysosome
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlypicanUptake(Component):
    source = (
        "Borrow decorin 0.5/(U T) encounter and 1 T LRP1 return. "
        "Stop at lysosomal delivery without lipid salvage."
    )
    complexed: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    destination: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=capture * complexed * carrier,
                 per_cycle=[move(1, complexed, held), spend(1, carrier)])
    enter = cycle(rate=transit * held,
                  per_cycle=[move(1, held, destination), form(1, carrier)], publish_extent=True)


bound = cell.stock(cytosol, "surface_gpc3_ihh", U)
held = cell.stock(cytosol, "lrp1_gpc3_ihh", U)
inside = cell.stock(lysosome, "internal_gpc3_ihh", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("gpc3_ligand_access"),
    Access(pool=bound).named("gpc3_ihh_access"),
    LigandRetention(sites=free, ligand=surface, occupied=bound).named("gpc3_ihh"),
    GlypicanUptake(complexed=bound, carrier=receptor, held=held, destination=inside),
)
# Match WNT encounter and release. Compare WNT retention with
# equal GPC3 and changing IHH. Bound, held and inside each carry
# one GPC3, IHH N fragment, cholesterol and palmitoyl group.
start: dict[Stock, Quantity] = {s: 0 * U for s in (bound, held, inside)}
