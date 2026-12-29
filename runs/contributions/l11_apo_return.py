"""Replace first.recycling in l01_tfr2 by zero and set route.transit
to (4/3)/T for a mean-matched comparison against the lumped 1 T route.
Follow receptor recapture and cumulative iron uptake. Count the exposed
intermediate in surface TFRC and total transferrin. It carries no iron.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_tfr2 import returning1, tfrc, apo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApoArrival(Component):
    source = (
        "R-HSA-917814 PMIDs 6309857 and 6141558 endosomal return. "
        "PMID 6309781 HepG2, pH 7 and 37 C, apo dissociation half-time "
        "17 seconds. Preserve faster release without equating T with "
        "seconds. Assume 0.75 T endosome-to-surface and 0.25 T neutral "
        "release means. Count TFRC as binding sites as in l01_tfr2, "
        "two equivalent sites per dimer without obligate co-occupancy. "
        "Resolved branch off by default to avoid doubling basal traffic."
    )
    endosomal: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    transit = parameter(0 / T, nonnegative=True)
    dissociation = parameter(4 / T, nonnegative=True)
    present = flow(source=endosomal, target=exposed, rate=transit * endosomal, publish_total=True)
    release = cycle(rate=dissociation * exposed, per_cycle=[move(1, exposed, free), form(1, apo)],
                    publish_extent=True)


exposed = cell.stock(cytosol, "surface_tfrc_apo", U)
route = ApoArrival(endosomal=returning1, exposed=exposed, free=tfrc, apo=apo)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {exposed: 0 * U}
