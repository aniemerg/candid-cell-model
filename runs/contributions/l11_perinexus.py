"""At equal Cx43 delivery compare annular junction uptake and
junctional actin linkage across TJP1 inputs. Count each retained
complex as six local Cx43 monomers and one TJP1. Only the downstream
l09_annular pairing step consumes a neighboring hemichannel.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_tjp1 import mobile
from runs.contributions.l11_gja1 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConnexonRetention(Component):
    source = (
        "Reactome R-HSA-190790. PMID 21411628 Cx43 and ZO-1 binding "
        "around plaques limits connexon incorporation in contacting "
        "cells. Select one effective scaffold per undocked hexamer. "
        "Assume the exchangeable ZO-1 population also supports actin "
        "linkage and the retained fraction must first dissociate for "
        "plaque entry. Match TJP1 1 T unit docking and 2 T residence. "
        "Share both inputs above two pools/T. No plaque size inferred."
    )
    connexon: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    channel_access = share(connexon, capacity=limit * connexon, grant=proportional)
    scaffold_access = share(scaffold, capacity=limit * scaffold, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=binding * connexon * scaffold,
                    per_cycle=[move(1, connexon, retained), spend(1, scaffold)], publish_extent=True)
    leave = cycle(rate=release * retained, per_cycle=[move(1, retained, connexon), form(1, scaffold)])


retained = cell.stock(cytosol, "perinexal_cx43_tjp1", U)
parts: tuple[Component, ...] = (ConnexonRetention(connexon=surface, scaffold=mobile, retained=retained),)
start: dict[Stock, Quantity] = {retained: 0 * U}
