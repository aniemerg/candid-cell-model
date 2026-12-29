"""Compete with TNPO1 displacement for postmitotic Ran-GTP.

Reactome R-HSA-9624876 explicitly assigns two precursor vesicles to
one Ran-GTP. PMID 11231159 supports recruitment in a human cell-free
system, without establishing a direct binding interface or stoichiometry
in intact cells. One l08_ran_fusion membrane unit represents a pair here.
Conserve precursor + 2*(recruited + fused). Compare equal Ran and masked
Y-complex pulses with varying precursor and follow Y release and fusion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ran_fusion import vesicles
from runs.contributions.l08_ran_nup import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RanVesiclePairing(Component):
    source = (
        "Assume permissive chromatin sites and effective pair encounters "
        "proportional to squared precursor abundance. Match the TNPO1 "
        "displacement rate at unit inputs and allow both unit requests "
        "before proportional Ran allocation."
    )
    ran: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    pairing = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(ran, capacity=ceiling * ran, grant=proportional)
    recruit = cycle(
        rate=pairing * ran * precursor * precursor,
        per_cycle=[spend(1, ran), spend(2, precursor), form(1, recruited)],
        publish_extent=True,
    )


precursor = cell.stock(cytosol, "ne_precursor_vesicles", U)
route = RanVesiclePairing(ran=gtp, precursor=precursor, recruited=vesicles)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {precursor: 0 * U}
