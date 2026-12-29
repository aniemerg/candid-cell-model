"""Post-disassembly TNPO1 capture of soluble Nup107-160.

Reactome R-HSA-9615937, Lau et al. 2009 and Bernis et al. 2014.
Use the transportin alternative to match l08_ran_nup. Assume the
mobile receptor cohort accessible to this cargo in mitosis, with
no KIF17 pulse. At equal Y and Ran supplies vary free TNPO1, then
compare cytosolic Ran-GTP remaining for membrane recruitment. Count
masked once in each of receptor and Y inventories.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ran_nup import accessible, masked
from runs.contributions.l08_tnpo1 import tnpo1


class TransportinMasking(Component):
    source = (
        "Assume 1:1 sequestration on the KIF17 binding scale and no "
        "spontaneous dissociation before Ran binding. Allow two unit "
        "cargo encounters per T before allocating free receptor."
    )
    receptor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(receptor, capacity=ceiling * receptor, grant=proportional)
    bind = cycle(rate=association * receptor * available,
                 per_cycle=[spend(1, receptor), move(1, available, complexed)],
                 publish_extent=True)


binding = TransportinMasking(receptor=tnpo1, available=accessible, complexed=masked)
parts: tuple[Component, ...] = (binding,)
start: dict[Stock, Quantity] = {}
