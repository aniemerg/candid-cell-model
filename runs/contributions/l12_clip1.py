"""PMC3735891, ordered recruitment of dynactin involving EB1,
EB3 and CLIP-170 in axons. Test EB3 as an alternative recruiter of
the same CLIP-170 cohort. Assume one occupied end-binding dimer
cannot simultaneously recruit TTBK2, a spatial exclusion hypothesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l12_mapre1 as tip
from runs.contributions.l12_mapre3 import eb3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternativeTip(tip.TipCapture):
    source = (
        "Use the EB1 port for EB3 with equal effective 1 T encounter "
        "and residence at unit inputs and abundant lattice. Retain "
        "the same BICD2 handoff approximation. No extra dynein supply."
    )


class EndAccess(Component):
    source = "Match EB1 tip allocation at two unit demands per T."
    linker: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    partition = share(linker, capacity=limit * linker, grant=proportional)
    recruitment = share(end, capacity=limit * end, grant=proportional)


pair = cell.stock(cytosol, "tip_eb3_clip170", U)
loaded = cell.stock(cytosol, "tip_eb3_clip170_dynactin", U)
parts: tuple[Component, ...] = (
    EndAccess(linker=tip.clip, end=eb3).named("clip1_endaccess"),
    AlternativeTip(eb1=eb3, clip=tip.clip, lattice=tip.polymer, pair=pair,
                   scaffold=tip.dynactin, loaded=loaded, motor=tip.dynein,
                   adaptor=tip.bicd2, assembled=tip.active),
)
# Vary CLIP-170 at matched EB inputs and compare TTBK2 recruitment.
# Include both states in EB3 and CLIP-170 totals, loaded in dynactin.
start: dict[Stock, Quantity] = {pair: 0 * U, loaded: 0 * U}
