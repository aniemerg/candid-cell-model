"""Endocytosed LDL reaches the lysosome, where LIPA can open its esters.

R-HSA-8876366 (Reactome release 99, LDL clearance): LDL translocates from
the endosome lumen to the lysosome lumen, with APOB as input and output,
citing PMID 221835 (Goldstein, Brown and colleagues' early fibroblast work
on the lysosomal fate of the particle).

l02_galnt11 leaves internalized native LDL in an endosomal pool that several
receptor routes read and none empties, and l11_msr1 holds the lysosomal LIPA
with a cholesteryl oleate pool that only the oxidized-LDL scavenger route
fills. Join them: the endosomal particle moves to a lysosomal particle pool
and its core ester joins the LIPA substrate pool, one tracer ester per
particle, as the two files already count sterol in tracer equivalents.

So LDLR-mediated uptake now feeds the same lysosomal hydrolysis, free
cholesterol and NPC2-NPC1 handoff as the scavenger route, and from there the
late endosome contact pool and the ER. Nothing arrives until LDL is supplied,
so the default cell is unchanged.

One ester equivalent per particle is a tracer convention, not a composition:
a real particle carries hundreds, and the apoB protein that Reactome tracks
through this step is left in the particle rather than counted apart.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_galnt11 import delivered
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_msr1 import ester
from runs.nuclear_inventory import cell


class ParticleDelivery(Component):
    source = (
        "R-HSA-8876366, direction only, with no rate in the cited work. "
        "Assume a first-order transfer over 1 T, the transit scale this cell "
        "uses for endosome-to-lysosome steps, and no return. The ester is "
        "released into the LIPA pool as the particle arrives, which lumps "
        "the particle's disassembly into the same step."
    )
    endosomal: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    transfer = parameter(1 / T, nonnegative=True)
    deliver = cycle(rate=transfer * endosomal,
                    per_cycle=[move(1, endosomal, lumen), form(1, ester)], publish_extent=True)


lumen = cell.stock(lysosome, "lysosomal_native_ldl", U)
# The endosomal particles keep their declaration, start and policy in
# l02_galnt11, and the ester pool its own in l11_msr1.
parts: tuple[Component, ...] = (
    ParticleDelivery(endosomal=delivered, lumen=lumen, ester=ester).named("l09_ldl_lysosomal_delivery"),
    Access(pool=lumen).named("l09_lysosomal_native_ldl_access"),
)
# Each delivered particle is counted once in the lysosomal pool and leaves
# one tracer ester for LIPA, which l11_msr1 follows to free cholesterol.
start: dict[Stock, Quantity] = {lumen: 0 * U}
