"""GP-Q8NBW4-0015186. SLC38A9 also carries glutamine out of the lysosome.

PMID 25561175 (Rebsamen et al. 2015, purified human SLC38A9 in liposomes
with the lysosomal orientation, read at PMC4376665): it moves glutamine,
arginine and asparagine, best at pH 5.5-6.5 and only with sodium on the
luminal side. Preloaded glutamine left at 1.7 nmol/mg/min, faster than
uptake but slow for a transporter. Membrane potential had no effect.
That study saw no leucine transport. PMID 29053970 (2017, abstract
read) did report leucine efflux, which l09_ppt1 uses.

The lysosomal glutamine pool of l05_snat7 had SNAT7 as its only exit.
It now also leaves through the shared SLC38A9 pool into the cytosolic
glutamine that feeds QARS1, and it competes with leucine for the
carrier in l09_ppt1 and with the arginine of l09_slc38a9_arg. Carrier tied
up on TM4SF5 or Rag dimers is available to none of the three. At a glutamine pulse vary SLC38A9 and SNAT7 and
compare cytosolic glutamine, charged tRNA-Gln and leucine release.
Lysosomal glutamine starts at zero, so the default cell is unchanged.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l05_snat7 import lumen as stored, sodium
from runs.contributions.l08_zinc import acid
from runs.contributions.l09_ppt1 import carrier, lumen as leucine, lysosomal_arginine as arginine


class GlutamineExport(Component):
    source = (
        "PMID 25561175 for substrate, acid and luminal sodium. The 1.7 "
        "nmol/mg/min efflux is not converted to U/T. Assume 0.25/T per "
        "carrier, a quarter of the leucine turnover in l09_ppt1, to keep "
        "the reported slow rate, with the same 1 U half-response and one "
        "shared site. Sodium and acid are requirements at assumed 0.25 U "
        "and 1 U half-responses. Net sodium movement was not resolved, so "
        "none is charged. Outward direction only."
    )
    carrier: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    rival: Stock = reads_amount(U)
    second_rival: Stock = reads_amount(U)
    sodium: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    turnover = parameter(0.25 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    sodium_half = parameter(0.25 * U, within=(0.001, 1000))
    acid_half = parameter(1 * U, within=(0.001, 1000))
    export = flow(source=stored, target=cytosolic, rate=(
        turnover * carrier * stored / (half + stored + rival + second_rival)
        * sodium / (sodium_half + sodium) * acid / (acid_half + acid)
    ), publish_total=True)


parts: tuple[Component, ...] = (
    GlutamineExport(carrier=carrier, stored=stored, rival=leucine, second_rival=arginine,
                    sodium=sodium, acid=acid,
                    cytosolic=glutamine).named("l09_slc38a9_glutamine_export"),
)
start: dict[Stock, Quantity] = {}
