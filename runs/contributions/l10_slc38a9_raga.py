"""Arginine-bound SLC38A9 loads RagA with GTP and then lets go.

Reactome R-HSA-9640168 with its preceding event R-HSA-9640167,
lysosomal membrane. PMID 30181260, purified proteins: upon arginine
binding SLC38A9 converts RagA from the GDP to the GTP state, RagA
with GTP binds SLC38A9 poorly, so SLC38A9 leaves after exchange and
one SLC38A9 can serve many RagA. Ragulator acts on RagC separately,
which l08_ragulator_ragc already carries.

The cell had only spontaneous reload of RagA/B, 0.4/T in l06_gator.
Add the catalyzed route as a held complex, since the dissociation
needs one. Arginine-bound carrier takes a GDP heterodimer, exchange
happens in the complex and the departure gives RagA/B-GTP and free
carrier.

Depleted pool. The SLC38A9 and Rag complex, and before it RagA/B-GDP
that GATOR1 made and that RNF152 also captures. Released material.
The carrier returns to the lysosomal SLC38A9 pool, where it can take
another GDP heterodimer, carry leucine out for l09_ppt1 or join
TM4SF5. RagA/B-GTP joins the pool that recruits mTORC1 through the
RagC gate of l11_rragc and that GATOR1 and DEPDC5 act on. While
held, a carrier is withheld from leucine recovery.

Lysosomal arginine starts at zero, so the default Rag balance is
unchanged. Supply lumenal arginine at fixed GATOR1 and compare
RagA/B-GTP, surface mTORC1 and lysosomal leucine release with and
without the carrier. One heterodimer and one carrier per complex.
Implemented from the equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_gator import gdp as rag_gdp, gtp as rag_gtp
from runs.contributions.l09_ppt1 import carrier
from runs.contributions.l09_tm4sf5 import lumen as arginine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CarrierExchange(Component):
    source = (
        "PMID 30181260. Direction and the poor binding of RagA-GTP are "
        "measured with purified proteins. No rate is transferred. Assume "
        "1/(U T) capture of a GDP heterodimer by arginine-bound carrier, "
        "0.5/T unproductive escape and 1/T exchange with immediate "
        "departure, so most captures are productive. Arginine is read in "
        "the lumen and not consumed. Assume half response at 1 U "
        "lumenal arginine. The transport Km of SLC38A9 is not converted "
        "to a sensing affinity, as in l09_tm4sf5. Free GDP and GTP stay "
        "buffered for this cohort, as its owner set them. In the cell "
        "one GDP leaves and one GTP binds per event. Ragulator tethering "
        "and the V-ATPase members of the Reactome complex are not read."
    )
    carrier: Stock = reads_amount(U)
    arginine: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=binding * carrier * resting * arginine / (half + arginine),
                   per_cycle=[move(1, resting, held), spend(1, carrier)])
    abort = cycle(rate=escape * held, per_cycle=[move(1, held, resting), form(1, carrier)])
    depart = cycle(rate=exchange * held, per_cycle=[move(1, held, loaded), form(1, carrier)],
                   publish_extent=True)


# Cytosol stands for the cytoplasmic face of the lysosome, as in l06_gator.
held = cell.stock(cytosol, "slc38a9_arg_rag_ab_gdp", U)
# The carrier keeps its sharing policy in l09_tm4sf5 and RagA/B-GDP in l09_raga.
parts: tuple[Component, ...] = (
    CarrierExchange(carrier=carrier, arginine=arginine, resting=rag_gdp, held=held,
                    loaded=rag_gtp).named("l10_slc38a9_raga_exchange"),
    Access(pool=held).named("l10_slc38a9_rag_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
