"""One effective U1 recognition site per nuclear precursor equivalent.

R03 CPX-2392 Description and GO:0005685 (inferred, ECO:0005547) support
using intact nuclear U1 snRNP for early recognition. Huranová et al.,
J Cell Biol 2010, Table II (https://pmc.ncbi.nlm.nih.gov/articles/PMC2953428/)
fit nucleoplasmic FRAP in untreated HeLa cells. U1-70K exchanged rapidly
(koff 1.57/s versus 0.062/s for U2A'). Borrow only the fast, reversible
step. Assume exchange at 4/T versus baseline precursor processing at 1/T.
T has no mapping to seconds. Assume equal capture for both loci and
half occupancy at 1 U free U1 in the absence of maturation.

Occupancy is a subset of existing precursor amount. Rebinding can yield
multiple recognition events per precursor. Transcript.process remains the
only maturation route and samples occupied and vacant precursors equally.
The occupied subset estimates early assembly at a given instant, without
identifying individual messages or inferring productive splicing.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, flow, function, parameter, proportional, reads_amount, share,
)
from runs.contributions import transcription as tx
from runs.nuclear_inventory import cell, nucleus


@function(units_of="precursor")
def vacant(precursor: Quantity, occupied: Quantity) -> Quantity:
    # Keep trial steps near the occupancy boundary nonnegative.
    return precursor - occupied if precursor.value > occupied.value else 0 * U


class U1Access(Component):
    source = "Synthetic search capacity shared across precursor cohorts."
    free: Stock = reads_amount(U)
    ceiling = parameter(8 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)


free_u1 = cell.stock(nucleus, "free_u1_snrnp", U)
actb_u1 = cell.stock(nucleus, "actb_u1_snrnp", U)
aldh2_u1 = cell.stock(nucleus, "aldh2_u1_snrnp", U)


def recognition(name: str, gene: tx.Transcript, bound: Stock) -> Component:
    # Use this locus's actual maturation parameter, including any overrides.
    class Recognition(Component):
        source = "CPX-2392 Description. Release on exchange or when the precursor leaves."
        free: Stock = reads_amount(U)
        precursor: Stock = reads_amount(U)
        occupied: Stock = reads_amount(U)
        capture = parameter(4 / (U * T), nonnegative=True)
        exchange = parameter(4 / T, nonnegative=True)
        recognize = flow(
            source=free, target=occupied,
            rate=capture * free * vacant.of(precursor, occupied), publish_total=True,
        )
        release = flow(
            source=occupied, target=free,
            rate=(exchange + gene.maturation) * occupied, publish_total=True,
        )

    return Recognition(free=free_u1, precursor=gene.precursor, occupied=bound).named(name)


actb = recognition("actb_u1", tx.actb, actb_u1)
aldh2 = recognition("aldh2_u1", tx.aldh2, aldh2_u1)
parts: tuple[Component, ...] = (U1Access(free=free_u1), actb, aldh2)
# Preassembled starting cohort. l04_prmt5 supplies additional U1 from SmD1.
start: dict[Stock, Quantity] = {free_u1: 1 * U, actb_u1: 0 * U, aldh2_u1: 0 * U}
