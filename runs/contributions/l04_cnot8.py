"""Q9UFF9. Nucleic Acids Res 50:4414 (2022), Fig 7, supports a
Tob1/Pabpc1-associated Cnot8 route for Tbx3 decay in mouse pluripotent
cells. Transfer to a conditional human TBX3 pulse. Count one effective
PABPC1 unit on the supplied message, released with tail shortening.
Omit decay of the remaining body. Compare matched ALDH2 with and
without added TOB1 and coated substrate for SMG7 access and late
ALDH2 shortening. No simultaneous neuronal identity required.

Reuse active POP2, its supply, loss and allocation. Count pair and
committed in TOB1 and POP2 totals, coated and committed toward PABPC1
until release. Like CNOT7 assume 80 to 12 A, returning 68 AMP with
buffered water. Equal rates for both CAF1 paralogs are hypothetical.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_tob1 as basal
from runs.contributions.l10_smg7 import pop2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TobPop2(basal.TargetedShortening):
    source = "The adaptor port returns PABPC1 with the inactive TBX3 body and intact TOB1:CNOT8."


pair, committed, coated, released, inactive = (
    cell.stock(cytosol, name, U) for name in (
        "tob1_cnot8", "tob1_cnot8_pabpc1_tbx3", "pabpc1_tbx3", "pabpc1_from_tbx3", "tbx3_short_tail",
    )
)
parts: tuple[Component, ...] = (
    basal.Access(pool=basal.tob1).named("tob1_access"),
    basal.Access(pool=pair).named("tob1_pop2_access"),
    basal.cargo.CapPartner(cap=basal.tob1, partner=pop2, occupied=pair).named("tob1_pop2_capture"),
    TobPop2(occupied=coated, repressor=released, pair=pair, committed=committed,
            inactive=inactive, nucleotide=basal.amp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, committed, coated, released, inactive)}
