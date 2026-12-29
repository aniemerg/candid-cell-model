"""P14678:P54105, PMIDs 18984161 and 11747828. Assume
pICln presents a cytosolic D3-B pair to PRMT5. Track one
representative SmD3 arginine through two transfers. This
additional cohort reaches the existing closure-competent pool
after rapid SMN handoff. Keep pre-existing dimers separate and
allow no repeated methylation. PMC2755859 supports SmB as a
second symmetric dimethylation substrate of PRMT5:MEP50. Model
one site on each chain, assuming D3 first to resolve a fully
modified cohort without implying a required order for all rings. Compare
immature dimer pulses for SmD1 methylation and U1 versus U4
completion. Count one SmB, one D3 and one reserved methylosome
in each bound intermediate. Four SAH per completed pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_prmt5 as writer
from runs.contributions.l06_snrpb import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DimerPresentation(Component):
    source = (
        "Assume 1 T unit encounter, one dimer per methylosome at a "
        "time and processive transfer at SmD1 unit-enzyme scale. "
        "Borrow rapid SAM and SAH exchange from SmD1."
    )
    substrate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    d3_marked: Stock = reads_amount(U)
    b_mono: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    chemistry = parameter(0.25 / (U * T), nonnegative=True)
    reserve = cycle(rate=capture * substrate * enzyme,
                    per_cycle=[move(1, substrate, held), spend(1, enzyme)])
    first = cycle(rate=chemistry * held * donor,
                  per_cycle=[move(1, held, mono), move(1, donor, spent)])
    second = cycle(rate=chemistry * mono * donor,
                   per_cycle=[move(1, mono, d3_marked), move(1, donor, spent)])
    prime_b = cycle(rate=chemistry * d3_marked * donor,
                    per_cycle=[move(1, d3_marked, b_mono), move(1, donor, spent)])
    finish_b = cycle(rate=chemistry * b_mono * donor,
                   per_cycle=[move(1, b_mono, ready), move(1, donor, spent), form(1, enzyme)],
                   publish_extent=True)


substrate, held, mono = (
    cell.stock(cytosol, key, U) for key in ("unmodified_d3_b", "icln_d3_b", "icln_d3_mma_b")
)
d3_marked = cell.stock(cytosol, "icln_d3_sdma_b", U)
b_mono = cell.stock(cytosol, "icln_d3_sdma_b_mma", U)
parts: tuple[Component, ...] = (
    DimerPresentation(substrate=substrate, enzyme=writer.enzyme, held=held, mono=mono,
                      d3_marked=d3_marked, b_mono=b_mono, ready=dimer,
                      donor=writer.pool.sam, spent=writer.pool.sah),
)
start: dict[Stock, Quantity] = {substrate: 0 * U, held: 0 * U, mono: 0 * U, d3_marked: 0 * U, b_mono: 0 * U}

