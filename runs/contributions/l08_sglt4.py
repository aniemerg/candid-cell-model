"""Low-affinity glucose transport in the finite SGLT1 bath.

Q2M3M2 row 454500, Reactome R-HSA-429567. PII S0024320504009105
reports apparent Km 2.6 mM for alpha-methylglucose in SGLT4-expressing
COS-7 cells. Borrow this proxy for glucose at the illustrative 1 mM/U
of l02_akr1b1. Assume no competing mannose or other substrates.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_trarg1 import glucose, outside
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sglt4(Component):
    source = (
        "Assume one sodium per sugar because coupling number is unresolved "
        "here. Equal volumes, zero voltage. Common saturating denominator "
        "makes unallocated net flux vanish at equal Na-sugar activity products. "
        "At reference 3 U sodium, choose 0.45 U/T maximal inward flux per "
        "1 U carrier to match SGLT1 demand at unit glucose before saturation."
    )
    carrier: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    turnover = parameter(0.15 / (U * T), nonnegative=True)
    capacity = turnover * carrier
    inward = cycle(rate=capacity * na_o * bath / (2.6 * U + bath + cyt),
                   per_cycle=[move(1, na_o, na_i), move(1, bath, cyt)], publish_extent=True)
    outward = cycle(rate=capacity * na_i * cyt / (2.6 * U + bath + cyt),
                    per_cycle=[move(1, na_i, na_o), move(1, cyt, bath)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc5a9", U)
transport = Sglt4(carrier=carrier, na_o=sodium_out, na_i=sodium_in, bath=outside, cyt=glucose)
supply = synthesis(carrier, 0 * U / T, source="Optional pulse without further insertion.")
loss = degradation(carrier, 0.1 / T, source="Assume SGLT1 scenario mean residence of 10 T.")
parts: tuple[Component, ...] = (transport, supply, loss)
# Seed 1 U carrier with outside glucose. Inward minus outward extents
# count net Na and sugar transfer before pump recovery and HK1 trapping.
start: dict[Stock, Quantity] = {carrier: 0 * U}
