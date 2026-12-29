"""Low-affinity glucose transport in the finite SGLT1 bath.

Q2M3M2 row 454500, Reactome R-HSA-429567. PII S0024320504009105
reports apparent Km 2.6 mM for alpha-methylglucose in SGLT4-expressing
COS-7 cells. Borrow this proxy for glucose at the illustrative 1 mM/U
of l02_akr1b1. MAR04975 adds mannose. PMID 15607332 confirms
direct uptake and stronger inhibition by mannose than by glucose.
Assume tenfold higher mannose affinity for sensitivity, without
assigning the measured SGLT5 midpoint to SGLT4.

MAR08872. PMID 15607332 also places fructose below glucose
in competition assays. Adopt transport from the reconstruction
and assume half the glucose weight as a sensitivity case. Keep
the measured SGLT5 midpoint separate. Compare KHK substrate at
matched GLUT5 and varying bath mannose. Count fructose alongside
glucose and mannose for sodium recovery.

In an absorptive pulse compare HK1 glucose trapping as mannose
increases. Sum the net transfers of all sugars for Na demand.
Use shared GLUT1-accessible free mannose, leaving hepatic GCK
absent for this epithelial comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_gck import bath as mo, mannose
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_trarg1 import glucose, outside
from runs.contributions.l11_glut5 import fructose, outside as fo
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
    mi: Stock = reads_amount(U)
    mo: Stock = reads_amount(U)
    fi: Stock = reads_amount(U)
    fo: Stock = reads_amount(U)
    weaker = parameter(0.5, nonnegative=True)
    preference = parameter(10, nonnegative=True)
    capacity = turnover * carrier / (
        bath + cyt + 2.6 * U + preference * (mi + mo) + weaker * (fi + fo)
    )
    fru_in = cycle(rate=capacity * na_o * fo * weaker,
                   per_cycle=[move(1, na_o, na_i), move(1, fo, fi)], publish_extent=True)
    fru_out = cycle(rate=capacity * na_i * fi * weaker,
                    per_cycle=[move(1, na_i, na_o), move(1, fi, fo)], publish_extent=True)
    man_in = cycle(rate=capacity * na_o * mo * preference,
                   per_cycle=[move(1, na_o, na_i), move(1, mo, mi)], publish_extent=True)
    man_out = cycle(rate=capacity * na_i * mi * preference,
                    per_cycle=[move(1, na_i, na_o), move(1, mi, mo)], publish_extent=True)
    inward = cycle(rate=capacity * na_o * bath,
                   per_cycle=[move(1, na_o, na_i), move(1, bath, cyt)], publish_extent=True)
    outward = cycle(rate=capacity * na_i * cyt,
                    per_cycle=[move(1, na_i, na_o), move(1, cyt, bath)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc5a9", U)
transport = Sglt4(carrier=carrier, na_o=sodium_out, na_i=sodium_in, bath=outside, cyt=glucose,
                  mo=mo, mi=mannose, fi=fructose, fo=fo)
supply = synthesis(carrier, 0 * U / T, source="Optional pulse without further insertion.")
loss = degradation(carrier, 0.1 / T, source="Assume SGLT1 scenario mean residence of 10 T.")
parts: tuple[Component, ...] = (
    transport, supply, loss, Access(pool=mo).named("external_mannose_access"),
)
# Seed 1 U carrier with outside glucose. Inward minus outward extents
# count net Na and sugar transfer before pump recovery and HK1 trapping.
start: dict[Stock, Quantity] = {carrier: 0 * U}
