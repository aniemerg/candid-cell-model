"""MAR02603, SLC25A20 exchange (PMC8066319). Consider the
mitochondrial fraction of a C12-carnitine pulse only. PMID 23850792
supports an alternative peroxisomal contribution, excluded here.
Assume CPT2 can transfer C12 reversibly by analogy to C16. Use
l03_cpt2_reverse and l03_slc25a20 enzyme turnover unchanged.

At fixed cytosolic ester compare l03_long_chain C12 oxidation with
and without initial matrix carnitine. Count C12 in both esters and
the matrix CoA thioester before oxidation. Free plus esterified
carnitine and free plus acylated matrix CoA are conserved here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import carrier, carnitine, inner, cpt2, coa
from runs.contributions.l03_long_chain import c12
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class AcylPassage(Component):
    source = (
        "Mirror dilute l03_bbox1 coefficients and assume symmetric exchange, "
        "equal effective volumes and fast outer membrane transit. Restrict "
        "to low total ester load since chain competition is implicit only "
        "through matrix CoA and carnitine supplies."
    )
    channel: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    ec: Stock = reads_amount(U)
    em: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    transport = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    entry = cycle(rate=transport * channel * ec * inner,
                  per_cycle=[move(1, ec, em), move(1, inner, outer)], publish_extent=True)
    exit_ester = cycle(rate=transport * channel * em * outer,
                       per_cycle=[move(1, em, ec), move(1, outer, inner)], publish_extent=True)
    unload = cycle(rate=transfer * enzyme * em * free,
                   per_cycle=[move(1, em, inner), move(1, free, acyl)], publish_extent=True)
    load = cycle(rate=transfer * enzyme * inner * acyl,
                 per_cycle=[move(1, inner, em), move(1, acyl, free)], publish_extent=True)


ester_c = cell.stock(cytosol, "dodecanoylcarnitine", U)
ester_m = cell.stock(matrix, "dodecanoylcarnitine", U)
route = AcylPassage(channel=carrier, enzyme=cpt2, outer=carnitine, inner=inner,
                    ec=ester_c, em=ester_m, free=coa, acyl=c12)
parts: tuple[Component, ...] = (route, Access(pool=c12).named("matrix_dodecanoyl_coa_access"))
start: dict[Stock, Quantity] = {ester_c: 0 * U, ester_m: 0 * U}
