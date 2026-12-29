"""CPX-6153 inferred R2T, PMIDs 29844425 and 31738558.
Structure S0969212618302089 supports TPR2 recruitment of HSP90
and isoform 1 dependence of tight PIH1D1 binding. Select isoform 2
without PIH1D1. Unlike the single-ring PAQ precursor, retain both
hexamers for this optional double-ring cohort. Assume one adaptor
and one accessible HSP90 contact per assembly. No client assigned.
Compare DNAAF1 ring and CDC37 dimer availability. Count six each
RUVBL1/2 in both assembled states, two HSP90AA1 in tether only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_r2tp_hsp90 import Rpap3Tether, empty
from runs.contributions.l12_dnaaf1 import ring
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DoubleRingR2T(Component):
    source = (
        "Assume closed adaptor pulse. Borrow l12_ruvbl encounter "
        "0.25/(U² T) and release 0.5/T with two hexamers returned "
        "per separation. Tether occupancy precludes separation."
    )
    hexamer: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(0.25 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * hexamer * hexamer * adaptor,
                 per_cycle=[spend(2, hexamer), move(1, adaptor, assembled)], publish_extent=True)
    split = cycle(rate=release * assembled,
                  per_cycle=[form(2, hexamer), move(1, assembled, adaptor)])


adaptor, assembled, tether = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_rpap3_isoform_2", "r2t_double_ring", "r2t_hsp90aa1",
))
parts: tuple[Component, ...] = (
    DoubleRingR2T(hexamer=ring, adaptor=adaptor, assembled=assembled),
    Rpap3Tether(ring=assembled, dimer=empty, occupied=tether).named("r2t_tether"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
