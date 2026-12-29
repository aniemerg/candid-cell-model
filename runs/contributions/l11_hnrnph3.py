"""Conditional test of a family analogy on an added nuclear precursor pulse.

Compare ACTB and ALDH2 U1 recognition with capture disabled at fixed RNA
and H3. Add engaged to U1 totals. Coated + engaged counts sequestered H3
and the corresponding RNA. Follow one encounter per RNA through release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_u1 import free_u1
from runs.nuclear_inventory import cell, nucleus


class H3Residence(Component):
    source = (
        "R03 P31942 238566-7 RNA binding, 238576 splicing. PMID 8999868 "
        "links human 2H9 to in vitro splicing. PMC2670124 reports U1 "
        "recruitment by related H/F proteins on a PLP precursor. Test "
        "that analogy only on an optional H3-responsive RNA cohort. "
        "H3-specific U1 recruitment is hypothetical. Assume stable H3, "
        "one site per precursor, 1 T coating at unit H3 and borrow U1 "
        "recognition rate and 4/T exchange plus 1/T exit from l04_u1."
    )
    h3: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    u1: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    passed: Stock = reads_amount(U)
    coating = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(4 / (U * T), nonnegative=True)
    exit_rate = parameter(5 / T, nonnegative=True)
    coat = cycle(rate=coating * h3 * rna,
                 per_cycle=[move(1, rna, coated), spend(1, h3)])
    recruit = cycle(rate=capture * coated * u1,
                    per_cycle=[move(1, coated, engaged), spend(1, u1)])
    recycle = cycle(rate=exit_rate * engaged,
                    per_cycle=[move(1, engaged, passed), form(1, u1), form(1, h3)],
                    publish_extent=True)


h3 = cell.stock(nucleus, "free_hnrnph3", U)
rna = cell.stock(nucleus, "hnrnph3_responsive_rna", U)
coated = cell.stock(nucleus, "hnrnph3_rna", U)
engaged = cell.stock(nucleus, "hnrnph3_rna_with_u1", U)
passed = cell.stock(nucleus, "hnrnph3_rna_after_recognition", U)
route = H3Residence(h3=h3, rna=rna, coated=coated, u1=free_u1, engaged=engaged, passed=passed)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {h3: 1 * U, rna: 0 * U, coated: 0 * U, engaged: 0 * U, passed: 0 * U}
