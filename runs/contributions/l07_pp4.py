"""Partition nuclear PPP4C and follow a pulse of active phospho-HDAC3.

CPX-156 roster and ECO:0000353 support PPP4C:PPP4R2 association, with
unknown multiplicities. PMC2662017 describes distinct PP4 assemblies.
PMC1074320 found PPP4R1 and PPP4C associated with HDAC3 and linked
Ser424 phosphorylation to activity. Assign dephosphorylation to the
R1 pool only. Reversible transfer to R2 assumes exclusive allocation
and buffered R1. It does not assign HDAC3 as an R2 substrate.

Compare 0 and 1 U added R2 with 0.1 U of active HDAC3-SMRT in both.
Reference has no such pulses. Treat the two HDAC3 states and R2 as closed
cohorts over one interval, with no rephosphorylation. Nuclear PPP4C
replacement occurs via the R1 state only. One effective unit per complex.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs import protein_turnover as pt
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class Pp4Partition(Component):
    source = "CPX-156. Assume 1 T unit-input capture, 2 T residence and 2/T access."
    r1: Stock = reads_amount(U)
    r2: Stock = reads_amount(U)
    complex_r2: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(r1, capacity=ceiling * r1, grant=proportional)
    capture = cycle(
        rate=association * r1 * r2,
        per_cycle=[spend(1, r1), spend(1, r2), form(1, complex_r2)],
    )
    return_core = cycle(
        rate=release * complex_r2,
        per_cycle=[spend(1, complex_r2), form(1, r1), form(1, r2)],
    )


class Hdac3Pulse(Component):
    source = (
        "PMC1074320. Assume dephosphorylation competes with R2 binding at "
        "unit inputs and fully removes the phosphorylation-dependent activity. "
        "doi:10.7554/eLife.57663 H3K27ac on 100 nM nucleosomes, HDAC3-SMRT "
        "vs NuRD V/E 0.039 vs 0.0077 per minute. Borrow only their ratio "
        "relative to the synthetic NuRD rate. Water and acetate are implicit."
    )
    phosphatase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    dephosphorylated: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    removal = parameter(1 / (U * T), nonnegative=True)
    activity = parameter((0.4 * 0.039 / 0.0077) / (U * T), nonnegative=True)
    reset = cycle(
        rate=removal * phosphatase * active,
        per_cycle=[spend(1, active), form(1, dephosphorylated), form(1, phosphate)],
    )
    erase = flow(
        source=substrate, target=product, rate=activity * active * substrate, publish_total=True,
    )


r1_pool = cell.stock(nucleus, "ppp4c_r1_assigned", U)
r2 = cell.stock(nucleus, "ppp4r2_free", U)
r2_pool = cell.stock(nucleus, "ppp4c_r2_assigned", U)
hdac3_p = cell.stock(nucleus, "smrt_hdac3_s424p", U)
hdac3 = cell.stock(nucleus, "smrt_hdac3_dephosphorylated", U)
released = cell.stock(nucleus, "hdac3_released_phosphate", U)
start: dict[Stock, Quantity] = {
    r1_pool: 1 * U, r2: 0 * U, r2_pool: 0 * U, hdac3_p: 0 * U, hdac3: 0 * U, released: 0 * U,
}
allocation = Pp4Partition(r1=r1_pool, r2=r2, complex_r2=r2_pool)
pulse = Hdac3Pulse(
    phosphatase=r1_pool, active=hdac3_p, dephosphorylated=hdac3, phosphate=released,
    substrate=acetylated, product=unmarked,
)
parts: tuple[Component, ...] = (
    allocation, pulse,
    pt.synthesis(r1_pool, 0.05 * U / T, source="Assume assembly balances basal loss."),
    pt.degradation(r1_pool, 0.05 / T, source="Assume a 20 T active lifetime in R1."),
)
