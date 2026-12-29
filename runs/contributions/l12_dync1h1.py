"""Q14204. Human cytoplasmic dynein reconstitution PMC3529016
supports a two-heavy-chain motor with intermediate, light intermediate
and three light chain classes. Select DYNC1LI1 in place of LIC2 as
an isoform assumption. Count each accessory set as two intermediate
chains plus one dimer each of Tctex, Roadblock and LC8. These sets
exclude AMBRA1 anchors, axonemal dyneins and ciliary dynein-2.

Substitute unassembled material for part of l11_dynactin.dynein.
Compare BICD2 cargo arrival and LIS1 recruitment at equal heavy chain
with varying LIC1. Count one of each in a half, two of each per
completed motor, including cargo-bound forms. Treat folded chains as
stable during assembly. Hepatocyte copies and hours do not determine
free subunit U or this brief interval in T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dynactin import dynein
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotorAssembly(Component):
    source = (
        "Assume LIC stabilization before completion with the remaining "
        "subunits. Borrow 1 T unit encounters and 2 T escape from "
        "kinesin-2 assembly. Use identical half-pair symmetry."
    )
    heavy: Stock = reads_amount(U)
    lic: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(half, capacity=limit * half, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    finish = parameter(1 / (U * U * T), nonnegative=True)
    pair = cycle(rate=capture * heavy * lic,
                 per_cycle=[move(1, heavy, half), spend(1, lic)])
    detach = cycle(rate=escape * half,
                   per_cycle=[move(1, half, heavy), form(1, lic)])
    assemble = cycle(rate=finish * half * half * partners / 2,
                     per_cycle=[spend(2, half), spend(1, partners), form(1, motor)],
                     publish_extent=True)


heavy, lic, half, partners = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "folded_dync1h1", "available_dync1li1", "dync1h1_lic1", "dynein1_ic_light_chain_sets",
    )
)
parts: tuple[Component, ...] = (
    MotorAssembly(heavy=heavy, lic=lic, half=half, partners=partners, motor=dynein),
    # One policy each for heavy chain and accessory sets. l12_dync1li2
    # draws on both for the LIC2 motor cohort.
    Access(pool=heavy).named("folded_dync1h1_access"),
    Access(pool=partners).named("dynein1_accessory_set_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
