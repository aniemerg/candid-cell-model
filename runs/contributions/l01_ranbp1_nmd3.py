"""Soluble RanBP1 disassembly of the arrived CRM1 cargo cohort.

PMID 20485264 supports allosteric export cargo release by RanBP1.
Apply the conserved mechanism to the unescorted human NMD3-pre60S
pulse at the cytosolic pore face. No inference from cadherin screens.
Use the soluble RanBP1–RanGTP intermediate before GAP recruitment,
without allocating a pore-bound RanBP2 site or extra GTP.

At fixed pore supply vary available RanBP1 and compare NUP214
occupancy, LSG1 input and XPOT recovery. Each arrived particle
passes intact with NMD3. Count one XPO1 returned and one GTP-loaded
Ran with RanBP1 until existing hydrolysis releases phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_nmd3 import arrived, ddx, pore
from runs.contributions.l08_ranbp1 import bp, pair


class SolubleRelease(Component):
    source = (
        "Assume 1 T release at unit RanBP1 as in XPO4. Fold rapid "
        "CRM1 dissociation and nuclear return into handoff. Ignore "
        "cargo-specific affinity and additional export factors."
    )
    particle: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    release = parameter(1 / (U * T), nonnegative=True)
    strip = cycle(rate=release * particle * factor,
                  per_cycle=[move(1, particle, delivered), form(1, receptor),
                             move(1, factor, captured)], publish_extent=True)


parts: tuple[Component, ...] = (
    SolubleRelease(particle=arrived, receptor=pore.xpo1, delivered=ddx.release.particle,
                   factor=bp, captured=pair).named("ranbp1_nmd3"),
)
start: dict[Stock, Quantity] = {}
