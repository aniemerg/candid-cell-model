"""Resolve Human-GEM MAR07737 glycine export through the inhibitory vesicle.

At matched VGAT loading compare bath glycine, GlyT2 uptake and GAT1
recovery with and without ready SYT1. Each lost cargo unit appears in
its own bath until bound or recaptured. No fixed GABA:glycine ratio.
VGAT already spends lumen protons, with ATP charged by VesicleRecovery
(3 per 10 equivalents, close to the lumped 1 per 3 in the model).
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l03_grin1 import glycine
from runs.contributions.l08_taut import outside
from runs.contributions.l11_ston2 import ready, assembled
from runs.contributions.l11_vgat import loaded_gaba, loaded_gly


class InhibitoryRelease(Component):
    source = (
        "Jonas et al., Science 1998, spinal mixed inhibitory synapses, "
        "doi:10.1126/science.281.5375.419. Borrow co-release qualitatively. "
        "Assume well mixed inhibitory cargo over 1 U of vesicle sites. "
        "Use l11_ston2.SensorFusion encounter law divided by this amount "
        "as the fractional emptying hazard. SensorFusion alone moves "
        "sensor and SNAREs. Instant discharge and pore closure implicit."
    )
    sensor: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    gaba: Stock = reads_amount(U)
    external_gly: Stock = reads_amount(U)
    external_gaba: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    sites = parameter(1 * U, within=(0.001, 1000))
    _hazard = encounter * sensor * trans * signal / (1 * U + signal) / sites
    release_gly = flow(source=gly, target=external_gly, rate=_hazard * gly, publish_total=True)
    release_gaba = flow(source=gaba, target=external_gaba, rate=_hazard * gaba, publish_total=True)


parts: tuple[Component, ...] = (
    InhibitoryRelease(sensor=ready, trans=assembled, signal=calcium,
                      gly=loaded_gly, gaba=loaded_gaba, external_gly=glycine, external_gaba=outside),
)
start: dict[Stock, Quantity] = {}
