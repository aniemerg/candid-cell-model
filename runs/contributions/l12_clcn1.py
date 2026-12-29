"""P35523, RHEA:29823, PMID 16027167. Use an optional skeletal
muscle sarcolemmal ClC-1 cohort. Track conductive dimer equivalents
at fixed voltage, with both pores and common gating absorbed in the
effective open amount. No prediction of voltage, excitation or force.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleConductance(Component):
    source = (
        "Assume equal reference volumes and cytosol negative by one "
        "thermal voltage. For chloride the outward/inward coefficient "
        "ratio is exp(1), rounded to 2.72. Use BEST1 0.2/(U T) for the "
        "favored direction. Fixed voltage and metabolic state determine "
        "the supplied open cohort. No direct ATP cost or chloride source."
    )
    channels: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    outward_bias = parameter(2.72, within=(0.01, 100))
    permeability = parameter(0.2 / (U * T), nonnegative=True)
    efflux = flow(source=inside, target=outside, rate=permeability * channels * inside,
                  publish_total=True)
    influx = flow(source=outside, target=inside, rate=permeability * channels * outside / outward_bias,
                  publish_total=True)


channels = cell.stock(cytosol, "sarcolemmal_open_clcn1", U)
transport = MuscleConductance(channels=channels, inside=chloride_in, outside=chloride_out)
parts: tuple[Component, ...] = (
    transport,
    synthesis(channels, 0 * U / T, source="Optional conductive channel pulse."),
    degradation(channels, 0.05 / T, source="Assume 20 T mean conductive residence."),
)
# Compare shared chloride and osmotic readouts at fixed combined chloride.
start: dict[Stock, Quantity] = {channels: 0 * U}
