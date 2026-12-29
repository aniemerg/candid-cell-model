"""Q8NET8 RHEA:29671. Human TRPV3 currents in PMID 12077604
show hysteresis and sensitization with repeated warming over 22–40 °C.
Represent this history with a sensitized closed state after opening.
Stimulus denotes effective warmth in the physiological range. No °C
calibration or lysosomal flux inferred from the surface assay.

Compare equal naive and previously active closed cohorts at fixed
stimulus. Track PMCA and Na/K pump demand. Each passive ion transfer
conserves bath plus internal inventory, with independent permeation.
Count four chains per closed, sensitized or open channel and two per
pair. The optional surface pulse is closed to protein turnover.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_trpv1 import Trpv1Pulse, bath, calcium, sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Trpv3Pulse(Trpv1Pulse):
    source = (
        "Use TRPV1 assembly, initial gating and transfer scales as proxies. "
        "Assume a twofold reopening advantage for sensitized tetramers "
        "and relaxation over ten closing times, encoding short-term memory."
    )
    sensitive: Stock = reads_amount(U)
    reopening = parameter(2 / T, nonnegative=True)
    relaxation = parameter(0.1 / T, nonnegative=True)
    reset = flow(source=Trpv1Pulse.open_channel, target=sensitive,
                 rate=Trpv1Pulse.closing * Trpv1Pulse.open_channel)
    reopen = flow(source=sensitive, target=Trpv1Pulse.open_channel,
                  rate=Trpv1Pulse.stimulus * reopening * sensitive)
    recover = flow(source=sensitive, target=Trpv1Pulse.closed, rate=relaxation * sensitive)


monomer, pair, closed, opened, sensitive = (
    cell.stock(cytosol, "trpv3_" + state, U)
    for state in ("monomer", "pair", "closed", "opened", "sensitized")
)
pulse = Trpv3Pulse(
    monomer=monomer, pair=pair, closed=closed, open_channel=opened, sensitive=sensitive,
    ca_out=bath, ca_in=calcium, na_out=sodium_out, na_in=sodium_in,
)
parts: tuple[Component, ...] = (pulse,)
start: dict[Stock, Quantity] = {
    monomer: 0 * U, pair: 0 * U, closed: 0 * U, opened: 0 * U, sensitive: 0 * U,
}
