"""Q9UL62 RHEA:29671. Conditional TRPC5 homotetramers distinct
from l01_trpc15 heteromers. Use mouse TRPC5 in HEK cells as a proxy
(JBC S0021925820377218). At negative voltage the intracellular Ca
EC50 was 635.1 nM. Assume 1 µM/U and rapid nondepleting Ca sensing.
This bulk approximation omits local Ca domains.

Compare pump demand after equal small calcium pulses with and without
ready homomers. Both Ca and Na enter independently from existing baths.
Count four chains per ready, conducting or desensitized channel. Hold
voltage bias and protein totals fixed over this single opening episode.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_trpc15 import TrpcPulse, sodium_out, sodium_in, bath, calcium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Trpc5(TrpcPulse):
    source = (
        "Transfer the Ca midpoint to a unit-Hill recruitment hazard. "
        "Match opening at half response to heteromer closure. Assume "
        "twice heteromer Ca permeability using the direction only from "
        "PMID 22157757. Match heteromer sodium entry and closure."
    )
    ready: Stock = reads_amount(U)
    half = parameter(0.6351 * U, within=(0.001, 1000))
    activation = parameter(2 / T, nonnegative=True)
    calcium = parameter(0.3 / (U * T), nonnegative=True)
    recruit = flow(source=ready, target=TrpcPulse.conducting,
                   rate=activation * ready * TrpcPulse.ca / (half + TrpcPulse.ca))
    admit_ca = flow(source=TrpcPulse.ca_bath, target=TrpcPulse.ca,
                    rate=calcium * TrpcPulse.conducting * TrpcPulse.ca_bath, publish_total=True)


ready, opened, closed = (
    cell.stock(cytosol, "surface_trpc5_" + state, U) for state in ("ready", "open", "desensitized")
)
pulse = Trpc5(ready=ready, conducting=opened, closed=closed, na_bath=sodium_out, ca_bath=bath,
              na=sodium_in, ca=calcium)
parts: tuple[Component, ...] = (pulse,)
start: dict[Stock, Quantity] = {ready: 0 * U, opened: 0 * U, closed: 0 * U}
