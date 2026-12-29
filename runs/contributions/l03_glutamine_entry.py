"""RE-212651. Cytosolic glutamine reaches the matrix for glutaminase.

Reactome R-HSA-212651: L-glutamine is transported from the cytosol to
the mitochondrial matrix. l03_gls runs the KGA glutaminase on matrix
glutamine and says plainly that it supplies that pool directly,
"without assigning a transporter", so the matrix pool had no source
and starts empty. Cytosolic glutamine is held by l05_snat1, where
SNAT1 brings it into the cell and glutaminyl-tRNA charging draws on
it.

Here the amide crosses into the matrix. Another component sees one
cytosolic pool serve two fates: QARS1 charging in l05_snat1 and PUS3
in l05_pus3 read it for translation, while glutaminase now takes it to
make matrix glutamate and ammonium, which EARS2 charges, GLUD1
deaminates, CPS1 fixes and the GatCAB route of l03_qrsl1 transamidates.
So a glutamine load raises matrix nitrogen supply at the cost of the
cytosolic pool, and glutaminase activity no longer needs a free
parameter for its substrate.

Limits. No carrier is named in the event, and the human mitochondrial
glutamine carrier is not settled, so this is one effective permeation
in both directions with no counter-substrate, no drive debited and an
assumed rate: unknown carrier, not zero flux. Cytosolic glutamine
starts empty in l05_snat1 and the KGA sites start empty in l03_gls, so
the default cell is unchanged until both are supplied. Implemented,
not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_gls import glutamine as inside
from runs.contributions.l05_snat1 import glutamine as outside


class GlutamineEntry(Component):
    source = (
        "R-HSA-212651 for the direction and the destination; the event "
        "names no carrier and gives no rate. Assume 0.5/T each way, "
        "between the 0.1/T carriers and the 1/T gas permeation this "
        "cell uses, with equal effective volumes. Symmetric, so the two "
        "pools equalize rather than being driven apart."
    )
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    permeability = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=permeability * outside, publish_total=True)
    leave = flow(source=inside, target=outside, rate=permeability * inside, publish_total=True)


parts: tuple[Component, ...] = (
    GlutamineEntry(inside=inside, outside=outside).named("l03_glutamine_matrix_entry"),
)
# Matrix glutamine is drawn only by glutaminase in l03_gls and the
# cytosolic pool keeps its owner in l05_snat1. Illustrative: supply
# cytosolic glutamine with KGA sites present and compare matrix ammonium
# with glutaminyl-tRNA charging.
start: dict[Stock, Quantity] = {}
