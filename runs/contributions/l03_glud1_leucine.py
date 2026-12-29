"""GP-P00367-0004353. Leucine opens GLUD1, mostly when ADP is there too.

PMID 11032875 (Plaitakis 2000, abstract read; recombinant human
enzymes): 1 mM leucine raised GLUD1-derived activity by about 75%.
About 0.1 mM, near tissue levels, did little alone, but 10-50
micromolar ADP sensitized the enzyme to it. PMID 11903050 (abstract
read; purified human enzyme): losing the ADP site removes ADP
activation and leaves leucine activation, so the sites are distinct.

l10_glud1 and l10_glud1_gtp left leucine implicit. Here matrix leucine
of l03_lars2 adds a reopening path for GTP-closed GLUD1, strong with
matrix ADP and weak without it. Leucine is read and not consumed.

Another component sees glutamate oxidation and amination, with NADH,
2-oxoglutarate and ammonium supply, rise with matrix leucine. BCAT2
and leucyl-tRNA charging spend that leucine and so end the signal,
and BCAT2 makes glutamate, the substrate, from the same leucine.
Leucine starts at zero in l03_lars2, so the default state is
unchanged. GLUD2, which leucine activates far more, stays with its
implicit setting in l03_glud2. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_lars2 import amino as leucine
from runs.contributions.l10_exchange import adp_m
from runs.contributions.l10_glud1 import active
from runs.contributions.l10_glud1_gtp import closed


class LeucineOpening(Component):
    source = (
        "PMIDs 11032875 and 11903050 give direction, ADP sensitization "
        "and separate sites. Magnitude not transferred: the 75% was "
        "read without GTP, and U is not mapped to mM. Assumed 1/T at "
        "saturating leucine and ADP, 1 U midpoints for both and a tenth "
        "of the effect without ADP. At 1 U of each this adds 0.3/T to "
        "the 0.5/T reopening of l10_glud1_gtp and lifts the open share "
        "from a half to about 0.62 at 1 U GTP."
    )
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    opening = parameter(1 / T, nonnegative=True)
    alone = parameter(0.1, within=(0, 1))
    half_leucine = parameter(1 * U, within=(0.001, 1000))
    half_adp = parameter(1 * U, within=(0.001, 1000))
    reopen = flow(
        source=closed, target=opened,
        rate=opening * closed * leucine / (half_leucine + leucine)
             * (alone + adp / (half_adp + adp)),
        publish_total=True,
    )


parts: tuple[Component, ...] = (
    LeucineOpening(opened=active, closed=closed, leucine=leucine,
                   adp=adp_m).named("l03_glud1_leucine_opening"),
)
# Closed GLUD1 keeps its policy in l10_glud1_gtp. Illustrative: pulse
# matrix leucine at low and unit ADP and compare NADH and ammonium.
start: dict[Stock, Quantity] = {}
