"""RH-22836. OXSM can prime another round on octanoyl-ACP.

The curated human catalytic activity of OXSM (UniProt Q9NWU1,
RHEA:22836) is generic: a fatty acyl-[ACP] plus malonyl-[ACP] gives a 3-oxoacyl-[ACP],
holo-[ACP] and CO2. l03_oxsm runs only the hexanoyl-ACP round that PMID
17242430 reports as preferred, so the octanoyl-ACP that CBR4, HTD2 and
MECR finish in l02_cbr4 and l06_mecr had one fate: transfer to GCSH by
LIPT2 for lipoate synthesis.

Here the same enzyme also primes a round on octanoyl-ACP. Another
component sees elongation past C8 compete with lipoylation for that
intermediate, and with the C6 round for the same OXSM and the same
malonyl-ACP, so a malonyl-CoA supply through ACSF3 and MCAT now feeds
two condensations. The 3-oxodecanoyl-ACP product has no reductase
assigned here, so it accumulates: the C10 round beyond this step is
unknown, not zero, and this is the cost of elongation rather than a
completed longer chain.

Rate. PMID 17242430 supports a C6 preference without giving a C8 value,
so the C8 round is assigned a fifth of the C6 coefficient, assumed. A
loop is avoided by keeping this round out of l03_oxsm, which l06_mecr
reaches through l02_cbr4.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_mcat import free, malonyl
from runs.contributions.l03_oxsm import ACPCondensation, active
from runs.contributions.l06_mecr import octanoyl
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class LongerPrimer(ACPCondensation):
    source = (
        "RHEA:22836 generic acyl-[ACP] primer. Borrow the l03_oxsm law "
        "and reduce its 0.5/(U^2 T) coefficient fivefold for the "
        "non-preferred C8 primer. The fraction is assumed; PMID 17242430 "
        "reports the C6 preference without a C8 rate."
    )


keto = cell.stock(matrix, "three_oxodecanoyl_acp", U)
parts: tuple[Component, ...] = (
    LongerPrimer(enzyme=active, primer=octanoyl, extender=malonyl, released=free,
                 product=keto, gas=co2, activity=0.1 / (U * U * T)).named("l03_oxsm_c8_condensation"),
)
# Octanoyl-ACP keeps its policy with its owner in l06_mecr, malonyl-ACP
# and free carrier theirs in l03_mcat. Illustrative: supply malonyl-CoA
# and compare lipoyl-GCSH with 3-oxodecanoyl-ACP.
start: dict[Stock, Quantity] = {keto: 0 * U}
