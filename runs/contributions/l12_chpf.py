"""Transfer a completed first GlcA addition to the elongating chain pool.

Q8IZ52 GO:0050510 IDA 533812 and GO:0047238 describe transfer activities.
Purified human complex and cellular complementation data, doi:10.1038/
s41467-025-66787-5, assign catalysis to CHSY1/3 in the heterodimers.
Use the active CHSY3-CHPF and CHSY1-CHPF abundances already supplied and
retired by their respective modules. No independent CHPF catalysis.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_csgalnact1 import extended
from runs.contributions.l05_chsy1 import acid_end


class ChainHandoff(Component):
    source = (
        "Both pools terminate in GlcA, so no sugar donor or additional UDP "
        "is required at handoff. Hypothesize that chains leaving CHSY3-CHPF "
        "become available to CHSY1-CHPF for the next GalNAc addition. "
        "No obligatory isoform order inferred. Assume exchange takes 1 T, "
        "comparable to transfer at unit enzyme and donor. Combine both "
        "modules' intact chain counts when following a linker pulse."
    )
    newly_extended: Stock = reads_amount(U)
    elongating: Stock = reads_amount(U)
    exchange = parameter(1 / T, nonnegative=True)
    handoff = flow(source=newly_extended, target=elongating,
                   rate=exchange * newly_extended, publish_total=True)


handoff = ChainHandoff(newly_extended=extended, elongating=acid_end)
parts: tuple[Component, ...] = (handoff,)
start: dict[Stock, Quantity] = {}
