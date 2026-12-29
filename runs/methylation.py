"""SC02 illustrative turnover and recruitment in one nucleus.

Sources are R03 text packets. All rates, initial reader amounts and shared
access are invented. Activities lump enzyme supply and cofactors. Only sites
and readers are counted here, with no methyl donor or ubiquitin balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.nuclear_inventory import cell, h2a, h2aub, marked, nucleus, unmarked


class KDM6A(Component):
    """Collapse loss of the methyl signal to one return to the available pool.

    The two-state methylation rule hides intermediate degrees and assumes
    completion to unmarked. KDM6A acting on me3 or me2 removes one methyl
    group at a time. The packet does not establish the final me1 step.
    """

    source = "O15550 GO:0071558, EXP rows 39231–39234. Effective H3K27 signal loss."
    methyl: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    activity = parameter(0.3 / T, nonnegative=True)
    erase = flow(source=methyl, target=available, rate=activity * methyl, publish_total=True)


class CDYL2(Component):
    """Reversible recruitment, with pooled methylation as a me3 proxy.

    Count reader molecules near chromatin, without reserving individual
    H3 sites. A reader can linger after the signal disappears.
    """

    source = "Q8N8U2 GO:0061628, row 547109. Electronic inference (IEA) only."
    methyl: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    association = parameter(0.4 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    recruit = flow(
        source=free, target=recruited, rate=association * methyl * free, publish_total=True,
    )
    release = flow(
        source=recruited, target=free, rate=dissociation * recruited, publish_total=True,
    )


class PRC1(Component):
    """CPX-7544 only (RING2-PCGF4-CBX2-PHC3).

    Description says CBX2 may recognize H3K27me3 and this may be secondary.
    Hypothesize that recruitment increases ligase activity. Keep the extra
    rate below basal over this example's 0–4 U methyl proxy range.
    """

    source = "CPX-7544 Description and GO:0140862 (ECO:0005547, inferred)."
    methyl: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    basal = parameter(0.15 / T, nonnegative=True)
    sensitivity = parameter(0.025 / (U * T), nonnegative=True)
    monoubiquitinate = flow(
        source=available, target=modified,
        rate=(basal + sensitivity * methyl) * available, publish_total=True,
    )


class PRDUB(Component):
    """Return H2AK119ub1 sites to the same H2A pool used by PRC1."""

    source = "CPX-414 Description, nucleosomal H2AK119ub1. ECO:0000353 supports interaction."
    modified: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    activity = parameter(0.2 / T, nonnegative=True)
    remove = flow(source=modified, target=available, rate=activity * modified, publish_total=True)


cdyl2_free = cell.stock(nucleus, "cdyl2_free", U)
cdyl2_bound = cell.stock(nucleus, "cdyl2_bound", U)
start: dict[Stock, Quantity] = {cdyl2_free: 1 * U, cdyl2_bound: 0 * U}
eraser = KDM6A(methyl=marked, available=unmarked)
reader = CDYL2(methyl=marked, free=cdyl2_free, recruited=cdyl2_bound)
prc1 = PRC1(methyl=marked, available=h2a, modified=h2aub)
prdub = PRDUB(modified=h2aub, available=h2a)
parts: tuple[Component, ...] = (eraser, reader, prc1, prdub)
