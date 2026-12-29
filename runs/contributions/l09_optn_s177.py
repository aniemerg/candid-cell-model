"""Reactome R-HSA-9824897. PMID 27035970 and PMID 29394115.
Choose OPTN Ser177 for the existing LC3B-PE docking cohort. Keep
the K63 patch and its pS172-TBK1 attached. No broader chain
recognition via the distinct Ser473 and Ser513 marks. Compare
activated patch input against the ATP-dependent draw on ATG9A
and downstream lysosome capacity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_tbk1 import activated
from runs.contributions.l03_optn_lc3 import target
from runs.contributions.l10_exchange import atp_c, adp_c


class OptnSer177(Component):
    source = (
        "Assume local phosphorylation within one tethered assembly. "
        "Borrow the active TBK1 propagation time of 1 T at unit ATP "
        "and unit local kinase. One additional ADP per marked OPTN. "
        "Ignore phosphatases during capture."
    )
    primed: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    phosphorylate = cycle(rate=activity * primed * atp,
                          per_cycle=[move(1, primed, marked), move(1, atp, adp)],
                          publish_extent=True)


parts: tuple[Component, ...] = (
    OptnSer177(primed=activated, marked=target, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {}
