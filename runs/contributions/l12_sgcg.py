"""Conditional SGCG maturation upstream of R-HSA-9913330. Q13326
type II membrane orientation. Expert Rev Mol Med, Sarcoglycanopathies:
molecular pathogenesis and therapeutic prospects, describes one
N-linked site on gamma-sarcoglycan. Track the glycosylated fraction.
Do not assign a folding defect or degradation to a missed site.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_cdh1_ost import CadherinWindow, active, donor, carrier
from runs.contributions.l02_sgc import gamma
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SarcoglycanWindow(CadherinWindow):
    source = (
        "Supply a membrane-inserted nascent chain with lumenal acceptor "
        "and translation prepaid. Assume OST-A access as for CDH1, "
        "1 T capture and transfer at unit inputs with 1 T competing "
        "window closure. One glycan per tracked chain. Unresolved "
        "missed chains remain outside this maturation route."
    )


class GammaRelease(Component):
    source = (
        "Assume successful maturation of the selected modified cohort. "
        "Pool trimming and folding into a 1 T delay matching core assembly."
    )
    modified: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    rate_constant = parameter(1 / T, nonnegative=True)
    release = flow(source=modified, target=folded, rate=rate_constant * modified, publish_total=True)


chain, occupied, modified, missed = (
    cell.stock(cytosol, "sgcg_" + name, U)
    for name in ("er_accessible", "er_osta", "er_glycosylated", "er_unresolved")
)
parts: tuple[Component, ...] = (
    SarcoglycanWindow(chain=chain, enzyme=active, occupied=occupied, donor=donor,
                      carrier=carrier, modified=modified, missed=missed),
    GammaRelease(modified=modified, folded=gamma),
)
# Compare complete quartet export at matched beta-delta and variable OST.
# Count occupied toward OST and SGCG, each completed trio onward holds one gamma.
start: dict[Stock, Quantity] = {s: 0 * U for s in (chain, occupied, modified, missed)}
