"""Q0P5N6. PMID 35196065 reports Golgi accumulation of IFT140
and INPP5E and reduced ciliary localization in mouse fibroblasts
lacking ARL16. Transfer the direction to an optional human pulse.
Model departure from the cytosolic Golgi face before IFT-A assembly
or PDE6D capture, keeping each subsequent delivery route intact.
No direct cargo binding, nucleotide cycle or co-transport inferred.

Replace matching inputs of available IFT140 and already farnesylated
INPP5E with these waiting stocks. At equal ARL16 vary IFT140 backlog
and compare TULP3 access and ciliary PI4P. Each departure moves one
intact cargo, leaving ARL16 available. Count waiting toward its client
total, including the retained prenyl group on INPP5E.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_pde6d import cargo
from runs.contributions.l08_ifta import ift140
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiDeparture(Component):
    source = (
        "Assume a common ARL16-dependent sorting capacity, split "
        "in proportion to waiting cargo. Equal 1 U half-saturation "
        "and maximum throughput 1/T per ARL16 equivalent borrowed "
        "in scale from PDE6D capture. Active nucleotide state fixed."
    )
    regulator: Stock = reads_amount(U)
    waiting_ift: Stock = reads_amount(U)
    waiting_inpp: Stock = reads_amount(U)
    ift: Stock = reads_amount(U)
    inpp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * regulator / (1 * U + waiting_ift + waiting_inpp)
    release_ift = flow(source=waiting_ift, target=ift, rate=_rate * waiting_ift, publish_total=True)
    release_inpp = flow(source=waiting_inpp, target=inpp, rate=_rate * waiting_inpp, publish_total=True)


regulator = cell.stock(cytosol, "trafficking_competent_arl16", U)
waiting_ift = cell.stock(cytosol, "golgi_associated_ift140", U)
waiting_inpp = cell.stock(cytosol, "golgi_associated_farnesylated_inpp5e", U)
parts: tuple[Component, ...] = (
    GolgiDeparture(regulator=regulator, waiting_ift=waiting_ift, waiting_inpp=waiting_inpp,
                   ift=ift140, inpp=cargo),
    synthesis(regulator, 0 * U / T, source="Optional ciliation pulse."),
    degradation(regulator, 0.1 / T, source="Borrow active Rabin8 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (regulator, waiting_ift, waiting_inpp)}
