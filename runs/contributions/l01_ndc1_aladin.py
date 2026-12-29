"""ALADIN-dependent FTH1 passage after pore reassembly.

PMID 19782045 supports NDC1 targeting of ALADIN and PMID 19855093
supports ALADIN-dependent nuclear ferritin heavy-chain accumulation.
Use free ALADIN returned from mitotic poles and the new NDC1-bearing
channels only. Keep background import outside this incremental pulse.
No transfer of loaded cages or assumptions about iron occupancy.

Compare nuclear FTH1 at matched cargo and variable NDC1 during pore
assembly. Sum nuclear and cytosolic heavy-chain equivalents. The
fast-equilibrium occupancy below partitions the shared ALADIN pool
within the postmitotic window only, with pole recruitment over.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_aaas import aladin
from runs.contributions.l08_nup62 import channel
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SelectiveImport(Component):
    source = (
        "Assume one accessible ALADIN opportunity per channel as a "
        "conservative subset of its NDC1 copies. Approximate occupancy "
        "by A*S/(K+A+S), bounded by both totals. Assume K=1 U and "
        "1/T passage at unit occupancy with other import factors buffered."
    )
    pores: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    scale = parameter(1 * U, within=(0.001, 1000))
    passage = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=cargo, target=inside,
                 rate=passage * cargo * mobile * pores / (scale + pores + mobile),
                 publish_total=True)


cargo = cell.stock(cytosol, "import_competent_fth1", U)
inside = cell.stock(nucleus, "imported_fth1", U)
parts: tuple[Component, ...] = (
    SelectiveImport(pores=channel, mobile=aladin, cargo=cargo, inside=inside),
)
start: dict[Stock, Quantity] = {cargo: 0 * U, inside: 0 * U}
