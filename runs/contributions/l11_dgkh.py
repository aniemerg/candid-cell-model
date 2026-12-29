"""DGK eta1 competes for a small PLC-derived 1,2-DAG pulse.

Compare DAGLA product and DGKA extent while varying active eta1.
Every added phosphatidate retains one glycerolipid and the transferred
phosphate. Both kinase routes supply the same phosphatase substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import dag, pa
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EtaPhosphorylation(Component):
    source = (
        "Q86XP1 RHEA:10272. PMID 25862496 in vitro DGK eta1 apparent "
        "DAG Km 0.14 mol%, at least ninefold lower than alpha. Assume "
        "a fixed accessible leaflet with 1 U DAG equivalent to 1 mol%. "
        "Use 1/T maximal transfer at unit ATP as a synthetic DGKA-scale "
        "reference. ATP dilute, Mg and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    half = parameter(0.14 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * atp * substrate / (half + substrate),
                     per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "surface_active_dgkh_eta1", U)
parts: tuple[Component, ...] = (
    EtaPhosphorylation(enzyme=active, substrate=dag, product=pa, atp=atp_c, adp=adp_c),
    synthesis(active, 0 * U / T, source="Optional membrane-recruited DGKH pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T mean active residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
