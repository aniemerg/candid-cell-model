"""Optional CHD5 exposure of nucleosomal DNA in the shared access pool.

Q8TDI0 RHEA:13065, JBC S0021925820475921: CHD5 promotes ATP-dependent
partial unwrapping without complete nucleosome disruption. Count newly
accessible units, retaining histones. PMID 23318260 supports tandem PHD
binding to unmodified H3. Use the free K4me0 fraction as an approximate
engagement probability. The exact overlap of sites is unresolved.

PMID 23948251 reports a distinct Polycomb maintenance context. Exclude
those loci from this optional exposure-competent CHD5 cohort. No causal
assignment from K27me3 to opening. Compare 0 and 0.5 U active motor
with equal ATP and variable K4 methylation. Track ATP cost, open plus
closed conservation and promoter access for Pol II and Pol I.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions.l07_kmt2a import me0
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class Chd5Unwrapping(Component):
    source = (
        "JBC S0021925820475921 and PMID 23318260. Assume rapid H3 contact, "
        "one ATP per exposure and rapid adenylate exchange. Borrow neuronal "
        "SMARCA2 0.4/(U² T) effective rate at full N-terminal access."
    )
    motor: Stock = reads_amount(U)
    free_k4: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    expose = cycle(
        rate=activity * motor * (free_k4 / (4 * U)) * closed * atp,
        per_cycle=[move(1, closed, opened), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "exposure_competent_chd5", U)
start: dict[Stock, Quantity] = {active: 0 * U}
opening = Chd5Unwrapping(
    motor=active, free_k4=me0, closed=ac.closed, opened=ac.opened, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    opening,
    pt.synthesis(active, 0 * U / T, source="Optional neural CHD5 motor supply."),
    pt.degradation(active, 0.05 / T, source="Borrow CHD3 20 T mean lifetime."),
)
