"""A finite PARP8 self-acceptor pool competes for NAD with PARP6.

Compare free nicotinamide available to NNMT and residual NAD across
PARP8 pulses. Include modified PARP8 and its loss in the ADP-ribose
balance. No assumption of inhibition or activation by the mark.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_nnmt import nicotinamide
from runs.contributions.l11_parp6 import AutoModification
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PARP8Mark(AutoModification):
    source = (
        "Q8N3A8 RHEA:56612. PMID 25043379 GFP-PARP8 automodification "
        "and candidate cysteine modifications in human extracts. Other "
        "writers possible. Assume a single accessible cysteine modified "
        "in cis in a cytosol-accessible cohort, no subsequent sites "
        "or reversal. Borrow PARP6 0.5/T maximum rate, 1 U NAD midpoint "
        "and 2/T access. H+ buffered."
    )


active = cell.stock(cytosol, "parp8_unmarked", U)
modified = cell.stock(cytosol, "parp8_s_adp_ribosylated", U)
parts: tuple[Component, ...] = (
    PARP8Mark(active=active, modified=modified, donor=nad, released=nicotinamide),
    synthesis(active, 0 * U / T, source="Optional pulse of unmarked PARP8."),
    degradation(active, 0.05 / T, source="Borrow PARP6 20 T mean lifetime."),
    degradation(modified, 0.05 / T, source="Assume equal loss with attached ADP-ribose."),
)
start: dict[Stock, Quantity] = {active: 0 * U, modified: 0 * U}
