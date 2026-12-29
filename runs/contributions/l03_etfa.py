"""P13804, human ETF heterodimer PDB 1EFV. Route ETFA through
generic presequence import to the matrix alpha pool. This imposes
TOM, TIM23-PAM, ATP and MPP requirements before ETFB pairing.
Assume the same transit times as TFAM and negligible loss on the
short import pulse. Human nondividing hepatocyte total ETFA half
lives of 120.236 and 122.891 h (PMID 29449567 Data 2 row 1517)
do not resolve orphan or nascent ETFA lifetimes.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_etfb import alpha
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


message = cell.stock(cytosol, "etfa_mrna", U)
engaged = cell.stock(cytosol, "etfa_ribosomes", U)
precursor = cell.stock(cytosol, "precursor_etfa", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("etfa", precursor, alpha)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("translate_etfa"),
)
# At fixed beta and AMP, compare limiting and replete FAD for the
# same ETFA pulse. Each cleavage adds one alpha, counted once free,
# paired apo or in any redox or methylated holo state. Only loaded
# ETF accepts electrons from MCAD and supports ETFDH reduction of Q.
start.update({message: 0 * U, engaged: 0 * U, precursor: 0 * U})
