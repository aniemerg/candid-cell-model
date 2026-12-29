"""R-HSA-1566979. PMID 12473650 supports the long BMP1 isoform
mTLD in primary keratinocytes, cutting gamma2 at the BMP1 site.
Use the existing unresolved BMP1 cohort as mTLD for that context.
Keep the separate MMP14 in vitro alternative out of a keratinocyte
comparison. Hepatocyte gene-level lifetime cannot resolve mTLD.
Compare available enzyme for perlecan LG3 production.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_laminin332 import secreted
from runs.contributions.l09_perlecan import PerlecanProcessing, bmp1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LamininMaturation(PerlecanProcessing):
    source = (
        "Assume free secreted trimers accessible before anchoring. "
        "Borrow perlecan capture 1/(U T) and 1/T processing. "
        "Track one released N-terminal region and one shortened "
        "gamma2 still with alpha3 and beta3. Leave processed ligand "
        "binding unresolved. No alpha3 processing in this step."
    )


held = cell.stock(cytosol, "matrix_mtld_laminin332", U)
processed = cell.stock(cytosol, "matrix_laminin332_mtld_gamma2_processed", U)
tip = cell.stock(cytosol, "matrix_mtld_gamma2_amino", U)
parts: tuple[Component, ...] = (
    LamininMaturation(enzyme=bmp1, intact=secreted, held=held, remainder=processed, domain=tip),
)
# Count held as one enzyme and one trimer. Count processed once per trimer.
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, processed, tip)}
