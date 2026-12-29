"""Q9Y5Y5 PEX16. ER insertion and SEC16B-dependent delivery maintain
the peroxisomal docking receptor.

The docking and release steps are already in l08_pex16_dock and
l08_pex3_release, where peroxisomal PEX16 was only a supplied amount.
This adds the step before them. PMID 16717127 (Kim et al., J Cell
Biol 2006, mammalian cells): PEX16 inserts cotranslationally into the
ER and then reaches peroxisomes. PMID 21768384 (human cells), already
cited in l08_sec16b: SEC16B loss retains PEX16 in the ER. PMID
12223482 gives the membrane topology. No Translation makes PEX16, so
one effective supply into the ER is owned here, and one first-order
loss of the free peroxisomal receptor.

Changed partner followed on: free peroxisomal PEX16 sets how fast
soluble PEX19:PEX3 docks, hence PEX3 insertion and the return of
PEX19 to PEX26 and other cargo. Compare PEX3 insertion and free PEX19
at equal PEX3 message as exit-site SEC16B or PEX16 supply varies.
PEX16 is conserved over ER + free peroxisomal + docked + loss.

Assumed: 1/(U T) export per localized SEC16B, a 0.1/T residual so
dependence is partial, and a 20 T receptor lifetime lumping pexophagy
and dilution. Transport carriers and PEX16 recruitment of PEX3 at the
ER are not resolved. Hepatocyte total 1.56e5 copies per cell (PMID
35579278, EV2 Tab3 row 10433, diploid ruler, all compartments) is of
record only and does not set U. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_pex3_release import pex16
from runs.contributions.l08_sec16b import localized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Pex16Export(Component):
    source = (
        "PMID 16717127 and PMID 21768384. Exit-site SEC16B is read and "
        "retained. Rate constants are assumed model scales."
    )
    er: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    export = parameter(1 / (U * T), nonnegative=True)
    residual = parameter(0.1 / T, nonnegative=True)
    deliver = flow(source=er, target=delivered,
                   rate=(residual + export * scaffold) * er, publish_total=True)


# ER membrane state indexed in cytosol, as for other ER cargo here.
er_pex16 = cell.stock(cytosol, "er_membrane_pex16", U)
parts: tuple[Component, ...] = (
    Pex16Export(er=er_pex16, scaffold=localized, delivered=pex16).named("l05_pex16_er_export"),
    synthesis(er_pex16, 0.01 * U / T, source=(
        "Assumed. Lumps translation, targeting and ER insertion. With "
        "the 0.05/T loss it supports 0.2 U free peroxisomal receptor."
    )),
    degradation(pex16, 0.05 / T, source=(
        "Assumed 20 T lifetime of free peroxisomal PEX16, protected "
        "while docked. Lumps pexophagy and dilution."
    )),
)
# The peroxisomal amount stays with its owner and fills from the ER.
start: dict[Stock, Quantity] = {er_pex16: 0 * U}
