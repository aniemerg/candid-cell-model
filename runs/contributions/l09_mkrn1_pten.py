"""MKRN1 is a second ligase that sends PTEN down the same chain.

R-HSA-8948775 (Reactome release 99, Regulation of PTEN stability and
activity): MKRN1 polyubiquitinates PTEN, citing PMID 26183061 (Lee et al.
2015), where MKRN1 binds PTEN, ubiquitinates it and lowers its amount,
while losing MKRN1 raises PTEN and lowers AKT signalling.

l09_stub1_pten has CHIP dock cytosolic PTEN and build the three-ubiquitin
chain that l09_pten_dub reverses and the proteasome reads. Add the second
ligase on the same client and into the same PolyUb-PTEN stock, with a
charged UBE2D package of l09_uba1 for each transfer, so the two routes
compete for free PTEN and for that donor.

So an MKRN1 pulse lowers the PTEN available to hydrolyse PIP3, and the
deubiquitinase and the proteasome see more tagged protein from a second
source. MKRN1 starts at zero, so the default cell is unchanged.

The E2 that MKRN1 uses is not reported, so the shared charged UBE2D of this
cell stands in for it, as l09_stub1_pten assumes for CHIP. The chain length
follows that file's three-ubiquitin convention, which is a proxy rather than
a measured threshold. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_mir137 import protein
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_stub1_pten import ChipPten, tagged
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MakorinPten(ChipPten):
    source = (
        "R-HSA-8948775 and PMID 26183061 for the ligase, the substrate and "
        "the direction. No rate is reported, so reuse the l09_stub1_pten "
        "law and its assumed scales: 1 T docking at unit partners, 2 T "
        "escape and the same per-transfer rate for the three ubiquitins, "
        "with no relative efficiency between the two ligases implied. The "
        "RING of MKRN1 works with an unnamed E2; the shared charged UBE2D "
        "is used, as there for CHIP."
    )


ligase = cell.stock(cytosol, "available_mkrn1", U)
held = cell.stock(cytosol, "mkrn1_pten", U)
# PTEN, the charged donor, the discharged E2 and PolyUb-PTEN keep their
# declarations, starting amounts and policies with their owners.
parts: tuple[Component, ...] = (
    MakorinPten(ligase=ligase, client=protein, held=held, donor=charged, spent=e2,
                tagged=tagged).named("l09_mkrn1_pten"),
    Access(pool=ligase).named("l09_available_mkrn1_access"),
    Access(pool=held).named("l09_mkrn1_pten_access"),
    synthesis(ligase, 0 * U / T, source="Optional cytosolic MKRN1 cohort."),
    degradation(ligase, 0.1 / T, source="Borrow the 10 T free ligase lifetime of this cell."),
)
# Held counts one PTEN and one MKRN1; the tagged stock it feeds counts one
# PTEN and three ubiquitins, as l09_stub1_pten sets it.
start: dict[Stock, Quantity] = {ligase: 0 * U, held: 0 * U}
