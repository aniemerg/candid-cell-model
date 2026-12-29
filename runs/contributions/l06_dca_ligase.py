"""Human-GEM 2.2.0 MAR01832 (CC BY 4.0), RHEA:47129.
Compare DCA-24 glucuronide output at fixed intracellular DCA as
SLC27A5 varies. Activation costs one ATP to AMP plus PPi. Count
ester and occupied BAAT in CoA and DCA totals. The occupied state
also holds one glycine until amide release. No extracellular DCA use.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cdca_ligase import ReturningBileConjugation, ba
from runs.contributions.l05_dca24 import dca
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeoxycholateActivation(ba.BileAcidLigase):
    source = (
        "Q9Y2P5 and PMID 6639941. Select SLC27A5 at the cytosolic "
        "ER surface. Assume dilute activation at the same 1/(U³ T) "
        "scale as the CDCA branch with buffered Mg and protons."
    )


class GlycodeoxycholateRelease(ReturningBileConjugation):
    source = (
        "PMID 17256745. Borrow the returning CDCA route for DCA, "
        "including rapid transfer to peroxisomal BAAT, effective "
        "1 U half scales and 1 T processing. Assume net carrier and "
        "product return without specifying the transport mechanism."
    )


ester = cell.stock(cytosol, "deoxycholoyl_coa", U)
held = cell.stock(ba.peroxisome, "baat_returning_dca_glycine", U)
gdca = cell.stock(cytosol, "glycodeoxycholate", U)
parts: tuple[Component, ...] = (
    DeoxycholateActivation(ligase=ba.ligase, bile=dca, carrier=ba.free_coa, ester=ester,
                           donor=ba.atp_c, spent=ba.amp, phosphate=ba.ppi),
    GlycodeoxycholateRelease(enzyme=ba.active, ester=ester, gly=ba.gly, held=held,
                             product=gdca, free=ba.free_coa),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ester, held, gdca)}
