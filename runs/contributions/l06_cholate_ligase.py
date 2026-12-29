"""Human-GEM 2.2.0 MAR01848 (CC BY 4.0), RHEA:23533.
Compare canalicular glycocholate and CA-24G after sinusoidal
cholate arrival. Count one C24 and CoA through activation and
binding. Finish releases CoA and joins one glycine to each C24.
Separate incoming ester from de novo peroxisomal choloyl-CoA.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cdca_ligase import ReturningBileConjugation, ba
from runs.contributions.l08_oatp1b1 import cholate, gca
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CholateLigation(ba.BileAcidLigase):
    source = (
        "PMIDs 10749848 and 10884298. Select Q9Y2P5 on the ER "
        "cytosolic face and ATP to AMP plus PPi. Borrow 1/(U³ T) "
        "dilute activation from lithocholate, Mg and protons buffered."
    )


class ReturningCholate(ReturningBileConjugation):
    source = (
        "PMID 17256745 peroxisomal BAAT. As for returning DCA assume "
        "rapid substrate access and net glycocholate and CoA return "
        "to the cytosolic side. Use 1 U half scales and 1 T processing. "
        "Separate transport mechanisms remain unresolved."
    )


ester = cell.stock(cytosol, "choloyl_coa", U)
held = cell.stock(ba.peroxisome, "baat_returning_cholate_glycine", U)
parts: tuple[Component, ...] = (
    CholateLigation(ligase=ba.ligase, bile=cholate, carrier=ba.free_coa, ester=ester,
                    donor=ba.atp_c, spent=ba.amp, phosphate=ba.ppi),
    ReturningCholate(enzyme=ba.active, ester=ester, gly=ba.gly, held=held,
                     product=gca, free=ba.free_coa),
)
start: dict[Stock, Quantity] = {ester: 0 * U, held: 0 * U}
