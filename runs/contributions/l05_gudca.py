"""Human-GEM MAR10446 Q14032. Follow a finite hepatic UDCA
input after uptake. Assume SLC27A5 activation as for its CDCA
epimer, consuming ATP to AMP plus PPi. PMID 17256745 motivates
peroxisomal BAAT. Use the same effective handoff, 1 U midpoints,
1 T processing and net return of carrier and amide as for DCA.
Include bound BAAT in glycine, CoA and bile acid inventories.
Compare BSEP competition with TUDCA at fixed sinusoidal input.
No transfer of measured hepatocyte half-lives to model time.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cdca_ligase import ReturningBileConjugation, ba
from runs.contributions.l08_oatp1b1 import gudca
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UrsodeoxycholateActivation(ba.BileAcidLigase):
    source = "Assume Q9Y2P5 dilute rate 1/(U³ T) at the ER face without epimer selectivity."


udca = cell.stock(cytosol, "ursodeoxycholate", U)
ester = cell.stock(cytosol, "ursodeoxycholoyl_coa", U)
held = cell.stock(ba.peroxisome, "baat_returning_udca_glycine", U)
parts: tuple[Component, ...] = (
    UrsodeoxycholateActivation(ligase=ba.ligase, bile=udca, carrier=ba.free_coa, ester=ester,
                               donor=ba.atp_c, spent=ba.amp, phosphate=ba.ppi),
    ReturningBileConjugation(enzyme=ba.active, ester=ester, gly=ba.gly, held=held,
                             product=gudca, free=ba.free_coa).named("baat_gudca"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (udca, ester, held)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=udca).named("bl_l05_gudca_udca_access"),
)
