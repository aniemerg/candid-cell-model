"""ALOX5 and the 5-HEDH activity take free DHA to 7-HDHA and 7-oxo-DHA.

Reactome R-HSA-9027631 with the 5-lipoxygenase steps before it in
the same pathway, cytosol and microsomal membrane. PMID 24736647,
human neutrophils stimulated with calcium ionophore: 5-lipoxygenase
dependent formation of 7-oxo-DHA, 7-oxo-DPA and 5-oxo-EPA together
with their hydroxy precursors, raised by dietary EPA and DHA. PMID
19164464: 5-hydroxyeicosanoid dehydrogenase is a microsomal NADP+
dependent enzyme selective for 5S-hydroxy fatty acids with a trans
double bond next to the hydroxyl.

The cell already carries this route for EPA. l10_alox5 makes 5-HpEPE
and 5-HEPE, and l10_dhrs7_hepe assigns the dehydrogenase to DHRS7.
Repeat it for DHA with the same enzymes. ALOX5 oxygenates free DHA
at C7, GPX1 reduces the peroxide with glutathione, and DHRS7
exchanges 7-HDHA with 7-oxo-DHA against NADP+ and NADPH.

Limits. 7-HDHA supply, which needs conditional ALOX5, free DHA that
ALOX12 and ALOX15 also take, and GPX1 with glutathione. NADP+, since
the exchange runs back toward the alcohol when NADPH is high. And
DHRS7, conditional and shared with 5-HEPE. Next use. 7-oxo-DHA is an
electrophile. Its reported actions on KEAP1 and NF-kB signaling are
not modeled, so it accumulates or returns to the alcohol.

Supply ALOX5, DHRS7 and free DHA and compare 7-oxo-DHA and NADPH
across the NADP+ to NADPH ratio, and maresin and protectin output
with and without ALOX5. One O2 per chain, two glutathione per
alcohol, one NADP(H) per interconversion. Implemented from the
equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_alox15 import FreeLinoleate, gpx1, gsh, gssg, oxygen
from runs.contributions.l10_alox5 import active as alox5
from runs.contributions.l10_dhrs7_hepe import HydroxyEicosanoidExchange, active as dhrs7, nadp, nadph
from runs.contributions.l11_alox12 import dha
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DhaSevenOxygenation(FreeLinoleate):
    source = (
        "PMID 24736647 for 5-lipoxygenase dependence in human "
        "neutrophils. No rate is transferred. Borrow the l10_alox5 "
        "coefficients used for EPA, 0.5/(U U T) oxygenation and "
        "0.15/(U U T) GPX1 reduction. Assume activated iron-loaded "
        "ALOX5 with free acid access and C7 as the only site. "
        "Competition of DHA with EPA at the site is neglected. Water "
        "buffered."
    )


class DocosanoidExchange(HydroxyEicosanoidExchange):
    source = (
        "Reactome R-HSA-9027631 assigns 7-HDHA oxidation to the 5-HEDH "
        "activity. PMID 19164464 for its NADP+ dependence and substrate "
        "class. Enzyme identity follows l10_dhrs7_hepe, DHRS7, and is "
        "extended to the C22 alcohol conditionally. Borrow its "
        "symmetric dilute 1/(U U T) coefficients and reversibility. "
        "No measured rate for 7-HDHA is used."
    )


hpdha = cell.stock(cytosol, "free_7s_hpdha", U)
hdha = cell.stock(cytosol, "free_7s_hdha", U)
oxo = cell.stock(cytosol, "7_oxo_dha", U)
# ALOX5 and DHRS7 supply and loss stay with l10_alox5 and l10_dhrs7_hepe.
# Free DHA keeps its policy in l11_alox12. Each new pool has one spender.
parts: tuple[Component, ...] = (
    DhaSevenOxygenation(enzyme=alox5, gas=oxygen, substrate=dha, peroxide=hpdha,
                        alcohol=hdha, reductase=gpx1, reduced=gsh,
                        oxidized=gssg).named("l10_alox5_dha_c7_oxygenation"),
    DocosanoidExchange(enzyme=dhrs7, alcohol=hdha, ketone=oxo, ox=nadp,
                       red=nadph).named("l10_dhrs7_7_hdha_exchange"),
)
start: dict[Stock, Quantity] = {hpdha: 0 * U, hdha: 0 * U, oxo: 0 * U}
