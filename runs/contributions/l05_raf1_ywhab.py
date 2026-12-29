"""Q9UQ13 SHOC2. The step missing before its phosphatase acts: 14-3-3
shielding of RAF1 phospho-Ser259.

l07_shoc2 and l10_mras already assemble SHOC2 with PPP1CA on
GTP-loaded NRAS or MRAS and clear RAF1 Ser259, and l12_pak5 and
l09_herc1 use the cleared kinase. No SHOC2 stock, supply or complex
is added here. PMID 16630891 (Rodriguez-Viciana et al., Mol Cell
2006, human cells) identifies the site that the holoenzyme clears as
a 14-3-3 binding site. Jaumot and Hancock, Oncogene 2001 and earlier
work show that 14-3-3 on phosphorylated Raf-1 protects it from
phosphatases, so the site is available only while unbound.

Substrate that determines activity: exposed RAF1 pSer259 of
l07_shoc2. One YWHAB unit of l04_brf1_ywhab holds one site
reversibly, and a held site cannot be cleared. Consumers: SHOC2
complexes see less substrate as YWHAB rises, and the held 14-3-3 is
withdrawn from ZFP36L1, TTP, HDAC4 and KLC2. As sites are cleared,
held pairs dissociate and cannot re-form, returning YWHAB. At a fixed
NRAS-GTP and phosphosite pulse vary YWHAB and compare site clearance
and RAF1 reaching PAK5. Sites are conserved over exposed + held +
cleared and its products. Binding uses no ATP.

Assumed: YWHAB stands for the 14-3-3 dimers that bind RAF1, one
binding unit per site, 1/(U T) association and 2 T residence as for
its other clients, complete protection while held. The second
carboxy-terminal 14-3-3 site and RAS-dependent opening of the held
state are not resolved. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_brf1_ywhab import AdaptorProtection, ywhab
from runs.contributions.l07_shoc2 import raf1_p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RafSiteShield(AdaptorProtection):
    source = (
        "PMID 16630891; Jaumot and Hancock 2001. Borrow the YWHAB "
        "1/(U T) capture and 0.5/T release used for its RNA adaptor "
        "clients. No measured affinity."
    )


held = cell.stock(cytosol, "ywhab_raf1_s259p", U)
parts: tuple[Component, ...] = (
    RafSiteShield(available=ywhab, substrate=raf1_p, protected=held).named("l05_ywhab_raf1_s259p"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
