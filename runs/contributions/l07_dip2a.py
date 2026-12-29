"""An optional cytosolic acetate return path opposite ACOT12.

Q14689 RHEA:23176 inferred. PMID 30672040 reports in vitro activity,
cytoplasmic Dip2a with mitochondrial enrichment and increased acetyl-CoA
in HEK293 cells. Transfer the murine result provisionally to a cytosol-
accessible human fraction. Do not assume access to matrix CoA.

At matched ACOT12 and a processed ACTB pulse compare zero and 0.5 U
accessible DIP2A. ACOT12 supplies both acetate and CoA for recapture,
returning donor to NAA80. One complete hydrolysis and reactivation
loop has zero net acetyl-CoA change but spends one ATP for AMP and PPi.
Track AMP formation alongside gross NAA80 transfer and acetate salvage.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l05_acss2 import NuclearRecapture
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Dip2aLigation(NuclearRecapture):
    source = (
        "PMID 30672040. Reuse the ACSS2 net balance and illustrative "
        "1/(U³ T) dilute rate, with adenylate intermediate implicit."
    )


active = cell.stock(cytosol, "cytosol_accessible_dip2a", U)
start: dict[Stock, Quantity] = {active: 0 * U}
parts: tuple[Component, ...] = (
    Dip2aLigation(active=active, acetate=acetate, coa=coa, atp=atp_c,
                  product=donor, amp=amp, ppi=ppi),
    pt.synthesis(active, 0 * U / T, source="Conditional cytosolic DIP2A pulse."),
    pt.degradation(active, 0.1 / T, source="Borrow ACSS2 10 T effective lifetime."),
)
