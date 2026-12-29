"""O43809, PMID 29276085. Follow the upstream ACTB product of
l04_cfim59. The NUDT21 dimer stays in CFIm59, returning at cleavage.
Only the additional terminal exon cohort uses this explicit route.
Exclude it from the lumped ACTB transcription supply. Assume prior
introns processed and terminal splicing complete by tail release.

Borrow the mammalian two-stage tail of l04_cpsf6 (PMC2755688) and
TAP exchange of l04_adar2. Compare NUDT21 at matched CPSF7 input for
Pol II termination and delayed ACTB reader engagement and translation.
For each upstream RNA count cut, primer, tailed, loaded or delivered
once. Every A10 primer costs 10 ATP, every completed tail 250 ATP
in total, yielding equal PPi. No hydrolysis attributed to NUDT21.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_adar2 as export, l04_cfim59 as site, l04_cpsf6 as cpa
from runs.expression_inventory import actb_mrna
from runs.nuclear_inventory import cell, nucleus


primer, tailed, loaded = states = tuple(
    cell.stock(nucleus, "actb_terminal_" + suffix, U) for suffix in ("a10", "a250", "tap")
)
parts: tuple[Component, ...] = (
    cpa.NuclearPolyadenylation(enzyme=cpa.papola, cut=site.upstream, primed=primer, ready=tailed,
                              binder=cpa.paxt.pabpn1, atp=cpa.energy.atp_c,
                              ppi=cpa.products.ppi).named("terminal_actb_papola"),
    export.HostDelivery(nuclear=tailed, receptor=export.tap.pair, loaded=loaded,
                        message=actb_mrna).named("terminal_actb_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
