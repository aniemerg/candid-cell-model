"""R-HSA-1912416. Human keratinocyte studies PMIDs 17353266
and 20442780 support a positive p53 response and overlapping KLF4
and Sp3 repression. Select this context with competent NOTCH1
footprints and no cyclin D1 or E2F pulse. Model mutually exclusive
effective promoter states without claiming a shared DNA contact.
Borrow SFN accessibility and residence, and existing NOTCH1 Pol II
weight on the p53-occupied fraction. At fixed promoter total and
p53 compare immediate transcription with delayed suppression by
the existing MIR34 route. Include p53, KLF4 and Sp3 on other genes
when balancing their pools.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l05_notch1 as n, l05_sp3 as sp, l07_jup as sf, l07_klf4 as klf
from runs.contributions import transcription as tx
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.nuclear_inventory import cell, nucleus


p53_site, klf_site, sp_site = (
    cell.stock(nucleus, "notch1_promoter_" + label, U) for label in ("p53", "klf4", "sp3")
)
parts: tuple[Component, ...] = (
    *(sf.SFNBinding(free=protein, vacant=n.vacant, bound=site,
                    opened=ac.opened, closed=ac.closed).named("notch1_bind_" + name)
      for name, protein, site in (("p53", sf.p53, p53_site), ("klf4", klf.factor, klf_site),
                                  ("sp3", sp.free, sp_site))),
    OccupiedCadherin(bound=p53_site, opened=ac.opened, closed=ac.closed,
                     productive=ac.productive, actb=tx.actb_available,
                     aldh2=tx.aldh2_available, rna=n.precursor).named("notch1_p53_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (p53_site, klf_site, sp_site)}
