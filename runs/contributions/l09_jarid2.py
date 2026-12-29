"""Q92833. PMC7993630 cryo-EM supports joint recognition of
ubiquitylated nucleosomes by JARID2 and AEBP2. Assume one accessible
H2AK119ub site per recruited PRC2.2 in the pooled inventory. Count
the covered mark as unavailable for ZRF1 and erasure until release.
Keep EPOP reserved as in l07_aebp2. Compare H3K27 trimethylation
and SAM use at fixed H2AK119ub input. Individual tail colocalization
and promoter identity are unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_aebp2 as p
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, h2aub, nucleus
from runs.protein_turnover import degradation, synthesis


class Jarid2Recruitment(InhibitorBinding):
    source = (
        "Assume one JARID2 per accessible AEBP2 complex. Borrow "
        "1/(U T) capture and 2 T return from accessory exchange. "
        "Use 4 T for mark retention as for ZRF1. Restrict this "
        "cohort to productive encounters while tethered."
    )


free, assembled, held = (cell.stock(nucleus, name, U) for name in (
    "available_jarid2", "aebp2_jarid2_prc2", "h2ak119ub_aebp2_jarid2_prc2",
))
parts: tuple[Component, ...] = (
    Jarid2Recruitment(inhibitor=free, partner=p.active, bound=assembled).named("jarid2_prc2"),
    Jarid2Recruitment(inhibitor=assembled, partner=h2aub, bound=held,
                      release=0.25 / T).named("jarid2_anchor"),
    Access(pool=free).named("jarid2_access"),
    Access(pool=p.active).named("ezh2_aebp2_access"),
    Access(pool=assembled).named("jarid2_prc2_access"),
    *(p.AebpTransfer(enzyme=held, site=site, product=product, donor=p.sam, spent=p.sah)
      .named("jarid2_" + label) for label, site, product in (
          ("mono", p.unmarked, p.me1), ("di", p.me1, p.me2), ("tri", p.me2, p.marked),
      )),
    synthesis(free, 0 * U / T, source="Optional nuclear pulse as for AEBP2."),
    degradation(free, 0.05 / T, source="Borrow 20 T free lifetime from AEBP2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, assembled, held)}
