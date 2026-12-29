"""Follow an optional free ubiquitin pulse to the USE1 thioester.

R03 A0AVT1 GO:0004839 (IEA 2351) and GO:0005829 (IDA 2369).
Jin et al., doi:10.1038/nature05902, human E1 preferences in vitro and
USE1 charging in cultured cells. Preserve E2 identity. Do not assign this
single activated ubiquitin to generic downstream donor packages whose
E2 partners and chain lengths are unknown. No FAT10 in this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UbiquitinActivation(Component):
    source = (
        "Reactome R-HSA-8865090, 8865098 and 8852127 (inferred from UBA1). "
        "PMID 22427669 Table 3, purified UBA6 with ubiquitin, thioester "
        "formation 1.0 +/- 0.20 per second, slower than adenylation. Borrow "
        "ordering only. Assume both adenylations 2/T at unit substrates, "
        "thioester 1/T. Assume USE1 transfer at unit acceptor 2/T from "
        "double-loaded enzyme, residual 0.2/T from singly loaded. Ignore "
        "reverse reactions, buffer Mg and protons. Bound forms protected."
    )
    free: Stock = reads_amount(U)
    ubiquitin: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    closure = parameter(1 / T, nonnegative=True)
    residual = parameter(0.2 / (U * T), nonnegative=True)
    activation = parameter(2 / (U * U * T), nonnegative=True)
    transfer = parameter(2 / (U * T), nonnegative=True)
    charge = cycle(
        rate=activation * free * ubiquitin * atp,
        per_cycle=[spend(1, free), spend(1, ubiquitin), spend(1, atp),
                   form(1, intermediate), form(1, ppi)],
        publish_extent=True,
    )
    thioester = cycle(
        rate=closure * intermediate,
        per_cycle=[spend(1, intermediate), form(1, loaded), form(1, amp)],
        publish_extent=True,
    )
    reload = cycle(
        rate=activation * loaded * ubiquitin * atp,
        per_cycle=[spend(1, loaded), spend(1, ubiquitin), spend(1, atp),
                   form(1, double), form(1, ppi)],
        publish_extent=True,
    )
    exchange = cycle(
        rate=transfer * double * acceptor,
        per_cycle=[spend(1, double), spend(1, acceptor), form(1, intermediate), form(1, charged)],
        publish_extent=True,
    )
    handoff = cycle(
        rate=residual * loaded * acceptor,
        per_cycle=[spend(1, loaded), spend(1, acceptor), form(1, free), form(1, charged)],
        publish_extent=True,
    )


uba6 = cell.stock(cytosol, "active_uba6", U)
ubiquitin = cell.stock(cytosol, "free_ubiquitin", U)
intermediate = cell.stock(cytosol, "uba6_ub_adenylate", U)
double = cell.stock(cytosol, "ub_uba6_ub_adenylate", U)
loaded = cell.stock(cytosol, "uba6_ubiquitin", U)
use1 = cell.stock(cytosol, "free_ube2z", U)
charged = cell.stock(cytosol, "ube2z_ubiquitin", U)
activation = UbiquitinActivation(free=uba6, ubiquitin=ubiquitin, loaded=loaded, acceptor=use1,
                                 intermediate=intermediate, double=double,
                                 charged=charged, atp=atp_c, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (
    activation,
    Access(pool=loaded).named("uba6_thioester_access"),
    *(synthesis(s, 0.1 * U / T, source="Assume steady replacement at 1 U idle enzyme.")
      for s in (uba6, use1)),
    *(degradation(s, 0.1 / T, source="Assume free lifetime 10 T, slower than transfer.")
      for s in (uba6, use1)),
    Access(pool=uba6).named("uba6_access"), Access(pool=use1).named("use1_access"),
)
# Initially idle enzymes and no extra ubiquitin pulse.
start: dict[Stock, Quantity] = {
    intermediate: 0 * U, double: 0 * U,
    uba6: 1 * U, use1: 1 * U, ubiquitin: 0 * U, loaded: 0 * U, charged: 0 * U,
}
