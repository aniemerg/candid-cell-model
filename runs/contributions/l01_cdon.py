"""R-HSA-375140. CDON binds a promyogenic N-cadherin contact.

PMID 12634428 reports CDO and N-cadherin association in myoblasts
and beta-catenin in these complexes. Select the CTNNA1 alternative
and one accessible cis contact per CDH2 on a permissive contact face.
Supply CDH2 on this cell, distinct from apposed sites for ASTN1.
Assume CTNNB1 then CTNNA1 then CDON binding with reverse disassembly.
Leave p120, BOC and trans adhesion permissive. No differentiation rate
or hepatocyte abundance transferred to the myoblast pulse.

At fixed CDH2 compare CTNNA1 dimerization and beta-catenin availability
for nuclear import across CDON inputs. Every assembled state retains
one CDH2 and one CTNNB1. The last two also retain one CTNNA1 and
the final state one CDON.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cdh11_core import TailCapture
from runs.contributions.l06_ank3 import beta
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ctnna1 import single
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MyoblastContact(TailCapture):
    source = "Borrow the CDH11 beta contact scale 1/(U T) and 2 T residence for all three steps."


cadherin, pair, core, cdon, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_cdh2", "cdh2_ctnnb1", "cdh2_ctnnb1_ctnna1", "surface_cdon", "cdon_cdh2_ctnnb1_ctnna1",
))
parts: tuple[Component, ...] = (
    MyoblastContact(tail=cadherin, adaptor=beta, occupied=pair).named("cdh2_beta"),
    MyoblastContact(tail=pair, adaptor=single, occupied=core).named("cdh2_alpha"),
    MyoblastContact(tail=core, adaptor=cdon, occupied=held).named("cdh2_cdon"),
    Access(pool=pair).named("cdh2_beta_access"),
    Access(pool=core).named("cdh2_core_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
