"""CORUM 6381. PMID 15661758 reports p130Cas and PYK2 with
nephrocystin-4. PMID 11493697 supports NPHP1-dependent PYK2 Y402
phosphorylation. Test a renal epithelial assembly linking this to
PYK2-dependent Cas marking as in mesangial cells (PMID 19086031).
Use the adhesion kinase pulse with ET-1 absent. Colocalization,
assembly order and net transfer to Cas are hypotheses.

Compare SH2D3C recruitment as NPHP4 varies. Binary, ternary and
active states each retain NPHP1 and NPHP4. Ternary and active hold
one unmodified BCAR1. Active also stores PYK2 with one phosphate.
On completion return the binary and kinase, releasing phosphate and
one separately marked Cas for the existing PTPN12 route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, spend, form, parameter, reads_amount
from runs.contributions.l01_pyk2_cas import kinase, bare, cas, atp_c, adp_c
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NephrocystinContact(BAF45Binding):
    source = "One site per partner, assume 1/(U T) capture and 2 T adhesion residence."


class LocalPyk(Component):
    source = (
        "Assume simultaneous PYK2 recruitment and Y402 priming at "
        "unit hazard 1/T. Model Src-permissive Cas transfer at "
        "1/(U T) on the loaded complex. Assume rapid buffered "
        "phosphatase reset of released PYK2 and protected kinase "
        "while bound. No obligatory role in other PYK2 activation."
    )
    enzyme: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    prime = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=prime * enzyme * client * atp,
                     per_cycle=[move(1, client, loaded), spend(1, enzyme), move(1, atp, adp)])
    mark = cycle(rate=turnover * loaded * atp, publish_extent=True,
                 per_cycle=[move(1, loaded, scaffold), form(1, product), form(1, enzyme),
                            move(1, atp, adp), form(1, pi)])


one, four, binary, ternary, active = states = tuple(cell.stock(cytosol, name, U) for name in (
    "adhesion_nphp1", "adhesion_nphp4", "adhesion_nphp1_nphp4",
    "nphp1_nphp4_bcar1", "nphp1_nphp4_bcar1_pyk2_py402",
))
parts: tuple[Component, ...] = (
    NephrocystinContact(scaffold=one, partner=four, assembled=binary).named("nphp1_nphp4_contact"),
    NephrocystinContact(scaffold=binary, partner=bare, assembled=ternary).named("nephrocystin_cas"),
    LocalPyk(enzyme=kinase, scaffold=binary, client=ternary, loaded=active,
             product=cas, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=binary).named("adhesion_nephrocystin_access"),
    Access(pool=ternary).named("nephrocystin_cas_access"),
    Access(pool=kinase).named("adhesion_pyk2_access"),
    # Free NPHP1 and NPHP4 are also drawn by the Cas-first order in l05_nphp1.
    Access(pool=one).named("adhesion_nphp1_access"),
    Access(pool=four).named("adhesion_nphp4_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
