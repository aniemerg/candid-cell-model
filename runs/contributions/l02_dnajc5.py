"""Q9H3Z4. PMID 27452402 describes the Ser10 conformational
switch. PMID 11604405 reports about tenfold lower syntaxin binding
after PKA phosphorylation in exocytosis work including chromaffin
cells. Select STX1A in the neuronal terminal model. Assume an
accessible vesicle-associated CSP cohort and exclusive syntaxin
occupancy relative to SNARE templating. HSPA8 chaperoning of SNAP25
by both free forms is in l02_dnajc5_snap25.

At matched SNAP25 and VAMP2, vary active PKA and compare Munc18
templating. Both complexes retain one syntaxin and one CSP. Each
transfer yields one ADP. Assume no phosphate reversal over the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_zdhhc17 import syntaxin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CspSwitch(CadherinTailTransfer):
    source = "Assume phosphorylation of free CSP at 1/(U T) with 1 U ATP midpoint."


class CspContact(ProteoglycanRetention):
    source = (
        "Borrow Munc18 unit encounter scale and 2 T residence. "
        "Assign the assay shift entirely to capture as a sensitivity "
        "case. No measured on-rate inferred."
    )


free, marked, held, held_p = states = tuple(cell.stock(cytosol, "terminal_dnajc5_" + name, U)
                                          for name in ("free", "p10", "stx1a", "p10_stx1a"))
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional terminal CSP delivery."),
    CspSwitch(kinase=pka, before=free, after=marked, atp=atp_c, adp=adp_c),
    *(part for label, pool, bound, k in (("free", free, held, 1), ("p10", marked, held_p, 0.1))
      for part in (
          Access(pool=pool).named("csp_access_" + label),
          CspContact(core=pool, partner=syntaxin, bound=bound, capture=k / (U * T),
                     off=0.5 / T).named("csp_contact_" + label),
          degradation(pool, 0.05 / T, source="Assume Munc18-like 20 T unbound lifetime."),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
