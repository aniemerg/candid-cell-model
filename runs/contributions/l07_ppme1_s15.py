"""S15 distinguishes a reversible PP2A substrate state of PME-1.

PMID 24841198 associates CaMKI activation with S15 phosphorylation
and implicates PP2A in the reset. Select the active calcium-CaM
kinase with rapid access to nuclear PME-1. Use methylated B55 as
a representative PP2A heterotrimer. Omit SIK2 gating. A change
in esterase activity is uncertain (see also PMC11098961), so retain
matched free enzyme rates on both A/C core and B55. Only S15-P
can engage the reset branch. Assume a transient enzyme-substrate
complex inaccessible to methyl ester hydrolysis while occupied.

At equal LCMT1 and B55 compare absent and active CaMKI. Follow
methylated holoenzyme held during reset and methanol release.
One ATP supplies the mark and one phosphate returns on reset.
Count the encounter once in PME-1, B55, methylated A/C and
phosphate balances. Demethylation retains S15 until reset or loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_ppme1 as e, l09_lcmt1 as pp
from runs.contributions.l06_camk1 import active
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Pme1Transfer(CadherinTailTransfer):
    source = "PMID 24841198. Assume 1/(U T) CaMKI transfer and 1 U ATP midpoint."


class Pme1Exchange(Component):
    source = "Borrow B56 unit reset scale and 1 T encounter lifetime, water and Pi exchange buffered."
    marked: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    edited: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=bind * holo * marked,
                    per_cycle=[spend(1, holo), move(1, marked, held)])
    reset = cycle(rate=off * held, per_cycle=[move(1, held, plain), form(1, holo), form(1, pi)])
    erase_core = cycle(rate=pp.editing.hydrolysis * marked * methyl,
                       per_cycle=[move(1, methyl, core), form(1, alcohol)])
    erase_holo = cycle(rate=pp.editing.hydrolysis * marked * holo,
                       per_cycle=[move(1, holo, edited), form(1, alcohol)])


marked = cell.stock(nucleus, "ppme1_ps15", U)
held = cell.stock(nucleus, "ppme1_ps15_b55_reset", U)
parts: tuple[Component, ...] = (
    Pme1Transfer(kinase=active, before=pp.pme1, after=marked, atp=atp_c, adp=adp_c),
    e.Access(pool=pp.pme1).named("ppme1_plain_access"),
    e.Access(pool=marked).named("ppme1_marked_access"),
    Pme1Exchange(marked=marked, plain=pp.pme1, holo=pp.holo, held=held, pi=phosphate_c,
                 methyl=pp.modified, core=pp.core, edited=e.edited, alcohol=pp.alcohol),
    degradation(marked, 0.1 / T, source="Retain 10 T lifetime of free PME-1."),
)
start: dict[Stock, Quantity] = {marked: 0 * U, held: 0 * U}
