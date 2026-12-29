"""Free MTM1 clears early endosomal PI3P unless VPS34-p150 holds it.

At matched early PI3P and PIKfyve compare early PI3P and PI5P with
free MTM1 present or held, and Rab5 docking of the kinase with MTM1
present or absent. Count MTM1 once in free, MTMR12-paired and
kinase-held, and the kinase once in soluble, docked and MTM1-held.
Each hydrolysis keeps one lipid backbone and releases one phosphate.
Implemented without execution. No behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_mtm1 import Myotubularin, active as mtm1
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_early_mtmr2 import pair, remaining
from runs.contributions.l11_inpp4a import product
from runs.contributions.l11_inpp5f import cleared
from runs.contributions.l11_pik3c3 import soluble
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KinaseHold(Component):
    source = (
        "R-HSA-1676141 catalyst set MTM1, MTMR2 or MTMR4. Select free "
        "Q13496. PMID 17651088 (measured, human cells): membrane-bound "
        "MTM1 binds the p150 WD40 domain of hVPS15/hVPS34, exclusive "
        "of Rab5 and Rab7. PMID 18524850 (measured): this binding "
        "inactivates the phosphatase and keeps the kinase from Rab "
        "activators. So the held complex neither hydrolyzes nor docks. "
        "No affinity was measured. Assume 1:1, a 1 U dissociation "
        "midpoint from 0.5/(U T) association and 2 T residence, and "
        "loss of either partner only while free. Only free MTM1 binds, "
        "the MTMR12-paired form is assumed not to. Policies for free "
        "MTM1 and soluble kinase stay with l10_mtm1 and l11_pik3c3."
    )
    phosphatase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * phosphatase * kinase,
                 per_cycle=[spend(1, phosphatase), spend(1, kinase), form(1, held)],
                 publish_extent=True)
    release = cycle(rate=dissociation * held,
                    per_cycle=[spend(1, held), form(1, phosphatase), form(1, kinase)])


class EarlyMyotubularin(Myotubularin):
    source = (
        "R-HSA-1676141 RHEA:12316 at the early endosome membrane. "
        "PMID 18524850 (measured, siRNA): MTM1 depletion raises PI3P "
        "on early endosomes, MTMR2 depletion on late endosomes. "
        "PMID 11733541 recombinant myotubularin and MTMR2 have "
        "indistinguishable PI3P activity, and myotubularin modulates "
        "endosomal PI3P in cells. Borrow the l10_mtm1 law unchanged "
        "for the early membrane, with its 39:17 Km ratio, 1/T turnover "
        "and PI(3,5)P2-dependent recruitment read from the "
        "l11_early_mtmr2 early pool. The early recruitment mechanism "
        "is not resolved in these sources. Free enzyme is read by both "
        "membranes as dilute recruitment, valid while the recruited "
        "fraction is small. MTMR2 early action stays in "
        "l11_early_mtmr2, MTMR4 is not modeled. Niu 2022 hepatocyte "
        "MTM1 total 6.88e4 copies/cell (EV2 Tab3 row 5472), no "
        "membrane split or copies/U, so no amount is set from it."
    )


held = cell.stock(cytosol, "mtm1_bound_pik3c3_pik3r4", U)
parts: tuple[Component, ...] = (
    KinaseHold(phosphatase=mtm1, kinase=soluble, held=held).named("l11_mtm1_vps34_hold"),
    EarlyMyotubularin(enzyme=mtm1, mono=product, bis=pair, pi=phosphate_c,
                      five=remaining, plain=cleared).named("l11_mtm1_early_endosome"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
