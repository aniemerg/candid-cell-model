"""Rab5-docked VPS34-p150 rewrites early endosomal PI into PI3P.

At matched early PI from Sac2 or myotubularin action compare PI
recycled to the surface with PI3P kept for SARA, KIF16B and PIKfyve
across kinase supply, free MTM1 and PI-loaded PITPNA. Each PI3P costs
one early PI and one ATP. Count the kinase once in soluble plus docked.
Implemented without execution. No behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_pitpna import bound_pi
from runs.contributions.l08_mcc import early
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_mtm1 import active as mtm1
from runs.contributions.l11_inpp4a import product
from runs.contributions.l11_inpp5f import cleared
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RabDocking(Component):
    source = (
        "R-HSA-1675939 catalyst set PIK3C2A or PIK3C3:PIK3R4. Select "
        "the Q8NEB9 Q99570 heterodimer. PMID 7628435 (measured, human "
        "cells): the PtdIns-specific kinase is complexed with p150. "
        "PMID 17651088 (measured, human cells): hVPS15/hVPS34 forms "
        "mutually exclusive complexes with Rab5, Rab7 or MTM1 through "
        "the p150 WD40 domain. Read l08_mcc Rab5-positive membrane and "
        "free MTM1 without consuming either. Assume competitive "
        "occupancy with equal 1 U midpoints, 1/T arrival at saturating "
        "Rab5, 2 T residence, loss only while soluble and 2/T access "
        "to the soluble pool. The MTM1-held and Rab7-held complexes "
        "are not stocks here, and the late unit stays in l06_hunk. "
        "BECN1 and UVRAG are not resolved. PIK3C2A keeps its pit and "
        "TGN cohorts and reaches early PI3P through INPP4A. Its copies "
        "and half-life (PMID 35579278 row 2027, PMID 29449567 row 3426) "
        "are cited in l11_pik3c2a and are not transferred to PIK3C3, "
        "whose abundance here is assumed."
    )
    soluble: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    rival: Stock = reads_amount(U)
    arrival = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(soluble, capacity=ceiling * soluble, grant=proportional)
    bind = cycle(rate=arrival * soluble * rab / (1 * U + rab + rival),
                 per_cycle=[move(1, soluble, docked)], publish_extent=True)
    leave = cycle(rate=release * docked, per_cycle=[move(1, docked, soluble)])


class EarlyPiThreeKinase(Component):
    source = (
        "RHEA:12709 PI + ATP = PI3P + ADP. PMID 7628435 no activity "
        "on PtdIns4P or PtdIns(4,5)P2, so early PI is the only "
        "substrate. PMID 8999962 (measured, recombinant human, in "
        "vitro): p150 raises kinase activity 2-fold and PI transfer "
        "protein raises the complex a further 3-fold. The unit "
        "turnover absorbs the p150 gain. Read PI-loaded PITPNA for the "
        "further gain with an assumed 1 U midpoint. The origin of the "
        "presented lipid is not resolved, so the pocket is not "
        "debited. Assume 1/(U T) at unit early PI and borrow the class "
        "II 0.12 U ATP midpoint of l11_pik3c2b, not measured for "
        "PIK3C3. Divalent cation and protons buffered. The catalyst "
        "is retained."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    presenter: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    write = cycle(rate=activity * enzyme * lipid * atp / (atp + 0.12 * U)
                  * (1 + gain * presenter / (1 * U + presenter)),
                  per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


soluble = cell.stock(cytosol, "recruitable_pik3c3_pik3r4", U)
docked = cell.stock(cytosol, "rab5_bound_pik3c3_pik3r4", U)
parts: tuple[Component, ...] = (
    RabDocking(soluble=soluble, docked=docked, rab=early, rival=mtm1).named("l11_pik3c3_rab5_docking"),
    EarlyPiThreeKinase(enzyme=docked, lipid=cleared, product=product, presenter=bound_pi,
                       atp=atp_c, adp=adp_c).named("l11_pik3c3_early_pi3p"),
    synthesis(soluble, 0.05 * U / T, source="Assume a sustained unit recruitable cohort, as for l10_mtm1."),
    degradation(soluble, 0.05 / T, source="Borrow the 20 T endosomal lipid enzyme lifetime."),
)
start: dict[Stock, Quantity] = {soluble: 1 * U, docked: 0 * U}
