"""Follow a separate limit-dextrin pulse through cytosolic glucose trapping.

Each starting branch counts four glucosyl residues. Three extend existing
acceptor chains and one is liberated as glucose. In the isolated pulse,
4 * branches + stubs + new glycogen residues + free glucose + G6P counts
all glucosyl units. Account separately for GLUT4 exchange and any GYS input.
Assume ample acceptor ends. No direct use of the ER ADPGK substrate pool.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend,
)
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_fbp2 import f6p
from runs.contributions.l10_khk import fructose
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_glycogen import glycogen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Debranching(Component):
    source = (
        "R03 P35573 GO:0004134 and GO:0004135 EXP 248614 and 248620. "
        "PMID 8611536 enzymology supports maltotriosyl transfer before stub "
        "hydrolysis. Use the same active AGL for both activities. Assume "
        "independent dilute sites and average waits of 1 T at unit enzyme."
    )
    active: Stock = reads_amount(U)
    branch: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    linear: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    move = cycle(
        rate=transfer * active * branch,
        per_cycle=[spend(1, branch), form(1, stub), form(3, linear)], publish_extent=True,
    )
    release = flow(source=stub, target=sugar, rate=hydrolysis * active * stub, publish_total=True)


class GlucoseTrapping(Component):
    # MAR04319. Diggle et al. 2009 and Grossbard & Schimke 1966
    # support weaker fructose affinity in hexokinases I-III.
    # Choose 0.1 and 5 mM (1 mM/U as in KHK), equal maximal rates
    # and retain the old dilute glucose slope. Compare F6P supply
    # to PFKL against fructose-1-P supply to ALDOB. Each costs 1 ATP.
    source = (
        "Human HK1 UniProt P19367 catalytic activity and product inhibition "
        "(PMID 1637300). Borrow human erythrocyte competitive Ki ratio "
        "(PMID 911866, G6P 10.8 vs F6P 160 micromolar) and partial Pi "
        "relief. Assume equal hexose scaling, Mg and H+ buffered, half "
        "inhibition at 1 U G6P in the dilute ATP limit. Assume 1 U "
        "midpoints for ATP and Pi and residual half sensitivity with Pi. "
        "Omit direct high Pi inhibition in this released Pi regime. "
        "Share up to two cytosolic glucose pools per T with GLUT4 efflux."
    )
    active: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    isomer: Stock = reads_amount(U)
    ketose: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    # sugar shares the allocation published by l08_trarg1.
    _feedback = inhibition * (product + (10.8 / 160) * isomer) * (1 * U + 0.5 * pi) / (1 * U + pi)
    glucose_half = parameter(0.1 * U, within=(0.001, 1000))
    fructose_half = parameter(5 * U, within=(0.001, 1000))
    _common = (2 * activity * active * donor * glucose_half
               / (1 + donor / (1 * U) + _feedback)
               / (1 + sugar / glucose_half + ketose / fructose_half))
    fructose_trap = cycle(
        rate=_common * ketose / fructose_half,
        per_cycle=[spend(1, ketose), spend(1, donor), form(1, isomer), form(1, released)],
        publish_extent=True,
    )
    trap = cycle(
        rate=_common * sugar / glucose_half,
        per_cycle=[spend(1, sugar), spend(1, donor), form(1, product), form(1, released)],
        publish_extent=True,
    )


agl = cell.stock(cytosol, "active_agl", U)
hk1 = cell.stock(cytosol, "active_hk1", U)
branch = cell.stock(cytosol, "limit_dextrin_four_residue_branches", U)
stub = cell.stock(cytosol, "glycogen_single_residue_stubs", U)
g6p = cell.stock(cytosol, "glucose_6_phosphate", U)
debranch = Debranching(active=agl, branch=branch, stub=stub, linear=glycogen, sugar=glucose)
kinase = GlucoseTrapping(active=hk1, sugar=glucose, product=g6p, donor=atp_c, released=adp_c,
                         isomer=f6p, pi=phosphate_c, ketose=fructose)
parts: tuple[Component, ...] = (
    debranch, kinase,
    # Loss shares free HK1 with precursor pairing in l02_cox11_hk1.
    Access(pool=hk1).named("active_hk1_access"),
    *(part for enzyme in (agl, hk1) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Effective supply balances loss at unit activity."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T protein lifetime, slow relative to pulse."),
    )),
)
# A synthetic limit-dextrin cohort with no prior trimming or trapped glucose.
start: dict[Stock, Quantity] = {agl: 1 * U, hk1: 1 * U, branch: 1 * U, stub: 0 * U, g6p: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_agl = measured_lifetime("AGL", agl)
parts = life_agl.renew(parts)
start.update(life_agl.start)
