"""Compare free PKA after a cAMP pulse with and without NPR2 input.
Track both hydrolysis products, including GUK1 conversion of GMP to GDP.
No conversion between adenine and guanine nucleotides.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_c2cd5 import akt2
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l10_cyclase import cgmp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InsulinPdePriming(Component):
    source = (
        "PMC84592, insulin-responsive mouse Ser273. Use human Ser295 "
        "and assume adipocyte AKT2 is the accessible isoform. Match "
        "AKT2 activation 1/T at unit enzyme and ATP. Assume effective "
        "2 T phosphate residence including phosphatase access. Count "
        "one retained phosphate until reset. No obligatory lipolysis effect."
    )
    kinase: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * basal * atp,
                 per_cycle=[move(1, basal, marked), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=reset * marked, per_cycle=[move(1, marked, basal), form(1, pi)])


class DualCyclicHydrolase(Component):
    source = (
        "Q13370 RHEA:14653, PMID 14592490. PMC2709600 reviews PDE3 "
        "substrate competition with ~10-fold greater cAMP Vmax. Borrow "
        "this family ratio for membrane PDE3B. Assume rapid access from "
        "cytosol, equal unit half-scales and 1/T maximum cAMP turnover "
        "on the PDE1A scale. Buffered water, divalent metals and protons. "
        "Use two unit hazards for cGMP access shared with PDE1A."
    )
    enzyme: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    adenyl: Stock = reads_amount(U)
    guanyl: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    ka = parameter(1 * U, within=(0.001, 1000))
    kg = parameter(1 * U, within=(0.001, 1000))
    vmax_per_site = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(guanyl, capacity=ceiling * guanyl, grant=proportional)
    # Borrow the ~1.5-fold insulin effect on membrane PDE activity
    # (PMC84592) as a per-mark gain for both substrates, an assumption.
    gain = parameter(1.5, nonnegative=True)
    _capacity = vmax_per_site * (enzyme + gain * primed) / (1 + adenyl / ka + guanyl / kg)
    clear_a = flow(source=adenyl, target=amp, rate=_capacity * adenyl / ka, publish_total=True)
    clear_g = flow(source=guanyl, target=gmp, rate=0.1 * _capacity * guanyl / kg, publish_total=True)


active = cell.stock(cytosol, "membrane_active_pde3b", U)
marked = cell.stock(cytosol, "membrane_pde3b_ps295", U)
parts: tuple[Component, ...] = (
    DualCyclicHydrolase(enzyme=active, primed=marked, adenyl=camp, guanyl=cgmp, amp=amp, gmp=gmp),
    InsulinPdePriming(kinase=akt2, basal=active, marked=marked, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=active).named("basal_pde3b_access"),
    synthesis(active, 0 * U / T, source="Optional basal PDE3B input. Assume loss only after reset."),
    degradation(active, 0.05 / T, source="Borrow PDE1A active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
