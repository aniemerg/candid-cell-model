"""Track a neighboring alphaEbeta7 contact on p120-positive CDH1.

Compare the fraction of mobile junctional sites reaching the original
actin route at equal Golgi input with and without an apposed integrin
cohort. Track trans-paired tails with and without alpha-catenin. Each
contains one epithelial CDH1, CTNNB1 and p120 and one opposing integrin.
Include the alpha-bearing subset in the CTNNA1 monomer balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cdh1_actin import sites, docked, contact
from runs.contributions.l12_ctnna1 import single
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransAdhesion(Component):
    source = (
        "R-HSA-265422 and PMC2132596 support direct binding across a "
        "human epithelial contact. Assume permissive divalent ions and "
        "one active opposing heterodimer per exposed cadherin. Restrict "
        "this pulse to sites outside existing actin contacts. Preserve "
        "alpha-catenin exchange on either side of trans binding. Assume "
        "equal extracellular kinetics with or without alpha, capture "
        "at 1/(U T) and release at 0.5/T as in l06_ank3."
    )
    ligand: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    partners = share(ligand, capacity=ceiling * ligand, grant=proportional)
    pairs = share(paired, capacity=ceiling * paired, grant=proportional)
    sites = share(recruited, capacity=ceiling * recruited, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * bare * ligand,
                 per_cycle=[spend(1, ligand), move(1, bare, paired)], publish_extent=True)
    leave = cycle(rate=off * paired, per_cycle=[form(1, ligand), move(1, paired, bare)])
    engage = cycle(rate=capture * full * ligand,
                   per_cycle=[spend(1, ligand), move(1, full, recruited)], publish_extent=True)
    detach = cycle(rate=off * recruited, per_cycle=[form(1, ligand), move(1, recruited, full)])
    recruit = cycle(rate=contact.docking * paired * alpha,
                    per_cycle=[spend(1, alpha), move(1, paired, recruited)])
    release = cycle(rate=contact.release * recruited,
                    per_cycle=[form(1, alpha), move(1, recruited, paired)])


# Opposing membrane indexed at the cell boundary. No integrin synthesis here.
external = cell.stock(cytosol, "opposing_active_itgae_itgb7", U)
paired = cell.stock(cytosol, "alphaebeta7_cdh1_p120_beta", U)
recruited = cell.stock(cytosol, "alphaebeta7_cdh1_p120_beta_alpha", U)
route = TransAdhesion(ligand=external, bare=sites, full=docked, paired=paired, recruited=recruited, alpha=single)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {external: 0 * U, paired: 0 * U, recruited: 0 * U}
