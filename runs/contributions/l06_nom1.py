"""Q5C9Z4, PMID 17965019. Human NOM1 recruits PP1alpha into nucleoli.

Resolve an accessible NOM1 cohort in the nuclear compartment. As for
PNUTS assume fast transit from and to the existing PPP1CA pool, with
one phosphatase unavailable for PNUTS-dependent Pol II recycling and
SHOC2 assembly per occupied site. Nucleolar substrates unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_shoc2 import ppp1ca
from runs.nuclear_inventory import cell, nucleus


class NucleolarTargeting(Component):
    source = (
        "Borrow l04_pnuts 1 T unit-pool assembly and 2 T residence "
        "in the absence of a measured partition coefficient. Treat "
        "NOM1 sites as stable over this short redistribution interval."
    )
    phosphatase: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=association * phosphatase * site,
                    per_cycle=[spend(1, phosphatase), spend(1, site), form(1, occupied)],
                    publish_extent=True)
    recycle = cycle(rate=release * occupied,
                    per_cycle=[spend(1, occupied), form(1, phosphatase), form(1, site)])


free = cell.stock(nucleus, "free_nom1", U)
bound = cell.stock(nucleus, "nucleolar_nom1_ppp1ca", U)
parts: tuple[Component, ...] = (NucleolarTargeting(phosphatase=ppp1ca, site=free, occupied=bound),)
# Illustrative minority of initial PP1alpha, matching the lower PNUTS comparison.
start: dict[Stock, Quantity] = {free: 0.1 * U, bound: 0 * U}
