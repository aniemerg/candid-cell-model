"""Temporary nuclear capture of an intact Pol alpha primase cohort.

CPX-2129 Description and ECO:0000353 support CST and ssDNA binding.
PMCID PMC9371972, cryo-EM of human CST with Pol alpha primase, supports
a recruitment state preceding initiation. Represent that state, separate
from productive occupancy of other templates. No telomere copying or
inference about the sequence of a template. Assume 1:1 recruitment units,
constant availability of recruitment sites and return of both intact
partners upon dissociation. Only free CST turns over.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l06_primosome import active
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PrimaseRecruitment(Component):
    source = (
        "Assume recruitment and release on a one T scale at unit free "
        "amounts. Protection from turnover while associated is hypothetical."
    )
    recruiter: Stock = reads_amount(U)
    primase: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(recruiter, capacity=ceiling * recruiter, grant=proportional)
    available = share(primase, capacity=ceiling * primase, grant=proportional)
    capture = cycle(
        rate=association * recruiter * primase,
        per_cycle=[spend(1, recruiter), spend(1, primase), form(1, complexed)],
        publish_extent=True,
    )
    separate = cycle(
        rate=release * complexed,
        per_cycle=[spend(1, complexed), form(1, recruiter), form(1, primase)],
        publish_extent=True,
    )


cst = cell.stock(nucleus, "free_cst", U)
bound = cell.stock(nucleus, "cst_pol_alpha_primase", U)
recruitment = PrimaseRecruitment(recruiter=cst, primase=active, complexed=bound)
parts: tuple[Component, ...] = (
    recruitment,
    synthesis(cst, 0.01 * U / T, source="Assume assembly balances free CST loss initially."),
    degradation(cst, 0.1 / T, source="Assume 10 T mean free lifetime."),
)
# Start with free CST matched to the 0.1 U primosome cohort.
start: dict[Stock, Quantity] = {cst: 0.1 * U, bound: 0 * U}
