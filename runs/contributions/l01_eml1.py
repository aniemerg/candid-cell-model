"""Three-site soluble tubulin partition on a preformed EML1 trimer.

O00423, PMID 24706829 Fig 2E supports soluble alpha/beta dimer
association with the EML1 TAPE domain. PMID 25740311 supports EML
trimerization. Test the accessible soluble fraction with one equivalent
site per chain. Exclude simultaneous lattice attachment. Compare
IFT74 loading and gamma-ring incorporation at fixed tubulin and
varied EML1. Count three EML1 chains per state and zero to three
alpha/beta dimers according to occupancy. Nucleotide stays with each
dimer. No change to existing polymer or EML4 stoichiometry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TAPEContact(Component):
    source = (
        "Independent-site assumption. Weight 1 T unit-input capture "
        "by vacancies and 2 T release by occupied sites. Use the "
        "existing soluble tubulin allocation. Hold trimer number fixed."
    )
    lower: Stock = reads_amount(U)
    upper: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    vacancies = parameter(1, nonnegative=True)
    occupied = parameter(1, nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=vacancies * bind * lower * dimer,
                    per_cycle=[move(1, lower, upper), spend(1, dimer)])
    release = cycle(rate=occupied * off * upper,
                    per_cycle=[move(1, upper, lower), form(1, dimer)])


states = tuple(cell.stock(cytosol, f"eml1_trimer_{i}_dimers", U) for i in range(4))
parts: tuple[Component, ...] = (
    *(TAPEContact(lower=states[i], upper=states[i+1], dimer=soluble,
                  vacancies=3-i, occupied=i+1).named(f"eml1_binding_{i+1}") for i in range(3)),
    *(Access(pool=states[i], ceiling=4 / T).named(f"eml1_access_{i}") for i in (1, 2)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
