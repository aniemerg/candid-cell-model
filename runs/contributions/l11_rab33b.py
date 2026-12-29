"""Compare both nucleotide forms of membrane RAB33B against WIPI2.

One optional membrane-associated Rab33B-GTP cohort hydrolyzes once.
Both forms can recruit ligase to PI3P-positive cargo. Count bound forms
in total Rab and ATG16L1 balances. Each closure retains one PI3P,
uses one charged LC3 and PE, and returns one ATG3 as in WIPI2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph
from runs.contributions.l09_pi3p import waiting, incorporated
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab33Recruitment(Component):
    source = (
        "Q9H082 RHEA:19669. PMC8496732 ATG16L1 binding Kd 95 nM "
        "GTP and 213 nM GDP. Assume one accessible site per ligase, "
        "100 nM per U, equal association and rapid patch sampling. "
        "Assume membrane retention after hydrolysis in this short pulse. "
        "Only free GTP-Rab resets at the MCC background 0.25/T scale. "
        "Water and protons buffered."
    )
    ligase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    high: Stock = reads_amount(U)
    low: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    bind_gtp = cycle(rate=capture * active * ligase,
                     per_cycle=[move(1, active, high), spend(1, ligase)])
    bind_gdp = cycle(rate=capture * spent * ligase,
                     per_cycle=[move(1, spent, low), spend(1, ligase)])
    release_gtp = cycle(rate=capture * (0.95 * U) * high,
                        per_cycle=[move(1, high, active), form(1, ligase)])
    release_gdp = cycle(rate=capture * (2.13 * U) * low,
                        per_cycle=[move(1, low, spent), form(1, ligase)])
    hydrolyze = cycle(rate=reset * active, per_cycle=[move(1, active, spent), form(1, pi)])


class RabPatchClosure(Component):
    source = (
        "PMC8496732 RAB33B recruitment to phagophores. Assume a WIPI2-"
        "independent subset with equal catalytic competence once bound. "
        "Borrow l09_phagophore 1 T unit lipidation and retain ligase."
    )
    high: Stock = reads_amount(U)
    low: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    seal = cycle(rate=activity * (high + low) * patch * charged * lipid,
                 per_cycle=[move(1, patch, closed), spend(1, charged), spend(1, lipid),
                            form(1, released), form(1, retained)], publish_extent=True)


active, spent, high, low = (
    cell.stock(cytosol, "phagophore_rab33b_" + state, U)
    for state in ("gtp", "gdp", "gtp_atg16l1", "gdp_atg16l1")
)
parts: tuple[Component, ...] = (
    Rab33Recruitment(ligase=ph.active, active=active, spent=spent, high=high, low=low, pi=phosphate_c),
    RabPatchClosure(high=high, low=low, patch=waiting, charged=ph.charged, lipid=ph.lipid,
                    closed=ph.closed, released=ph.atg3, retained=incorporated),
    Access(pool=waiting).named("rab33b_wipi2_patch_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, spent, high, low)}
