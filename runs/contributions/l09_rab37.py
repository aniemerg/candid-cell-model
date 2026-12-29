"""A GTP-bound RAB37 route into the shared LC3 ligase pool.

Q96AX2 RHEA:19669. DOI 10.1038/s41418-017-0023-1 reports GTP-
dependent ATG5 binding and enhanced ATG12–ATG5–ATG16L1 assembly
in human cells. Assume a vesicle-facing RAB37 samples exposed
conjugate, accelerating capture of ATG16L1 in competition with
ATG16L2. Leave the basal RAB37-independent reaction intact.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_atg7 import conjugate, atg16
from runs.contributions.l09_phagophore import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Rab37Assembly(Component):
    source = (
        "Assume rapid GDP release, unit loading and basal hydrolysis "
        "scales. Couple one hydrolysis to successful recruitment, using "
        "the 3/(U T) l09_atg7 rate at 1 U Rab-GTP. No absolute GTP "
        "requirement for assembly. Buffer water and protons."
    )
    empty: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(1 / T, nonnegative=True)
    capture = parameter(3 / (U * U * T), nonnegative=True)
    bind = cycle(rate=loading * empty * gtp, per_cycle=[move(1, empty, loaded), spend(1, gtp)])
    hydrolyze = cycle(rate=basal * loaded,
                      per_cycle=[move(1, loaded, empty), form(1, gdp), form(1, pi)])
    recruit = cycle(
        rate=capture * loaded * cargo * partner,
        per_cycle=[move(1, loaded, empty), form(1, gdp), form(1, pi),
                   spend(1, cargo), spend(1, partner), form(1, assembled)],
        publish_extent=True,
    )


idle = cell.stock(cytosol, "vesicle_rab37_exchange_ready", U)
loaded = cell.stock(cytosol, "vesicle_rab37_gtp", U)
route = Rab37Assembly(empty=idle, loaded=loaded, gtp=gtp, gdp=gdp, pi=phosphate_c,
                      cargo=conjugate, partner=atg16, assembled=active)
parts: tuple[Component, ...] = (
    route, Access(pool=atg16).named("free_atg16l1_access"),
    Access(pool=idle).named("rab37_access"), Access(pool=loaded).named("rab37_gtp_access"),
    synthesis(idle, 0 * U / T, source="Optional vesicle cohort as for RAB33B."),
    degradation(idle, 0.1 / T, source="Assume 10 T idle residence. Protect loaded Rab."),
)
# Compare LC3 consumption with matched conjugate input. Count loaded
# once in both guanine nucleotide and RAB37 balances.
start: dict[Stock, Quantity] = {idle: 0 * U, loaded: 0 * U}
