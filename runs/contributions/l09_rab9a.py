"""P51151 RHEA:19669. PMID 16885419 supports GCC185 as a Rab9
effector in MPR return. Identify the preloaded Rab9 in l11_rhobtb3
as Rab9A. Resolve a nucleotide cycle after TIP47 release but before
GCC185 binding. Tethered and returned carriers retain their GTP form.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_rhobtb3 import stripped
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TetherCompetence(Component):
    source = (
        "One GTP per preloaded carrier. Assume intrinsic hydrolysis "
        "at 0.1/T as for Rheb. Count the carrier and its retained "
        "GDP-Rab9A together during a short exchange delay, assuming "
        "no GDI extraction. Assume excess exchange factors and "
        "0.4/T reloading at 1 U GTP, borrowing the Rheb scale."
    )
    competent: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    hydrolysis = parameter(0.1 / T, nonnegative=True)
    exchange = parameter(0.4 / (U * T), nonnegative=True)
    pause = cycle(rate=hydrolysis * competent,
                  per_cycle=[move(1, competent, paused), form(1, pi)])
    restore = cycle(rate=exchange * paused * gtp,
                    per_cycle=[move(1, paused, competent), move(1, gtp, gdp)])


paused = cell.stock(cytosol, "uncoated_rab9a_gdp_mpr", U)
# Include paused carriers in both closed MPR and Rab9A totals. No
# new carrier supply. Returned receptors increase l11_mpr_reuse sorting.
parts: tuple[Component, ...] = (
    TetherCompetence(competent=stripped, paused=paused, pi=phosphate_c, gtp=gtp, gdp=gdp),
    Access(pool=stripped).named("rab9a_tether_access"),
)
start: dict[Stock, Quantity] = {paused: 0 * U}
