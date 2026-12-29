"""Resolving cTAGE5 recruitment on cargo-occupied long TANGO1.

R-HSA-5694436, PMIDs 21525241 and 19269366. Model the MIA2 cTAGE5
form co-retained with TANGO1 at ER exit, releasing a coated trimer.
Use existing generic SEC23/24 capacity without assigning a paralog.
PREB-dependent SAR1 priming remains implicit in this coat route.
At equal positive TANGO1 and COL7A1, vary cTAGE5 availability and
compare type III coat access and VII alignment. Count staged in each
of TANGO1, cTAGE5, HSP47, coat and VII protomer balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_mia3 import occupied, site
from runs.contributions.l02_col7_export import loaded
from runs.contributions.l02_hsp47 import active
from runs.contributions.l11_copii import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DualReceptorExit(Component):
    source = (
        "Assume one cTAGE5 site per TANGO1 site, recruited with coat "
        "at the existing TANGO1 handoff rate at unit cTAGE5. Resolve "
        "one extra residence equal to the COPII uncoating delay. "
        "Basal handoff retains its unresolved receptor background. "
        "Only the free additional cTAGE5 cohort turns over, with "
        "illustrative 100 T mean lifetime and matching supply at 1 U."
    )
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    staged: Stock = reads_amount(U)
    tango: Stock = reads_amount(U)
    hsp: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    recruit = parameter(1.8 / (U * U * T), nonnegative=True)
    release = parameter(1.6 / T, nonnegative=True)
    stage = cycle(rate=recruit * receptor * cargo * coat,
                  per_cycle=[spend(1, receptor), spend(1, coat), move(1, cargo, staged)])
    exit_site = cycle(rate=release * staged,
                      per_cycle=[move(1, staged, carrier), form(1, receptor),
                                 form(1, tango), form(1, hsp)], publish_extent=True)


ctage = cell.stock(cytosol, "er_ctage5_site", U)
staged = cell.stock(cytosol, "er_ctage5_tango1_hsp47_col7_coat", U)
parts: tuple[Component, ...] = (
    DualReceptorExit(receptor=ctage, cargo=occupied, coat=free, staged=staged,
                     tango=site, hsp=active, carrier=loaded),
    synthesis(ctage, 0.01 * U / T, source=DualReceptorExit.source),
    degradation(ctage, 0.01 / T, source=DualReceptorExit.source),
)
start: dict[Stock, Quantity] = {ctage: 1 * U, staged: 0 * U}
