"""PMC2172350 and PMIDs 15159416, 15671020. Select an initially
phosphorylated SSH1L pulse. Resolve one effective S978 regulatory
phosphate. Calcineurin activation of SSH1L supports the direction
of reset. Assignment of this particular site to mobile calcineurin
and full exclusion of bound substrate are hypotheses.

At matched total SSH1L compare free cofilin and YWHAZ availability
across mobile calcineurin inputs. Count one SSH1L and one phosphate
in each new form, one adapter dimer only in the complex. Active
SSH1L reenters the original filament-sensitive route and its loss.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_tau_calcineurin import TauRecovery, mobile
from runs.contributions.l04_foxo3 import ywhaz
from runs.contributions.l05_mitf_ywha import AdapterBinding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ssh1 import active, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlingshotReset(TauRecovery):
    source = (
        "Borrow mobile calcineurin 1/(U T) at low substrate. "
        "Assume negligible basal cofilin turnover while marked "
        "and a short reset pulse before renewed phosphorylation."
    )


marked = cell.stock(cytosol, "ssh1l_ps978", U)
held = cell.stock(cytosol, "ssh1l_ps978_ywhaz", U)
parts: tuple[Component, ...] = (
    Access(pool=marked).named("ssh1l_ps978_access"),
    AdapterBinding(factor=marked, vacant=ywhaz, bound=held).named("ssh1l_ywhaz"),
    SlingshotReset(enzyme=mobile, substrate=marked, free=active, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U, held: 0 * U}
