"""MAR08683 and RHEA:24928. CTNS and rBAT supply cytosolic cystine.

Use existing PLP-loaded CTH. Each cystine leaves one C3 skeleton with
both sulfurs as cysteine persulfide, the other as pyruvate for LDH.
One nitrogen remains on the persulfide, the other joins ammonium with
fast proton exchange. Buffer water. Stop at the initial persulfide
product without assigning a lifetime or downstream sulfur transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_cth import cth, cystathionine
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l11_rbat import inside
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CystinePartition(Component):
    source = (
        "PMC4795164, CSE cystine cleavage. For low free cytosolic cystine "
        "assume a minor 0.05/T branch with unit midpoint. Use residual "
        "capacity after cystathionine occupancy per l06_cth."
    )
    enzyme: Stock = reads_amount(U)
    preferred: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    turnover = parameter(0.05 / T, nonnegative=True)
    _free = enzyme * (0.5 * U) / (preferred + 0.5 * U)
    cleave = cycle(rate=turnover * _free * substrate / (substrate + 1 * U),
                   per_cycle=[spend(1, substrate), form(1, sulfur), form(1, keto), form(1, nitrogen)],
                   publish_extent=True)


persulfide = cell.stock(cytosol, "cysteine_persulfide", U)
route = CystinePartition(enzyme=cth, preferred=cystathionine, substrate=inside,
                         sulfur=persulfide, keto=pyruvate, nitrogen=ammonium)
parts: tuple[Component, ...] = (route, Access(pool=inside).named("cytosolic_cystine_access"))
start: dict[Stock, Quantity] = {persulfide: 0 * U}
