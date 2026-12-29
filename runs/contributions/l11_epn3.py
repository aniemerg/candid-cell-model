"""An optional epsin pulse links plasma membrane PI(4,5)P2 to clathrin access.

Membrane-bound and coated each hold one lipid and one EPN3. Only coated
holds a clathrin unit. Release returns it to the pool shared with AP-1B
and the spindle. The existing SYNJ2 and CLTB policies allocate requests.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PitCoating(Component):
    source = (
        "Q9H201 rows 678524 (IEA pit) and 888523 (IBA clathrin binding). "
        "doi:10.1038/nature01020 epsin-1 PI(4,5)P2-dependent coat formation, "
        "extrapolated to EPN3. Use DAB2 as an indicator of pit availability "
        "without requiring direct interaction. Assume protected lipid until "
        "dissociation and rapid clathrin redistribution. Borrow l01_cltb "
        "1 T unit-input recruitment and 2 T mean residence for both steps."
    )
    free: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * free * lipid, per_cycle=[move(1, free, membrane), spend(1, lipid)],
    )
    detach = cycle(
        rate=release * membrane, per_cycle=[move(1, membrane, free), form(1, lipid)],
    )
    recruit = cycle(
        rate=capture * sites * membrane * coat,
        per_cycle=[move(1, membrane, coated), spend(1, coat)], publish_extent=True,
    )
    uncoat = cycle(
        rate=release * coated, per_cycle=[move(1, coated, membrane), form(1, coat)],
    )


free = cell.stock(cytosol, "free_epn3", U)
membrane = cell.stock(cytosol, "pip2_epn3", U)
coated = cell.stock(cytosol, "pip2_epn3_clathrin", U)
assembly = PitCoating(
    free=free, lipid=pip2, membrane=membrane, sites=pit, coat=lattice, coated=coated,
)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {free: 0 * U, membrane: 0 * U, coated: 0 * U}
