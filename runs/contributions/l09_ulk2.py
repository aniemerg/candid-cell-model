"""Optional ULK2 access to unprimed Beclin–ATG14 sites.

Q8IYT8 RHEA:17989 and PMID 18936157 support ULK2 kinase activity.
PMC3885611 Fig 2 supports direct ULK1 transfer to Beclin. Extrapolate
to ULK2 at the same serine as a replaceable hypothesis. Compare
l09_pi3p recruitment at equal ULK1 supply and finite Beclin input.
The priming event preserves the site and adds one phosphate, returned
on patch turnover. Only ULK1 supplies the subsequent scaffold.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_ulk as u
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ULK2Priming(u.Initiation):
    source = (
        "Assume rapid contact of a vesicle-bound ULK2 complex with "
        "exposed Beclin sites. Borrow the ULK1 1/(U² T) coefficient "
        "and one ATP per mark. Active stock counts catalytic sites."
    )


active = cell.stock(cytosol, "vesicular_active_ulk2_complex", U)
priming = ULK2Priming(kinase=active, site=u.site, primed=u.primed, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    priming,
    synthesis(active, 0 * U / T, source="Optional pulse of assembled active complexes."),
    degradation(active, 0.1 / T, source="Assume 10 T mean lifetime on ULK1 relaxation scale."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
