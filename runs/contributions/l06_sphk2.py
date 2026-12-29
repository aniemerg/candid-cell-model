"""Follow a finite pulse of SPHK2 in the shared sphingoid base pool.

At equal 1 U substrate pulses compare 0.5 U initial SPHK2 with no
added enzyme. Follow ATP use, l09_sphingosine.kinase.convert and
sphinganine phosphate available for cleavage. The saturated and
unsaturated products remain distinct.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l09_sphingosine as sk
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SphingoidKinase(Component):
    source = (
        "Q9NRA0 rows 707770 and 707851 (IDA). PMID 10751414 mammalian "
        "SPHK2 characterization found dihydrosphingosine preferred to "
        "sphingosine. Borrow direction only. Assume twofold weighting, "
        "one shared binding site and linear ATP response. At 1 U ATP "
        "assume 1/T total turnover at saturation, comparable to SPHK1. "
        "Share excess sphingosine demand with SPHK1 above 2/T."
    )
    enzyme: Stock = reads_amount(U)
    dha: Stock = reads_amount(U)
    dhp: Stock = reads_amount(U)
    sph: Stock = reads_amount(U)
    s1p: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(sph, capacity=ceiling * sph, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    saturated = cycle(
        rate=activity * enzyme * atp * (2 * dha) / (sph + 2 * dha + 1 * U),
        per_cycle=[spend(1, dha), spend(1, atp), form(1, dhp), form(1, adp)],
        publish_extent=True,
    )
    unsaturated = cycle(
        rate=activity * enzyme * atp * sph / (sph + 2 * dha + 1 * U),
        per_cycle=[spend(1, sph), spend(1, atp), form(1, s1p), form(1, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_sphk2", U)
sphinganine = cell.stock(cytosol, "sphinganine", U)
phosphate = cell.stock(cytosol, "sphinganine_1_phosphate", U)
kinase = SphingoidKinase(
    enzyme=active, dha=sphinganine, dhp=phosphate, sph=sk.lipid, s1p=sk.s1p, atp=atp_c, adp=adp_c,
)
supply = synthesis(active, 0 * U / T, source="No ongoing expression during this pulse.")
loss = degradation(active, 0.1 / T, source="Slow illustrative turnover with 10 T mean lifetime.")
parts: tuple[Component, ...] = (kinase, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, sphinganine: 0 * U, phosphate: 0 * U}
