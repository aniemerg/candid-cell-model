"""Reactome 99 R-HSA-9969526. Human axoneme cryo-EM
doi:10.1038/s41586-023-06140-2 supports the IDAf heavy-chain identities.
Use one mature DNAH2 and one mature DNAH10. Structural composition
does not resolve the cytosolic binding order or residence time.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_dnai3 import trimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HeavyChains(Component):
    source = (
        "Assume effective encounter of both chains at the trimer. Match "
        "the 1/T capture hazard at unit inputs from l12_dnai3. Use a "
        "slower 0.1/T reversal to illustrate stabilization on loading. "
        "Loaded trimers cannot release DNAI4 until both chains leave."
    )
    hc2: Stock = reads_amount(U)
    hc10: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(loaded, capacity=limit * loaded, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    join = cycle(rate=capture * hc2 * hc10 * scaffold,
                 per_cycle=[spend(1, hc2), spend(1, hc10), move(1, scaffold, loaded)],
                 publish_extent=True)
    split = cycle(rate=release * loaded,
                  per_cycle=[form(1, hc2), form(1, hc10), move(1, loaded, scaffold)])


dnah2 = cell.stock(cytosol, "assembly_ready_dnah2", U)
dnah10 = cell.stock(cytosol, "assembly_ready_dnah10", U)
loaded = cell.stock(cytosol, "i1_heavy_intermediate_chains", U)
assembly = HeavyChains(hc2=dnah2, hc10=dnah10, scaffold=trimer, loaded=loaded)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (dnah2, dnah10, loaded)}
