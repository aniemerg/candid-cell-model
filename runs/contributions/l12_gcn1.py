"""Q92616 GO:0043539 ISS 584082. doi:10.1371/journal.pgen.1008693,
mouse cellular amino-acid stress response, supports GCN1-dependent
GCN2 activation and eIF2 alpha phosphorylation. Use the presplitting
stalled pool as a signal, not a count of confirmed ribosome collisions.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_hri import phospho
from runs.contributions.l05_exchange import spent
from runs.contributions.l06_splitting import stalled
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class StallResponse(Component):
    source = (
        "Pool one GCN1 and one GCN2 assembly equivalent during activation. "
        "At 0.1 U stalls (initial RQC capacity) and unit GCN1 assume "
        "1 T loading and 1 T mean residence. Ignore activation chemistry. "
        "Borrow HRI target state and kinase timescale. Existing PP1 and "
        "eIF2B routes act on the common phosphorylation product."
    )
    signal: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    target_pool: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(resting, capacity=limit * resting, grant=proportional)
    recruit = parameter(10 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    engage = cycle(rate=recruit * signal * adaptor * resting,
                   per_cycle=[spend(1, adaptor), spend(1, resting), form(1, active)])
    reset = cycle(rate=release * active,
                  per_cycle=[spend(1, active), form(1, resting), form(1, adaptor)])
    write = cycle(rate=activity * active * target_pool * atp,
                  per_cycle=[move(1, target_pool, marked), move(1, atp, adp)], publish_extent=True)


gcn1 = cell.stock(cytosol, "free_gcn1", U)
gcn2 = cell.stock(cytosol, "resting_gcn2", U)
engaged = cell.stock(cytosol, "gcn1_active_gcn2", U)
response = StallResponse(signal=stalled, adaptor=gcn1, resting=gcn2, active=engaged,
                         target_pool=spent, marked=phospho, atp=atp_c, adp=adp_c)
supply = synthesis(gcn2, 0.1 * U / T, source="Assume balanced resting supply in absence of stalls.")
loss = degradation(gcn2, 0.1 / T, source="Borrow HRI lifetime. Assume bound kinase protected.")
parts: tuple[Component, ...] = (response, supply, loss)
# Synthetic one-U resting cohorts. GCN1 is conserved during the pulse.
start: dict[Stock, Quantity] = {gcn1: 1 * U, gcn2: 1 * U, engaged: 0 * U}
