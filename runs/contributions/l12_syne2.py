"""Q8WXH0 giant isoform. doi:10.1038/ncb2981 supports FHOD1
association with nesprin-2G and multipoint binding of dorsal actin
cables in fibroblasts. Assume SUN2-loaded sites and treat the existing
FHOD1 bundle stock as dorsal in this conditional pulse. First retain
one FHOD1-associated ACTB unit, then a neighboring exposed subunit
for a direct nesprin contact. Order and footprint are illustrative.
No force calculation or hepatocyte abundance mapping.

At fixed FHOD1 compare mobile filament turnover and free bundle
capacity across different envelope inputs. First and second states
retain one FHOD1 capacity and one nesprin site each. Count one ACTB
in first, two in second. Both return as polymer without monomer loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l12_fhod1 import bundled
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NuclearCable(Component):
    source = __doc__
    site: Stock = reads_amount(U)
    bundle: Stock = reads_amount(U)
    neighboring: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    # Borrow FHOD1 encounter rates and dwell for both contacts.
    limit = parameter(2 / T, nonnegative=True)
    access = share(bundle, capacity=limit * bundle, grant=proportional)
    choice = share(first, capacity=limit * first, grant=proportional)
    bind = parameter(0.6 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    dock = cycle(rate=bind * site * bundle, per_cycle=[move(1, site, first), spend(1, bundle)])
    undock = cycle(rate=off * first, per_cycle=[move(1, first, site), form(1, bundle)])
    link = cycle(rate=bind * first * neighboring,
                 per_cycle=[move(1, first, second), spend(1, neighboring)], publish_extent=True)
    unlink = cycle(rate=off * second, per_cycle=[move(1, second, first), form(1, neighboring)])


site, first, second = (
    cell.stock(cytosol, name, U) for name in (
        "sun2_syne2_giant_sites", "syne2g_fhod1_actb", "syne2g_fhod1_two_actb",
    )
)
parts: tuple[Component, ...] = (
    NuclearCable(site=site, bundle=bundled, neighboring=filament, first=first, second=second),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, first, second)}
