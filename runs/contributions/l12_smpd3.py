"""Q9NY59 GO:0004767 RHEA:19253. Sphingomyelin is a lipid, not a
nucleotide. PMID 17349629, tagged neutral sphingomyelinase 2 in MCF-7
cells supports a cytosolic catalytic face. Keep most surface arrivals
inaccessible unless explicit leaflet redistribution is supplied.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l12_osbp import sm
from runs.contributions.l06_chkb import phosphocholine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeutralCleavage(Component):
    source = (
        "Borrow 0.5/T Golgi export from l11_copii. Treat leaflet access "
        "as a conditional input with no specific scramblase assigned. "
        "At neutral pH assume 1 T hydrolysis at 1 U active SMPD3, water "
        "and magnesium buffered. PHOSPHO1 can reuse the released headgroup."
    )
    golgi: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    exposure = parameter(0 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    deliver = flow(source=golgi, target=outside, rate=transit * golgi)
    expose = flow(source=outside, target=inside, rate=exposure * outside)
    hydrolyze = cycle(rate=activity * enzyme * inside,
                      per_cycle=[move(1, inside, lipid), form(1, head)], publish_extent=True)


outside = cell.stock(cytosol, "outer_sphingomyelin", U)
inside = cell.stock(cytosol, "inner_sphingomyelin", U)
cer = cell.stock(cytosol, "inner_leaflet_ceramide", U)
active = cell.stock(cytosol, "surface_active_smpd3", U)
route = NeutralCleavage(golgi=sm, outside=outside, inside=inside, enzyme=active,
                        lipid=cer, head=phosphocholine)
supply = synthesis(active, 0.02 * U / T, source="Assume balanced insertion at 1 U.")
loss = degradation(active, 0.02 / T, source="Borrow SGMS1 lifetime 50 T.")
parts: tuple[Component, ...] = (route, supply, loss)
# Supply inner leaflet tracer or enable exposure to follow the Golgi pulse.
start: dict[Stock, Quantity] = {outside: 0 * U, inside: 0 * U, cer: 0 * U, active: 1 * U}
