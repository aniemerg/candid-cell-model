"""R-HSA-2002440. PCPE-1 availability across type I and III precursors.

Q15113, PMID 12105202, PMC3234718. Follow one enhancer per trimer
through C cleavage, allowing temporary retention on the liberated
propeptide. PCPE-2 and PCPE-1 compete for type I precursors. Preserve
tagged type I telopeptide chemistry and both existing LOX routes.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions import l01_pcolce2 as basal, l02_plod2 as hydroxy, l02_fkbp14 as third
from runs.contributions.l02_fkbp10 import secreted
from runs.contributions.l02_hydroxyallysine import tip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EnhancerAccess(Component):
    source = "Allow concurrent capture demands. Type I substrate limits reside with PCPE-2."
    free: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    limit = parameter(6 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    available = share(third, capacity=limit * third, grant=proportional)


class CEnhancement(Component):
    source = (
        "doi:10.1038/s41467-023-43401-0 supplementary Fig 8a reports "
        "2.2 nM PCPE-1 affinity for mini-procollagen III. At assumed "
        "10 nM/U use 2/(U T) capture and 0.44/T release. Extrapolate "
        "to intact substrates. Assume fourfold BMP1 enhancement vs "
        "basal 1/T at unit enzyme, below reported maxima. Let fragment "
        "release follow in 1 T with no rebinding during the pulse."
    )
    enhancer: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    decorated: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    off = parameter(0.44 / T, nonnegative=True)
    cleavage = parameter(4 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    limit = parameter(5 / T, nonnegative=True)
    access = share(decorated, capacity=limit * decorated, grant=proportional)
    bind = cycle(rate=capture * enhancer * precursor,
                 per_cycle=[move(1, precursor, decorated), spend(1, enhancer)])
    detach = cycle(rate=off * decorated,
                   per_cycle=[move(1, decorated, precursor), form(1, enhancer)])
    cut = cycle(rate=cleavage * enzyme * decorated,
                per_cycle=[move(1, decorated, product), form(1, held)], publish_extent=True)
    recycle = cycle(rate=release * held,
                    per_cycle=[move(1, held, fragment), form(1, enhancer)])


active = cell.stock(cytosol, "extracellular_pcpe1", U)
parts: tuple[Component, ...] = (
    EnhancerAccess(free=active, third=third.secreted),
    synthesis(active, 0 * U / T, source="Conditional extracellular PCPE-1 supply."),
    degradation(active, 0.05 / T, source="Borrow BMP1 free 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
for label, substrate, product, fragment in (
    ("i_lys", secreted, basal.collagen, basal.fragment),
    ("i_hyl", hydroxy.secreted, tip, basal.fragment),
    ("iii", third.secreted, third.cleaved, third.fragment),
):
    bound = cell.stock(cytosol, "pcpe1_procollagen_" + label, U)
    held = cell.stock(cytosol, "pcpe1_c_propeptide_" + label, U)
    start[bound] = start[held] = 0 * U
    parts += (CEnhancement(enhancer=active, enzyme=basal.bmp1, precursor=substrate,
                           decorated=bound, product=product, held=held,
                           fragment=fragment).named("pcpe1_" + label),)
# Vary type III load at equal PCPE-1 and compare type I oxidation.
# Include decorated and held in enhancer totals. Only decorated still
# contains the collagen backbone. Held and free count released fragments.
