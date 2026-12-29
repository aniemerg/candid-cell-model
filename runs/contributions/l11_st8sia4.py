"""Follow free NCAM availability at fixed ST8SIA2 and varied ST8SIA4.

Sum free and occupied tips for mean added length. Count the occupied
state in ST8SIA4 abundance. Repeated transfers leave the terminal site
available to the bound enzyme and each contributes one CMP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_dystroglycan import golgi_stock, cmp
from runs.contributions.l06_st6galnac2 import donor
from runs.contributions.l11_st8sia2 import tips, residues
from runs.protein_turnover import degradation, synthesis


class ProcessiveExtension(Component):
    source = (
        "Q92187 RHEA:77367. PMID 12791681 COS-1 studies support NCAM "
        "recognition via FN1. Assume one bound chain end inaccessible "
        "to ST8SIA2 until release. At unit free substrate choose 1 T "
        "capture and unit donor 1/T elongation as for ST8SIA2. Assume "
        "2 T mean retention, allowing repeated transfer before release. "
        "Share with loss above two free pools/T. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    added: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * enzyme * available,
                 per_cycle=[move(1, available, bound), spend(1, enzyme)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, available), form(1, enzyme)])
    elongate = cycle(rate=activity * bound * substrate,
                     per_cycle=[move(1, substrate, nucleotide), form(1, added)], publish_extent=True)


active = golgi_stock("active_st8sia4")
bound = golgi_stock("st8sia4_ncam_tip")
route = ProcessiveExtension(enzyme=active, available=tips, bound=bound, substrate=donor, nucleotide=cmp, added=residues)
supply = synthesis(active, 0 * U / T, source="Optional Golgi cohort.")
loss = degradation(active, 0.1 / T, source="Borrow ST8SIA2 lifetime, bound enzyme protected.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}
