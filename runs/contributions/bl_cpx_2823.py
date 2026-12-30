'Human Complex Portal CPX-2823, complex-9606.tsv line 2411. NUBP1-NUBP2 iron-sulfur cluster assembly scaffold complex. NUBP1 P53384 x2, NUBP2 Q9Y5Y2 x2, [4Fe-4S] CHEBI:49883 x4 bound on NUBP1+NUBP2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 18573874.'

# PMID 18573874. Treat the active NUBP1 and NUBP2 scaffold in l03_cia_coupling as a free
# heterotetramer with two of each chain. Resolve residence of one to four assembled [4Fe-4S]
# clusters. Full loading retains sixteen iron and sixteen sulfur atoms.
# Borrow the l03_cia_coupling electron budget. At each step the GLRX3 and BOLA2 donor
# contributes two [2Fe-2S] and two reduced CIAPIN1 return as two oxidized units. NADPH is
# charged upstream. Each departure yields one transferable [4Fe-4S], with no reversal of the
# redox event. The direct path and this resident path draw on the same donor and reduced
# carrier. Only a fully unloaded scaffold is available to the direct path or loss. Equivalent
# loading positions and transferability of all four clusters are assumed.
# Only release of an assembled cluster returns the less occupied scaffold. Rate scales use U
# and T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_cia_coupling import clusters, discharged, reduced, holo
from runs.contributions.l03_cia_coupling import scaffold as scaffold
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_bola2 import donor as donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldLoading(Component):
    source = 'Borrow the l03_cia_coupling electron budget. At each step the GLRX3 and BOLA2 donor contributes two [2Fe-2S] and two reduced CIAPIN1 return as two oxidized units. NADPH is charged upstream. Each departure yields one transferable [4Fe-4S], with no reversal of the redox event. The direct path and this resident path draw on the same donor and reduced carrier. Only a fully unloaded scaffold is available to the direct path or loss. Equivalent loading positions and transferability of all four clusters are assumed.'
    lower: Stock = reads_amount(U)
    higher: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    available = parameter(1, nonnegative=True)
    occupied = parameter(1, nonnegative=True)
    on_rate = parameter(0.3 / (U * T), nonnegative=True)
    off_rate = parameter(0.06 / T, nonnegative=True)
    midpoint = parameter(0.4 * U, within=(0.05, 5))
    fuse = cycle(
        rate=available * on_rate * lower * donor * reduced / (midpoint + reduced),
        per_cycle=[spend(1, lower), spend(1, donor), spend(2, reduced),
                   form(1, higher), form(1, discharged), form(2, oxidized)], publish_extent=True,
    )
    release = cycle(rate=occupied * off_rate * higher,
                    per_cycle=[spend(1, higher), form(1, lower), form(1, cluster)],
                    publish_extent=True)


first = cell.stock(cytosol, "cpx_2823_first", U)
second = cell.stock(cytosol, "cpx_2823_second", U)
third = cell.stock(cytosol, "cpx_2823_third", U)
complete = cell.stock(cytosol, "cpx_2823_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=first).named("cpx_2823_first_access"),
    Access(pool=second).named("cpx_2823_second_access"),
    Access(pool=third).named("cpx_2823_third_access"),
    ScaffoldLoading(lower=scaffold, higher=first, donor=donor, discharged=discharged,
                    reduced=reduced, oxidized=holo, cluster=clusters,
                    available=4, occupied=1, on_rate=0.3 / (U * T)).named("cpx_2823_step1"),
    ScaffoldLoading(lower=first, higher=second, donor=donor, discharged=discharged,
                    reduced=reduced, oxidized=holo, cluster=clusters,
                    available=3, occupied=2, on_rate=0.3 / (U * T)).named("cpx_2823_step2"),
    ScaffoldLoading(lower=second, higher=third, donor=donor, discharged=discharged,
                    reduced=reduced, oxidized=holo, cluster=clusters,
                    available=2, occupied=3, on_rate=0.3 / (U * T)).named("cpx_2823_step3"),
    ScaffoldLoading(lower=third, higher=complete, donor=donor, discharged=discharged,
                    reduced=reduced, oxidized=holo, cluster=clusters,
                    available=1, occupied=4, on_rate=0.3 / (U * T)).named("cpx_2823_step4"),
)
start: dict[Stock, Quantity] = {
    first: 0 * U,
    second: 0 * U,
    third: 0 * U,
    complete: 0 * U,
}
