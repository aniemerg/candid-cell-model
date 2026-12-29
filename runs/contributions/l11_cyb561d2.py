"""At fixed lumenal radical pulse compare GLUT10 substrate and cytosolic DHA.

Conserve total ascorbate, monodehydroascorbate and dehydroascorbate
on each side during electron transfer. The vitamin itself does not move
through CYB561D2. Cytosolic dismutation remains in l09_cyb561a3.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_glut10 import lumen
from runs.contributions.l09_cyb561a3 import radical
from runs.contributions.l11_svct1 import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RadicalRecovery(Component):
    source = (
        "O14569 RHEA:66524 PMID 23641721 recombinant human 101F6 "
        "electron donation to radical 5e7 M^-1 s^-1 in detergent. "
        "NCBI Gene 11068 predicts ER localization. Assume a competent "
        "ER cohort with lumenal acceptor and cytosolic donor. Retain "
        "bound hemes and lump both half reactions into a 1/T event at "
        "unit inputs as for CYB561A3. Borrow its 5/(U T) dismutation "
        "and buffer protons. Allow two unit radical losses per "
        "dismutation plus transfer at unit pools."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    dha: Stock = reads_amount(U)
    ceiling = parameter(11 / T, nonnegative=True)
    access = share(acceptor, capacity=ceiling * acceptor, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    decay = parameter(5 / (U * T), nonnegative=True)
    regenerate = cycle(rate=transfer * enzyme * donor * acceptor,
                       per_cycle=[move(1, donor, spent), move(1, acceptor, recovered)], publish_extent=True)
    dismutate = cycle(rate=decay * acceptor * acceptor,
                      per_cycle=[spend(2, acceptor), form(1, recovered), form(1, dha)], publish_extent=True)


active = cell.stock(cytosol, "er_holo_cyb561d2", U)
acceptor = cell.stock(cytosol, "er_monodehydroascorbate", U)
recovered = cell.stock(cytosol, "er_ascorbate", U)
route = RadicalRecovery(enzyme=active, donor=inside, spent=radical, acceptor=acceptor, recovered=recovered, dha=lumen)
supply = synthesis(active, 0 * U / T, source="Optional ER holoenzyme pulse.")
loss = degradation(active, 0.1 / T, source="Borrow CYB561A3 illustrative 10 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, acceptor: 0 * U, recovered: 0 * U}
