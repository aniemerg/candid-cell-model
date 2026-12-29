"""PET100-assisted assembly and terminal electron transfer.

P0DJ07 GO:0033617. PMCID PMC4305338 Fig 2B, human fibroblast BN-PAGE,
supports dependence of fully assembled complex IV abundance on PET100.
Treat PET100 as a reusable assembly factor, separate from oxidase activity.
Borrow cardiac model net two pumped equivalents per electron pair
(Beard 2005 doi:10.1371/journal.pcbi.0010036). Count four one-electron
cytochrome c oxidations per O2. Buffer chemical protons and product water,
distinguishing them from the four gradient equivalents. Use the existing
matrix index for the inner membrane and l10_coq6 oxygen allocation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_tmlhe import oxygen
from runs.contributions.l10_respiration import reduced_c, oxidized_c, gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TerminalOxidation(Component):
    source = (
        "Illustrative maturation at 0.2 U/T with unit factor and precursor. "
        "Pool sequential electron transfers into forward linear donor dependence, "
        "giving one cyt c oxidation per T with unit inputs. No voltage feedback. "
        "RE-9709366 brings carbon monoxide to this membrane, and PMID 14556910 "
        "(Cooper et al. 2003, review of in vitro and in vivo work) states that "
        "cytochrome oxidase is competitively and reversibly inhibited by "
        "inhibitors binding the ferrous heme, carbon monoxide among them, which "
        "compete with oxygen at the heme-copper site. The competition is written "
        "on the oxygen term as acceptor over acceptor plus inhibitor: at equal "
        "amounts half the rate remains. No affinity ratio is taken from that "
        "review, so equal apparent affinity for the two gases is assumed, which "
        "understates how tightly CO binds. The irreversible rise in the oxygen "
        "Km that it reports for nitric oxide and peroxynitrite is not modeled."
    )
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    gradient: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    maturation = parameter(0.2 / (U * T), nonnegative=True)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    assemble = flow(source=precursor, target=active, rate=maturation * factor * precursor)
    reduce_oxygen = cycle(
        rate=activity * active * donor * acceptor * acceptor / (acceptor + inhibitor + 0.001 * U),
        per_cycle=[spend(4, donor), spend(1, acceptor), form(4, recycled), form(4, gradient)],
        publish_extent=True,
    )


pet100 = cell.stock(matrix, "active_pet100", U)
precursor = cell.stock(matrix, "complex_iv_precursor_sets", U)
active = cell.stock(matrix, "active_complex_iv", U)
# RE-9709366. Carbon monoxide reaches this membrane from the cytosolic pool
# that HMOX2 fills; l03_co_entry carries it. Declared here because this is
# the component that reads it, which keeps the import one way.
monoxide = cell.stock(matrix, "inner_membrane_carbon_monoxide", U)
oxidase = TerminalOxidation(factor=pet100, precursor=precursor, active=active,
                           donor=reduced_c, recycled=oxidized_c, acceptor=oxygen,
                           gradient=gradient, inhibitor=monoxide)
parts: tuple[Component, ...] = (
    oxidase,
    synthesis(pet100, 0.2 * U / T, source="Assume balanced PET100 import."),
    degradation(pet100, 0.2 / T, source="Assume factor lifetime 5 T."),
    synthesis(precursor, 0.2 * U / T, source="Supply matched subunit sets at initial assembly rate."),
    degradation(active, 0.2 / T, source="Assume active lifetime 5 T, no loss before assembly."),
)
# Synthetic matched stocks. Existing oxidase persists if new assembly slows.
start: dict[Stock, Quantity] = {
    pet100: 1 * U, precursor: 1 * U, active: 1 * U, monoxide: 0 * U,
}
