"""P49770. Mammalian subunit mass spectrometry PMID 24532666
supports two beta-gamma-delta-epsilon tetramers and one alpha
dimer per decamer. Count gamma, delta and epsilon as a partner
set, not necessarily a stable trimer. Trace one closed pulse of
unassembled components instead of an equal amount of initial
supplemental eIF2B. l10_cyclase retains ongoing replacement,
retirement and exchange. Its product pool can also bind inhibitory
phosphorylated eIF2 via l01_hri. Neglect partial complex activity.
Assume 1/T assembly at unit inputs. Count one beta per tetramer,
two per active or inhibited decamer including initial and lost units."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l10_cyclase import eif2b


class BetaAssembly(Component):
    source = __doc__
    beta: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    alpha_pair: Stock = reads_amount(U)
    decamer: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=association * beta * partners,
                    per_cycle=[spend(1, beta), spend(1, partners), form(1, tetramer)])
    stabilize = cycle(rate=pairing * tetramer * tetramer * alpha_pair,
                      per_cycle=[spend(2, tetramer), spend(1, alpha_pair), form(1, decamer)],
                      publish_extent=True)


beta = cell.stock(cytosol, "free_eif2b2", U)
partners = cell.stock(cytosol, "eif2b_gamma_delta_epsilon_sets", U)
tetramer = cell.stock(cytosol, "eif2b_tetramer", U)
alpha_pair = cell.stock(cytosol, "eif2b_alpha_dimer", U)
reaction = BetaAssembly(
    beta=beta,
    partners=partners,
    tetramer=tetramer,
    alpha_pair=alpha_pair,
    decamer=eif2b,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    beta: 0 * U,
    partners: 0 * U,
    tetramer: 0 * U,
    alpha_pair: 0 * U,
}
