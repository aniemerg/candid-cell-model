'Human Complex Portal CPX-9182, complex-9606.tsv line 1579. SPATA5-SPATA5L1 ATPase complex. AFG2A Q8NB90 x4, AFG2B Q9BVQ7 x2, CINP Q9BW66 x2, AIRIM Q9NX04 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 38554706, 35354024, 26299366.'

# Supply the decameric SPATA5 assembly for cytosolic RSL24D1 extraction. AFG2A, AFG2B and AIRIM
# correspond to SPATA5, SPATA5L1 and C1orf109. Human cryo-EM doi:10.1038/s41467-025-58894-0
# supports the ribosome maturation assignment.
# Each half represents two AFG2A, one AFG2B, one CINP and one AIRIM. Two copies make the active
# complement. The halves are accounting groups. Use a factor of one half on encounters of
# identical reactants. Only committed assemblies catalyze extraction. The existing ATP to ADP
# and phosphate proxy is paid once per extraction, with no inferred ATP stoichiometry for
# assembly.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for AFG2A, AFG2B,
# CINP, AIRIM. Bound copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_rsl24d1 import motor as destination
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-9182, complex-9606.tsv line 1579. SPATA5-SPATA5L1 ATPase complex. AFG2A Q8NB90 x4, AFG2B Q9BVQ7 x2, CINP Q9BW66 x2, AIRIM Q9NX04 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 38554706, 35354024, 26299366. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class SymmetricContact(Component):
    source = "Two identical units per assembled pair. Count unordered encounters once."
    single: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=on_rate * single * single / 2,
                 per_cycle=[spend(2, single), form(1, joined)], publish_extent=True)
    split = cycle(rate=off_rate * joined,
                  per_cycle=[spend(1, joined), form(2, single)], publish_extent=True)


class Commitment(Component):
    source = 'Each half represents two AFG2A, one AFG2B, one CINP and one AIRIM. Two copies make the active complement. The halves are accounting groups. Use a factor of one half on encounters of identical reactants. Only committed assemblies catalyze extraction. The existing ATP to ADP and phosphate proxy is paid once per extraction, with no inferred ATP stoichiometry for assembly.'
    precursor: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    dispatch = parameter(0.2 / T, nonnegative=True)
    commit = cycle(
        rate=dispatch * precursor,
        per_cycle=[spend(1, precursor), form(1, competent)], publish_extent=True,
    )


afg2a = cell.stock(cytosol, "free_afg2a", U)
afg2b = cell.stock(cytosol, "free_afg2b", U)
cinp = cell.stock(cytosol, "free_cinp", U)
airim = cell.stock(cytosol, "free_airim", U)
large_pair = cell.stock(cytosol, "cpx_9182_large_pair", U)
trio = cell.stock(cytosol, "cpx_9182_trio", U)
cofactors = cell.stock(cytosol, "cpx_9182_cofactors", U)
half = cell.stock(cytosol, "cpx_9182_half", U)
complete = cell.stock(cytosol, "cpx_9182_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=afg2a).named("cpx_9182_afg2a_access"),
    synthesis(afg2a, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(afg2a, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=afg2b).named("cpx_9182_afg2b_access"),
    synthesis(afg2b, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(afg2b, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=cinp).named("cpx_9182_cinp_access"),
    synthesis(cinp, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(cinp, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=airim).named("cpx_9182_airim_access"),
    synthesis(airim, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(airim, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=large_pair).named("cpx_9182_large_pair_access"),
    SymmetricContact(single=afg2a, joined=large_pair).named("cpx_9182_large_pair_contact"),
    Access(pool=trio).named("cpx_9182_trio_access"),
    Contact(left=large_pair, right=afg2b, joined=trio).named("cpx_9182_trio_contact"),
    Access(pool=cofactors).named("cpx_9182_cofactors_access"),
    Contact(left=cinp, right=airim, joined=cofactors).named("cpx_9182_cofactors_contact"),
    Access(pool=half).named("cpx_9182_half_access"),
    Contact(left=trio, right=cofactors, joined=half).named("cpx_9182_half_contact"),
    Access(pool=complete).named("cpx_9182_complete_access"),
    SymmetricContact(single=half, joined=complete,
            on_rate=0.3 / (U * T)).named("cpx_9182_complete_contact"),
    Commitment(precursor=complete, competent=destination).named("cpx_9182_commit"),
)
start: dict[Stock, Quantity] = {
    afg2a: 1 * U,
    afg2b: 1 * U,
    cinp: 1 * U,
    airim: 1 * U,
    large_pair: 0 * U,
    trio: 0 * U,
    cofactors: 0 * U,
    half: 0 * U,
    complete: 0 * U,
}
