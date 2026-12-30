'Human Complex Portal CPX-7803, complex-9606.tsv line 1184. COPI vesicle coat complex, COPG1-COPZ1 variant. COPE O14579 x1, COPB2 P35606 x1, ARCN1 P48444 x1, COPB1 P53618 x1, COPA P53621 x1, COPZ1 P61923 x1, COPG1 Q9Y678 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17360540, 14729954, 33378371.'

# The COPG1-COPZ1 coat competes for the shared Golgi cargo with surface delivery. COPG1-COPZ2
# remains a separate capacity. New coats contain one cage and one adaptor.
# Use one active ARF1-dependent recognition event per cargo, release the intact coat on
# uncoating, then restore one cargo to the shared ER. Borrow the COPI 1.6/T uncoating and 0.8/T
# transit assumptions. PMIDs 22304919 and 23177648 motivate ARF1 recruitment and cargo sorting.
# An accessible Golgi cargo fraction is assumed. ARF1 is a permissive readout and fusion costs
# are implicit.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume encounter limitation at 1 U combined input per contact. This effective law describes
# availability without establishing a binding affinity.
# Assume equal initial availability, supply and first-order free-chain loss for COPA, COPB2,
# COPE, COPB1, ARCN1, COPZ1, COPG1. Bound copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l11_copi as copi
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-7803, complex-9606.tsv line 1184. COPI vesicle coat complex, COPG1-COPZ1 variant. COPE O14579 x1, COPB2 P35606 x1, ARCN1 P48444 x1, COPB1 P53618 x1, COPA P53621 x1, COPZ1 P61923 x1, COPG1 Q9Y678 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17360540, 14729954, 33378371. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.18 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    bind = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


copa = cell.stock(cytosol, "free_copa", U)
copb2 = cell.stock(cytosol, "free_copb2", U)
cope = cell.stock(cytosol, "free_cope", U)
copb1 = cell.stock(cytosol, "free_copb1", U)
arcn1 = cell.stock(cytosol, "free_arcn1", U)
copz1 = cell.stock(cytosol, "free_copz1", U)
copg1 = cell.stock(cytosol, "free_copg1", U)
alpha_beta_prime = cell.stock(cytosol, "cpx_7803_alpha_beta_prime", U)
cage = cell.stock(cytosol, "cpx_7803_cage", U)
delta_pair = cell.stock(cytosol, "cpx_7803_delta_pair", U)
gamma_pair = cell.stock(cytosol, "cpx_7803_gamma_pair", U)
adaptor = cell.stock(cytosol, "cpx_7803_adaptor", U)
complete = cell.stock(cytosol, "cpx_7803_complete", U)
loaded = cell.stock(cytosol, "cpx_7803_loaded", U)
inbound = cell.stock(cytosol, "cpx_7803_inbound", U)
parts: tuple[Component, ...] = (
    Access(pool=copa).named("cpx_7803_copa_access"),
    synthesis(copa, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(copa, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=copb2).named("cpx_7803_copb2_access"),
    synthesis(copb2, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(copb2, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=cope).named("cpx_7803_cope_access"),
    synthesis(cope, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(cope, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=copb1).named("cpx_7803_copb1_access"),
    synthesis(copb1, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(copb1, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=arcn1).named("cpx_7803_arcn1_access"),
    synthesis(arcn1, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(arcn1, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=copz1).named("cpx_7803_copz1_access"),
    synthesis(copz1, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(copz1, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=copg1).named("cpx_7803_copg1_access"),
    synthesis(copg1, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(copg1, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=alpha_beta_prime).named("cpx_7803_alpha_beta_prime_access"),
    Contact(left=copa, right=copb2, joined=alpha_beta_prime).named("cpx_7803_alpha_beta_prime_contact"),
    Access(pool=cage).named("cpx_7803_cage_access"),
    Contact(left=alpha_beta_prime, right=cope, joined=cage).named("cpx_7803_cage_contact"),
    Access(pool=delta_pair).named("cpx_7803_delta_pair_access"),
    Contact(left=copb1, right=arcn1, joined=delta_pair).named("cpx_7803_delta_pair_contact"),
    Access(pool=gamma_pair).named("cpx_7803_gamma_pair_access"),
    Contact(left=copg1, right=copz1, joined=gamma_pair).named("cpx_7803_gamma_pair_contact"),
    Access(pool=adaptor).named("cpx_7803_adaptor_access"),
    Contact(left=delta_pair, right=gamma_pair, joined=adaptor).named("cpx_7803_adaptor_contact"),
    Access(pool=complete).named("cpx_7803_complete_access"),
    Contact(left=cage, right=adaptor, joined=complete,
            on_rate=0.08 / (U * T)).named("cpx_7803_complete_contact"),
    copi.CopiRetrieval(arf=copi.active, donor=copi.golgi, free=complete, coated=loaded,
                       inbound=inbound, destination=copi.er,
                       recognition=0.12 / (U * U * T)).named("cpx_7803_retrieval"),
)
start: dict[Stock, Quantity] = {
    copa: 0.5 * U,
    copb2: 0.5 * U,
    cope: 0.5 * U,
    copb1: 0.5 * U,
    arcn1: 0.5 * U,
    copz1: 0.5 * U,
    copg1: 0.5 * U,
    alpha_beta_prime: 0 * U,
    cage: 0 * U,
    delta_pair: 0 * U,
    gamma_pair: 0 * U,
    adaptor: 0 * U,
    complete: 0 * U,
    loaded: 0 * U,
    inbound: 0 * U,
}


# Select individual genes in expression_sources.DETAILED or HEPATOCYTE. Only selected chains
# replace their nominal U/T supply with shared ribosome initiation and completion. A
# configured locus uses finite Pol II and export. Other messages use effective arrival.
# Original protein starts and free-chain loss are unchanged.
# One completion returns one ribosome and supplies one chain. Any delivery waits use the
# illustrative 1/T translation completion scale. Joint occurrence of the RNA and assembled
# protein in hepatocytes is unresolved.

# Human COPA, UniProtKB P53621, GO:0005829 cytosol (TAS). RefSeq Select NM_004371.4 has a
# matching protein length. Human Protein Atlas ENSG00000122218 reports 133.3 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth_copa = expression_sources.replace_supply(
    parts, "COPA", copa, route="rapid", existing_message=True,
)
parts = expression_birth_copa.parts
start.update(expression_birth_copa.start)

# Human COPB2, UniProtKB P35606, GO:0005829 cytosol (TAS). RefSeq Select NM_004766.3 has a
# matching protein length. Human Protein Atlas ENSG00000184432 reports 76.8 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth_copb2 = expression_sources.replace_supply(
    parts, "COPB2", copb2, route="rapid", existing_message=True,
)
parts = expression_birth_copb2.parts
start.update(expression_birth_copb2.start)

# Human COPE, UniProtKB O14579, GO:0005829 cytosol (TAS). RefSeq Select NM_007263.4 has a
# matching protein length. Human Protein Atlas ENSG00000105669 reports 175.5 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth_cope = expression_sources.replace_supply(
    parts, "COPE", cope, route="rapid", existing_message=True,
)
parts = expression_birth_cope.parts
start.update(expression_birth_cope.start)

# Human ARCN1, UniProtKB P48444, GO:0005829 cytosol (TAS). RefSeq Select NM_001655.5 has a
# matching protein length. Human Protein Atlas ENSG00000095139 reports 79.8 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth_arcn1 = expression_sources.replace_supply(
    parts, "ARCN1", arcn1, route="rapid", existing_message=True,
)
parts = expression_birth_arcn1.parts
start.update(expression_birth_arcn1.start)

# Human COPZ1, UniProtKB P61923, GO:0005829 cytosol (TAS). RefSeq Select NM_016057.3 has a
# matching protein length. Human Protein Atlas ENSG00000111481 reports 101.5 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth_copz1 = expression_sources.replace_supply(
    parts, "COPZ1", copz1, route="rapid", existing_message=True,
)
parts = expression_birth_copz1.parts
start.update(expression_birth_copz1.start)

# Human COPG1, UniProtKB Q9Y678, GO:0005829 cytosol (TAS). RefSeq Select NM_016128.4 has a
# matching protein length. Human Protein Atlas ENSG00000181789 reports 69.2 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth_copg1 = expression_sources.replace_supply(
    parts, "COPG1", copg1, route="rapid", existing_message=True,
)
parts = expression_birth_copg1.parts
start.update(expression_birth_copg1.start)
