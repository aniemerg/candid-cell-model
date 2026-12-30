'Human Complex Portal CPX-7969, complex-9606.tsv line 1221. COPI vesicle coat complex, COPG2-COPZ1 variant. COPE O14579 x1, COPB2 P35606 x1, ARCN1 P48444 x1, COPB1 P53618 x1, COPA P53621 x1, COPZ1 P61923 x1, COPG2 Q9UBF2 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17360540, 14729954, 33378371.'

# COPG2 competes with COPG1 for COPZ1, the COPB1-ARCN1 pair and COPA-COPB2-COPE. One completed
# coat becomes a gamma2 coatomer available to SCYL1 and ARF4.
# Assume this zeta isoform can enter the existing gamma2 pool. PMIDs 18556652 and 24481816
# motivate the shared SCYL1 route but do not fix zeta choice. Only committed coats become
# available to KDEL receptor and GORAB sorting. Uncoating returns them to the same gamma2 pool.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume encounter limitation at 1 U combined input per contact. This effective law describes
# availability without establishing a binding affinity.
# Assume equal initial availability, supply and first-order free-chain loss for COPG2. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.bl_cpx_7803 import cage as cage
from runs.contributions.bl_cpx_7803 import copz1 as copz1
from runs.contributions.bl_cpx_7803 import delta_pair as delta_pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_scyl1 import coat as destination
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-7969, complex-9606.tsv line 1221. COPI vesicle coat complex, COPG2-COPZ1 variant. COPE O14579 x1, COPB2 P35606 x1, ARCN1 P48444 x1, COPB1 P53618 x1, COPA P53621 x1, COPZ1 P61923 x1, COPG2 Q9UBF2 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17360540, 14729954, 33378371. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.6 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    bind = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Commitment(Component):
    source = 'Assume this zeta isoform can enter the existing gamma2 pool. PMIDs 18556652 and 24481816 motivate the shared SCYL1 route but do not fix zeta choice. Only committed coats become available to KDEL receptor and GORAB sorting. Uncoating returns them to the same gamma2 pool.'
    precursor: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    dispatch = parameter(0.3 / T, nonnegative=True)
    commit = cycle(
        rate=dispatch * precursor,
        per_cycle=[spend(1, precursor), form(1, competent)], publish_extent=True,
    )


copg2 = cell.stock(cytosol, "free_copg2", U)
gamma_pair = cell.stock(cytosol, "cpx_7969_gamma_pair", U)
adaptor = cell.stock(cytosol, "cpx_7969_adaptor", U)
complete = cell.stock(cytosol, "cpx_7969_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=copg2).named("cpx_7969_copg2_access"),
    synthesis(copg2, 0.2 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(copg2, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=gamma_pair).named("cpx_7969_gamma_pair_access"),
    Contact(left=copg2, right=copz1, joined=gamma_pair).named("cpx_7969_gamma_pair_contact"),
    Access(pool=adaptor).named("cpx_7969_adaptor_access"),
    Contact(left=delta_pair, right=gamma_pair, joined=adaptor).named("cpx_7969_adaptor_contact"),
    Access(pool=complete).named("cpx_7969_complete_access"),
    Contact(left=cage, right=adaptor, joined=complete,
            on_rate=0.5 / (U * T)).named("cpx_7969_complete_contact"),
    Commitment(precursor=complete, competent=destination).named("cpx_7969_commit"),
)
start: dict[Stock, Quantity] = {
    copg2: 1 * U,
    gamma_pair: 0 * U,
    adaptor: 0 * U,
    complete: 0 * U,
}


# Select individual genes in expression_sources.DETAILED or HEPATOCYTE. Only selected chains
# replace their nominal U/T supply with shared ribosome initiation and completion. A
# configured locus uses finite Pol II and export. Other messages use effective arrival.
# Original protein starts and free-chain loss are unchanged.
# One completion returns one ribosome and supplies one chain. Any delivery waits use the
# illustrative 1/T translation completion scale. Joint occurrence of the RNA and assembled
# protein in hepatocytes is unresolved.

# Human COPG2, UniProtKB Q9UBF2, GO:0005829 cytosol (TAS). RefSeq Select NM_012133.6 has a
# matching protein length. Human Protein Atlas ENSG00000158623 reports 9.2 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "COPG2", copg2, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
