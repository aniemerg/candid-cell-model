'Human Complex Portal CPX-6528, complex-9606.tsv line 874. bZIP transcription factor complex, ATF4-CEBPD. ATF4 P18848 x1, CEBPD P49716 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20102225, 23661758, 28186491, 28566324.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown. Follow l04_atf4_fos and assume rapid
# exchange of cytosol-indexed ATF4 with the nucleus.
# How does this pair affect the availability of ATF4 for the c-Fos pair? Record only the pair
# and its release. Do not assign a promoter, action on DNA or a specific downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 10 T mean time scale before competing draws.
# Free CEBPD starts at 0.2 U. Its assumed 0.02/T loss gives a free mean lifetime of 50 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l06_atf4_nfe2l2 import factor as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-6528, complex-9606.tsv line 874. bZIP transcription factor complex, ATF4-CEBPD. ATF4 P18848 x1, CEBPD P49716 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20102225, 23661758, 28186491, 28566324. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_cebpd", U)
pair = cell.stock(nucleus, "cpx_6528_atf4_cebpd", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6528_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_6528_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.02 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.2 * U,
    pair: 0 * U,
}


# Select individual genes in expression_sources.DETAILED or HEPATOCYTE. Only selected chains
# replace their nominal U/T supply with shared ribosome initiation and completion. A
# configured locus uses finite Pol II and export. Other messages use effective arrival.
# Original protein starts and free-chain loss are unchanged.
# One completion returns one ribosome and supplies one chain. Any delivery waits use the
# illustrative 1/T translation completion scale. Joint occurrence of the RNA and assembled
# protein in hepatocytes is unresolved.

# Human CEBPD, UniProtKB P49716, GO:0005634 nucleus (IBA). RefSeq Select NM_005195.4 has a
# matching protein length. Human Protein Atlas ENSG00000221869 reports 181 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Combine folding and nuclear entry in one effective transit. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "CEBPD", right, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
