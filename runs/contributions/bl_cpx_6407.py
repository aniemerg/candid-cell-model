'Human Complex Portal CPX-6407, complex-9606.tsv line 830. bZIP transcription factor complex, ATF2-ATF3. ATF2 P15336 x1, ATF3 P18847 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31799611, 28186491, 23661758, 20102225.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown.
# How does this pair affect the availability of ATF2 for phosphorylation and c-Fos pairing?
# Record only the pair and its release. Do not assign a promoter, action on DNA or a specific
# downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 10 T mean time scale before competing draws.
# Free ATF3 starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T. Supply
# combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l07_atf2 import free as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-6407, complex-9606.tsv line 830. bZIP transcription factor complex, ATF2-ATF3. ATF2 P15336 x1, ATF3 P18847 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31799611, 28186491, 23661758, 20102225. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_atf3", U)
pair = cell.stock(nucleus, "cpx_6407_atf2_atf3", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6407_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_6407_free_chain_access"),
    synthesis(right, 0.1 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    pair: 0 * U,
}


# Select individual genes in expression_sources.DETAILED or HEPATOCYTE. Only selected chains
# replace their nominal U/T supply with shared ribosome initiation and completion. A
# configured locus uses finite Pol II and export. Other messages use effective arrival.
# Original protein starts and free-chain loss are unchanged.
# One completion returns one ribosome and supplies one chain. Any delivery waits use the
# illustrative 1/T translation completion scale. Joint occurrence of the RNA and assembled
# protein in hepatocytes is unresolved.

# Human ATF3, UniProtKB P18847, GO:0005634 nucleus (IDA, PMID 7515060). RefSeq Select
# NM_001674.4 has a matching protein length. Human Protein Atlas ENSG00000162772 reports 47.9
# nCPM in hepatocytes, a whole-gene RNA weight only.
# Assume one cytosolic maturation wait followed by nuclear entry. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "ATF3", right, route="nuclear_folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
