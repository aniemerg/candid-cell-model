'Human Complex Portal CPX-6422, complex-9606.tsv line 844. bZIP transcription factor complex, ATF2-JUND. ATF2 P15336 x1, JUND P17535 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20102225, 31799611, 28186491, 23661758.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown. Assume a separate free JUND cohort
# alongside the preformed AP1 complexes in l04_jund_fth1.
# How does this pair affect the availability of ATF2 for phosphorylation and c-Fos pairing?
# Record only the pair and its release. Do not assign a promoter, action on DNA or a specific
# downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 5 T mean time scale before competing draws.
# Free JUND starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T. Supply
# combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l07_atf2 import free as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-6422, complex-9606.tsv line 844. bZIP transcription factor complex, ATF2-JUND. ATF2 P15336 x1, JUND P17535 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20102225, 31799611, 28186491, 23661758. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_jund", U)
pair = cell.stock(nucleus, "cpx_6422_atf2_jund", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6422_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_6422_free_chain_access"),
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

# Human JUND, UniProtKB P17535, GO:0005634 nucleus (IEA). RefSeq Select NM_005354.6 has a
# matching protein length. Human Protein Atlas ENSG00000130522 reports 551.9 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Combine folding and nuclear entry in one effective transit. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "JUND", right, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
