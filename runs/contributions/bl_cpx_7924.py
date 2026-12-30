'Human Complex Portal CPX-7924, complex-9606.tsv line 1207. SCF E3 ubiquitin ligase complex, FBXO11 variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, FBXO11 Q86XK2 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23478441, 34445249, 17098746, 15520277.'

# Assume a nuclear FBXO11 cohort, motivated by DTL regulation. Each assembled unit contains one
# FBXO11 and a competent SKP1, CUL1 and RBX1 core, retaining its activation state. Only
# assembly is resolved.
# A core held here cannot simultaneously bind KDM2A or FBXL14. Reversible exchange uses the
# same nuclear supply. Client selection and transfer chemistry remain unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 20 T mean time scale before competing draws.
# Intact tetramer retirement removes all four chain equivalents and the associated activation
# state together.
# Free FBXO11 starts at 0.5 U. Its assumed 0.02/T loss gives a free mean lifetime of 50 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_kdm2a import core as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-7924, complex-9606.tsv line 1207. SCF E3 ubiquitin ligase complex, FBXO11 variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, FBXO11 Q86XK2 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23478441, 34445249, 17098746, 15520277. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.8 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_fbxo11", U)
pair = cell.stock(nucleus, "cpx_7924_skp1_cul1_rbx1_fbxo11", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_7924_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_7924_tetramer_access"),
    degradation(pair, 0.02 / T,
                source="Assume loss of one intact nuclear ligase and its activation state."),
    Access(pool=right).named("cpx_7924_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.02 / T,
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

# Human FBXO11, UniProtKB Q86XK2, GO:0005634 nucleus (IDA, PMID 25827072). RefSeq Select
# NM_001190274.2 has a matching protein length. Human Protein Atlas ENSG00000138081 reports
# 103.9 nCPM in hepatocytes, a whole-gene RNA weight only.
# Combine folding and nuclear entry in one effective transit. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "FBXO11", right, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
