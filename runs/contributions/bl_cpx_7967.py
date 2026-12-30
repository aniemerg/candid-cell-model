'Human Complex Portal CPX-7967, complex-9606.tsv line 1219. SCF E3 ubiquitin ligase complex, FBXO28 variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, FBXO28 Q9NVF7 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 23776131, 34445249, 15520277, 36115843.'

# Assume a nuclear FBXO28 cohort, motivated by MYC transcriptional complexes. Each assembled
# unit contains one FBXO28 and a competent SKP1, CUL1 and RBX1 core, retaining its activation
# state. Only assembly is resolved.
# A core held here cannot simultaneously bind KDM2A or FBXL14. Reversible exchange uses the
# same nuclear supply. Client selection and transfer chemistry remain unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 12.5 T mean time scale before competing draws.
# Intact tetramer retirement removes all four chain equivalents and the associated activation
# state together.
# Free FBXO28 starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_kdm2a import core as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-7967, complex-9606.tsv line 1219. SCF E3 ubiquitin ligase complex, FBXO28 variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, FBXO28 Q9NVF7 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 23776131, 34445249, 15520277, 36115843. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
    scale = parameter(1.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_fbxo28", U)
pair = cell.stock(nucleus, "cpx_7967_skp1_cul1_rbx1_fbxo28", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_7967_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_7967_tetramer_access"),
    degradation(pair, 0.02 / T,
                source="Assume loss of one intact nuclear ligase and its activation state."),
    Access(pool=right).named("cpx_7967_free_chain_access"),
    synthesis(right, 0.05 * U / T,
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

# Human FBXO28, UniProtKB Q9NVF7, GO:0005634 nucleus (EXP, PMID 27754753). RefSeq Select
# NM_015176.4 has a matching protein length. Human Protein Atlas ENSG00000143756 reports 79.4
# nCPM in hepatocytes, a whole-gene RNA weight only.
# Combine folding and nuclear entry in one effective transit. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "FBXO28", right, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
