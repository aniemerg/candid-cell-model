'Human Complex Portal CPX-7904, complex-9606.tsv line 1201. SCF E3 ubiquitin ligase complex, FBXO5 variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, FBXO5 Q9UKT4 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 15520277, 35634770, 34445249.'

# Human GO annotation 752092 (2026-05-21), GO:0005829, R-HSA-174159 TAS, motivates a cytosolic
# fraction. Restrict this cohort to unoccupied FBXO5, excluding APC/C-bound EMI1. The inferred
# SCF assembly holds one FBXO5 and one whole preactivated SKP1, CUL1 and RBX1 set. No substrate
# identity or transfer rate follows from these annotations.
# Binding sequesters a set from FBXO17 recruitment and nuclear exchange. Count one core per
# occupied tetramer, including its activation state, until release or intact loss. No new core
# source is assumed.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 10 T mean time scale before competing draws.
# Assume bound copies remain protected from turnover over the modeled interval. Dissociation
# returns their components for reuse.
# Free FBXO5 starts at 0.2 U. Its assumed 0.02/T loss gives a free mean lifetime of 50 T.
# Supply combines synthesis, maturation and delivery at 0.02 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_fbxo17 import core as left
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-7904, complex-9606.tsv line 1201. SCF E3 ubiquitin ligase complex, FBXO5 variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, FBXO5 Q9UKT4 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 15520277, 35634770, 34445249. Assumed limited kinetics in U and T.'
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


right = cell.stock(cytosol, "free_fbxo5", U)
pair = cell.stock(cytosol, "cpx_7904_skp1_cul1_rbx1_fbxo5", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_7904_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_7904_free_chain_access"),
    synthesis(right, 0.02 * U / T,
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

# Human FBXO5, UniProtKB Q9UKT4, GO:0005829 cytosol (TAS). RefSeq Select NM_012177.5 has a
# matching protein length. Human Protein Atlas ENSG00000112029 reports 2.9 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "FBXO5", right, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
