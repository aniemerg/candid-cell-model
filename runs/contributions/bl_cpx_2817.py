'Human Complex Portal CPX-2817, complex-9606.tsv line 2407. CRL4-DCAF10 E3 ubiquitin ligase complex, CUL4A variant. RBX1 P62877 x1, CUL4A Q13619 x1, DDB1 Q16531 x1, DCAF10 Q5QP82 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 16949367, 33898171.'

# Assume DDB1 binds one DCAF10 before the module engages a preactivated CUL4A and RBX1
# scaffold. CRBN and DCAF13 draw on the same DDB1 and CUL4A supplies. Bound scaffolds retain
# their activation state.
# Human GO annotation 469212 GO:0005654 TAS R-HSA-8952638 (2026-05-21) motivates a nuclear
# DCAF10 fraction. Cytosolic distribution, assembly order, client selection and substrate
# transfer remain unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The first two inputs form one intermediate. It binds one unit of the last input. Each release
# reverses the most recent step, with equal first-order rates assumed for lack of separate
# estimates.
# Assume bound copies remain protected from turnover over the modeled interval. Dissociation
# returns their components for reuse.
# Assume dilute association at completion.
# Free DCAF10 starts at 0.5 U. Its assumed 0.02/T loss gives a free mean lifetime of 50 T.
# Supply combines synthesis, maturation and delivery at 0.02 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_crbn import cul4a as third
from runs.contributions.l09_crbn import ddb1 as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-2817, complex-9606.tsv line 2407. CRL4-DCAF10 E3 ubiquitin ligase complex, CUL4A variant. RBX1 P62877 x1, CUL4A Q13619 x1, DDB1 Q16531 x1, DCAF10 Q5QP82 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 16949367, 33898171. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(0.2 / (U * T), nonnegative=True)
    associate = cycle(
        rate=capture * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    release = parameter(0.05 / T, nonnegative=True)
    unbind = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )
    completion = parameter(0.15 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * pair * third,
        per_cycle=[spend(1, pair), spend(1, third), form(1, assembled)],
        publish_extent=True,
    )
    reopen = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, pair), form(1, third)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_dcaf10", U)
pair = cell.stock(nucleus, "cpx_2817_intermediate", U)
assembled = cell.stock(nucleus, "cpx_2817_complete", U)
route = Assembly(
    left=left, right=right, third=third, pair=pair,
    assembled=assembled,
).named("cpx_2817_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_2817_intermediate_access"),
    Access(pool=right).named("cpx_2817_free_chain_access"),
    synthesis(right, 0.02 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.02 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    pair: 0 * U,
    assembled: 0 * U,
}


# Select individual genes in expression_sources.DETAILED or HEPATOCYTE. Only selected chains
# replace their nominal U/T supply with shared ribosome initiation and completion. A
# configured locus uses finite Pol II and export. Other messages use effective arrival.
# Original protein starts and free-chain loss are unchanged.
# One completion returns one ribosome and supplies one chain. Any delivery waits use the
# illustrative 1/T translation completion scale. Joint occurrence of the RNA and assembled
# protein in hepatocytes is unresolved.

# Human DCAF10, UniProtKB Q5QP82, GO:0005654 nucleoplasm (TAS). RefSeq Select NM_024345.5 has
# a matching protein length. Human Protein Atlas ENSG00000122741 reports 81.4 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume one cytosolic maturation wait followed by nuclear entry. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "DCAF10", right, route="nuclear_folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
