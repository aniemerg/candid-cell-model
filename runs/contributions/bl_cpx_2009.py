'Human Complex Portal CPX-2009, complex-9606.tsv line 2045. Cyclin B3-CDK2 complex. CDK2 P24941 x1, CCNB3 Q8WWL7 x1. ECO:0000353(physical interaction evidence used in manual assertion).'

# In a context expressing cyclin B3, nuclear binding uses the same free CDK2 as E-type cyclins.
# This does not assume B3 is generally present.
# Retain both chains in the reversible complex and leave the kinase activation state
# unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.8 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 6.67 T mean time scale before competing draws.
# Free CCNB3 starts at 0.6 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_cdk2 import cdk2 as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-2009, complex-9606.tsv line 2045. Cyclin B3-CDK2 complex. CDK2 P24941 x1, CCNB3 Q8WWL7 x1. ECO:0000353(physical interaction evidence used in manual assertion). Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.8 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    scale = parameter(0.8 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_ccnb3", U)
pair = cell.stock(nucleus, "cpx_2009_cdk2_ccnb3", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_2009_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_2009_free_chain_access"),
    synthesis(right, 0.1 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.6 * U,
    pair: 0 * U,
}


# Select individual genes in expression_sources.DETAILED or HEPATOCYTE. Only selected chains
# replace their nominal U/T supply with shared ribosome initiation and completion. A
# configured locus uses finite Pol II and export. Other messages use effective arrival.
# Original protein starts and free-chain loss are unchanged.
# One completion returns one ribosome and supplies one chain. Any delivery waits use the
# illustrative 1/T translation completion scale. Joint occurrence of the RNA and assembled
# protein in hepatocytes is unresolved.

# Human CCNB3, UniProtKB Q8WWL7, GO:0005634 nucleus (IBA). RefSeq Select NM_033031.3 has a
# matching protein length. Human Protein Atlas ENSG00000147082 reports 0.8 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Treat this as a context with cyclin B3 expression. The abundance observation does not
# establish a cycling hepatocyte.
# Assume one cytosolic maturation wait followed by nuclear entry. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "CCNB3", right, route="nuclear_folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
