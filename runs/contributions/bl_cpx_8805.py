'Human Complex Portal CPX-8805, complex-9606.tsv line 1501. FOXP2-FOXP4 transcription factor complex. FOXP2 O15409 x1, FOXP4 Q8IVH2 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 25027557, 37485372.'

# The human FOXP4 and FOXP2 interaction supports an alternative to free FOXP2. Assume a free
# FOXP2 binding unit represents one available isoform 1 chain, following the one-factor
# occupancy convention of l07_foxp2.
# A heterodimer temporarily withholds one FOXP2 from SRPX2 promoter recruitment. Neither
# promoter identity nor activity is assigned to the dimer.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 10 T mean time scale before competing draws.
# Free FOXP4 starts at 1 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T. Supply
# combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l07_foxp2 import factor as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-8805, complex-9606.tsv line 1501. FOXP2-FOXP4 transcription factor complex. FOXP2 O15409 x1, FOXP4 Q8IVH2 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 25027557, 37485372. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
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


right = cell.stock(nucleus, "free_foxp4", U)
pair = cell.stock(nucleus, "cpx_8805_foxp2_foxp4", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_8805_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_8805_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 1 * U,
    pair: 0 * U,
}


# Select individual genes in expression_sources.DETAILED or HEPATOCYTE. Only selected chains
# replace their nominal U/T supply with shared ribosome initiation and completion. A
# configured locus uses finite Pol II and export. Other messages use effective arrival.
# Original protein starts and free-chain loss are unchanged.
# One completion returns one ribosome and supplies one chain. Any delivery waits use the
# illustrative 1/T translation completion scale. Joint occurrence of the RNA and assembled
# protein in hepatocytes is unresolved.

# Human FOXP4, UniProtKB Q8IVH2, GO:0005634 nucleus (IDA, PMID 25027557). RefSeq Select
# NM_001012426.2 has a matching protein length. Human Protein Atlas ENSG00000137166 reports
# 25.1 nCPM in hepatocytes, a whole-gene RNA weight only.
# Assume one cytosolic maturation wait followed by nuclear entry. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "FOXP4", right, route="nuclear_folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
