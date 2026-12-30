'Human Complex Portal CPX-3230, complex-9606.tsv line 2517. CLOCK-BMAL2 transcription complex. CLOCK O15516 x1, BMAL2 Q8WYA1 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 23887727.'

# Nuclear CLOCK and BMAL2 form an alternative heterodimer by paralogy. BMAL2 is also called
# ARNTL2. Assume reversible association in a context expressing both partners.
# What happens to free CLOCK available to the existing BMAL1 pairing reaction when BMAL2 can
# bind? Leave the activity of bound CLOCK and BMAL2 unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 20 T mean time scale before competing draws.
# Free BMAL2 starts at 0.3 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.015 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l07_arntl import clock as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-3230, complex-9606.tsv line 2517. CLOCK-BMAL2 transcription complex. CLOCK O15516 x1, BMAL2 Q8WYA1 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 23887727. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_bmal2", U)
pair = cell.stock(nucleus, "cpx_3230_clock_bmal2", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_3230_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_3230_free_chain_access"),
    synthesis(right, 0.015 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.3 * U,
    pair: 0 * U,
}


# Select individual genes in expression_sources.DETAILED or HEPATOCYTE. Only selected chains
# replace their nominal U/T supply with shared ribosome initiation and completion. A
# configured locus uses finite Pol II and export. Other messages use effective arrival.
# Original protein starts and free-chain loss are unchanged.
# One completion returns one ribosome and supplies one chain. Any delivery waits use the
# illustrative 1/T translation completion scale. Joint occurrence of the RNA and assembled
# protein in hepatocytes is unresolved.

# Human BMAL2, UniProtKB Q8WYA1, GO:0005634 nucleus (IDA, PMID 12055078). RefSeq Select
# NM_020183.6 has a matching protein length. Human Protein Atlas ENSG00000029153 reports 12.9
# nCPM in hepatocytes, a whole-gene RNA weight only.
# Assume one cytosolic maturation wait followed by nuclear entry. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "BMAL2", right, route="nuclear_folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
