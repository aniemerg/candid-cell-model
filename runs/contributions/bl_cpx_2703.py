'Human Complex Portal CPX-2703, complex-9606.tsv line 2364. Cleavage stimulation factor complex, CSTF2T variant. CSTF1 Q05048 x2, CSTF3 Q12996 x2, CSTF2T Q9H0L4 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 10669729, 29186539, 35177536, 24957598.'

# Alternative cleavage stimulation factor using CSTF2T, with two copies each of the three
# chains. Assume the public canonical sequence of association in a context with CSTF2T.
# How does CSTF2T capture of cytosolic CSTF3 change the supply of CSTF3 and nuclear CSTF1
# available for canonical CSTF assembly? Follow l04_cstf for implicit import of a cytosolic
# pair, then nuclear trimer formation and pairing of two trimers. Do not credit extra RNA
# processing.
# The terminal state releases two trimers.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# One CSTF2T and one CSTF3 enter together, taking one CSTF1 in the nucleus. Two trimers enter
# each hexamer. The symmetry factor counts equivalent pairs once.
# Free CSTF2T starts at 0.5 U. Its assumed 0.04/T loss gives a free mean lifetime of 25 T.
# Supply combines synthesis, maturation and delivery at 0.08 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_cstf import one as third
from runs.contributions.l04_cstf import three as left
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-2703, complex-9606.tsv line 2364. Cleavage stimulation factor complex, CSTF2T variant. CSTF1 Q05048 x2, CSTF3 Q12996 x2, CSTF2T Q9H0L4 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 10669729, 29186539, 35177536, 24957598. Assumed exchange kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    capture = parameter(0.8 / (U * T), nonnegative=True)
    complete = parameter(0.5 / (U * T), nonnegative=True)
    pair_rate = parameter(0.35 / (U * T), nonnegative=True)
    # As in the canonical branch, the first commitment includes nuclear arrival.
    enter = cycle(
        rate=capture * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    assemble = cycle(
        rate=complete * pair * third,
        per_cycle=[spend(1, pair), spend(1, third), form(1, trimer)], publish_extent=True,
    )
    dimerize = cycle(
        rate=pair_rate * trimer * trimer / 2,
        per_cycle=[spend(2, trimer), form(1, hexamer)], publish_extent=True,
    )
    release = parameter(0.12 / T, nonnegative=True)
    separate = cycle(
        rate=release * hexamer,
        per_cycle=[spend(1, hexamer), form(2, trimer)], publish_extent=True,
    )


right = cell.stock(cytosol, "free_cstf2t", U)
pair = cell.stock(nucleus, "cpx_2703_cstf3_cstf2t", U)
trimer = cell.stock(nucleus, "cpx_2703_cstf3_cstf2t_cstf1", U)
hexamer = cell.stock(nucleus, "cpx_2703_cstf2t_hexamer", U)
route = Assembly(
    left=left, right=right, third=third, pair=pair,
    trimer=trimer, hexamer=hexamer,
).named("cpx_2703_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_2703_free_chain_access"),
    synthesis(right, 0.08 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.04 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    pair: 0 * U,
    trimer: 0 * U,
    hexamer: 0 * U,
}


# Select individual genes in expression_sources.DETAILED or HEPATOCYTE. Only selected chains
# replace their nominal U/T supply with shared ribosome initiation and completion. A
# configured locus uses finite Pol II and export. Other messages use effective arrival.
# Original protein starts and free-chain loss are unchanged.
# One completion returns one ribosome and supplies one chain. Any delivery waits use the
# illustrative 1/T translation completion scale. Joint occurrence of the RNA and assembled
# protein in hepatocytes is unresolved.

# Human CSTF2T, UniProtKB Q9H0L4, GO:0005634 nucleus (IEA). RefSeq Select NM_015235.3 has a
# matching protein length. Human Protein Atlas ENSG00000177613 reports 17.7 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Consider a cytosolic precursor associating with CSTF3 before nuclear entry. The cytosolic
# intermediate is an assumption.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "CSTF2T", right, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
