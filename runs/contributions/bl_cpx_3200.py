'Human Complex Portal CPX-3200, complex-9606.tsv line 2506. KIF3 complex variant AC-KAP3. KIF3C O14782 x1, KIFAP3 Q92845 x1, KIF3A Q9Y496 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 23750925.'

# KIFAP3, also called KAP3, joins a KIF3A and KIF3C motor dimer (CPX-3199). The human trimer is
# inferred by paralogy. Its KIF3C chain distinguishes it from the KIF3B motor.
# The optional free KIF3A and KIFAP3 cohorts supply both variants. Capture here can reduce
# KIF3B motor completion. Cargo and motility of the AC variant remain unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The first two inputs form one intermediate. It binds one unit of the last input. Each release
# reverses the most recent step, with equal first-order rates assumed for lack of separate
# estimates.
# Assume finite encounter capacity at completion.
# Free KIF3C starts at 0.2 U. Its assumed 0.01/T loss gives a free mean lifetime of 100 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kifap3 import a as left
from runs.contributions.l12_kifap3 import kap as third
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-3200, complex-9606.tsv line 2506. KIF3 complex variant AC-KAP3. KIF3C O14782 x1, KIFAP3 Q92845 x1, KIF3A Q9Y496 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 23750925. Assumed limited kinetics in U and T.'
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
    release = parameter(0.02 / T, nonnegative=True)
    unbind = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )
    scale = parameter(0.5 * U, within=(0.05, 5))
    completion = parameter(0.2 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * pair * third / (1 + (pair + third) / scale),
        per_cycle=[spend(1, pair), spend(1, third), form(1, assembled)],
        publish_extent=True,
    )
    reopen = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, pair), form(1, third)], publish_extent=True,
    )


right = cell.stock(cytosol, "free_kif3c", U)
pair = cell.stock(cytosol, "cpx_3200_intermediate", U)
assembled = cell.stock(cytosol, "cpx_3200_complete", U)
route = Assembly(
    left=left, right=right, third=third, pair=pair,
    assembled=assembled,
).named("cpx_3200_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_3200_intermediate_access"),
    Access(pool=right).named("cpx_3200_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.01 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.2 * U,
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

# Human KIF3C, UniProtKB O14782, GO:0005829 cytosol (TAS). RefSeq Select NM_002254.8 has a
# matching protein length. Human Protein Atlas ENSG00000084731 reports 0.5 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "KIF3C", right, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
