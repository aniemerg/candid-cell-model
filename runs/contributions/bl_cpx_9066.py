'Human Complex Portal CPX-9066, complex-9606.tsv line 1560. CoREST transcriptional corepressor complex, RCOR2-HDAC1 variant. KDM1A O60341 x1, HDAC1 Q13547 x1, RCOR2 Q8IZ40 x1, FAD CHEBI:57692 x1 bound on KDM1A. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 32101746, 16885027, 16140033.'

# Nuclear RCOR2 and HDAC1 compete for the same FAD-loaded KDM1A. Infer this variant by paralogy
# with CPX-8943, PMID 32101746. Count one FAD with each KDM1A, whether released or held in the
# trimer. Only the completed assembly can remove H3K27 acetyl groups on accessible nucleosomes.
# The RCOR3 and HDAC1 complexes in l10_corest remain preassembled.
# eLife 57663 Table 1, doi:10.7554/eLife.57663, H3K27ac nucleosomes at 100 nM and 37 C. Borrow
# the measured CoREST to NuRD V/E ratio, 0.093 to 0.0077 per minute, on the illustrative NuRD
# 0.4/(U T) scale of l07_corest. Transfer across forms is assumed. No conversion of minutes to
# T. Water is buffered. Restore an unmarked site and one acetate per deacetylation. Do not
# infer KDM1A demethylation or locus preference.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for RCOR2. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_cbx4_sumo import hdac as hdac1
from runs.contributions.l07_sin3b import Sin3bErasure, acetate
from runs.contributions.l09_jade2 import lsd1 as lsd1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import acetylated, unmarked
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-9066, complex-9606.tsv line 1560. CoREST transcriptional corepressor complex, RCOR2-HDAC1 variant. KDM1A O60341 x1, HDAC1 Q13547 x1, RCOR2 Q8IZ40 x1, FAD CHEBI:57692 x1 bound on KDM1A. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 32101746, 16885027, 16140033. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


rcor2 = cell.stock(nucleus, "free_rcor2", U)
arm = cell.stock(nucleus, "cpx_9066_arm", U)
complete = cell.stock(nucleus, "cpx_9066_complete", U)
access_fraction = 0
parts: tuple[Component, ...] = (
    Access(pool=rcor2).named("cpx_9066_rcor2_access"),
    synthesis(rcor2, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(rcor2, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=arm).named("cpx_9066_arm_access"),
    Contact(left=rcor2, right=hdac1, joined=arm).named("cpx_9066_arm_contact"),
    Contact(left=arm, right=lsd1, joined=complete,
            on_rate=0.2 / (U * T)).named("cpx_9066_complete_contact"),
    Sin3bErasure(catalyst=complete, substrate=acetylated, available=unmarked, product=acetate,
                 activity=(access_fraction * 0.4 * 0.093 / 0.0077) / (U * T)).named("cpx_9066_erase"),
)
start: dict[Stock, Quantity] = {
    rcor2: 1 * U,
    arm: 0 * U,
    complete: 0 * U,
}
