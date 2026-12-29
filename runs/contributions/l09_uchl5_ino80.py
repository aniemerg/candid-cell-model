"""The INO80 complex holds UCH37 and switches its activity off.

Q9Y5K5, PMID 18922472 (Yao et al. 2008, Mol Cell, human cells and purified
complexes): UCH37 is activated by its proteasome partner RPN13/ADRM1 and
inhibited by the hINO80 chromatin-remodelling complex, with NFRKB as the
subunit involved, so its deubiquitinase activity is modulated both
positively and negatively through dynamic partner interactions, and the
proteasome and INO80 compete for the enzyme.

l09_uchl5 keeps free UCH37, its RPN13-bound form and the branched
triubiquitin it cuts, with RPN13 enhancement already in that law. The
inhibitory partner was missing. Add an INO80 cohort that binds free UCH37
reversibly into an inactive complex, so it competes with RPN13 and with the
TGFBR1 route of l09_uchl5_tgfbr1 for one enzyme pool.

So a chromatin-remodeller pulse now lowers branched-chain hydrolysis and the
monomer and K63 dimer it returns, which AMSH and AMSH-LP also draw on. The
INO80 cohort starts at zero, so the default cell is unchanged.

Only the inhibitory arm is added: the activating arm is already in the
existing rate law, and the INO80 subunit composition, its chromatin work and
the proposed cooperation with the proteasome are not modeled. Implemented,
not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uchl5 import free as uchl5
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ino80Sequestration(InhibitorBinding):
    source = (
        "PMID 18922472 for the inhibition and the competition with the "
        "proteasome partner. No affinity or rate is reported. Borrow the "
        "1/(U T) capture and 2 T residence this cell uses for such "
        "contacts, as l09_uchl5 does for RPN13. One INO80 equivalent per "
        "enzyme, with the other subunits implicit in that unit, and full "
        "inhibition while bound, which is the limiting case of the "
        "reported reduction."
    )


complex_free = cell.stock(cytosol, "available_ino80_complex", U)
held = cell.stock(cytosol, "ino80_uchl5", U)
# Free UCH37 keeps its declaration, starting amount, policy and turnover in
# l09_uchl5, which also owns the RPN13 arm.
parts: tuple[Component, ...] = (
    Ino80Sequestration(inhibitor=complex_free, partner=uchl5, bound=held).named("l09_ino80_holds_uchl5"),
    Access(pool=complex_free).named("l09_available_ino80_access"),
    Access(pool=held).named("l09_ino80_uchl5_access"),
    synthesis(complex_free, 0 * U / T, source="Optional assembled INO80 cohort."),
    degradation(complex_free, 0.05 / T, source="Assume a 20 T lifetime for the assembled complex."),
)
# Each held unit counts one UCH37 and one INO80 equivalent.
start: dict[Stock, Quantity] = {complex_free: 0 * U, held: 0 * U}
