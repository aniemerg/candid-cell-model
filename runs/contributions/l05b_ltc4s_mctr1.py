"""R-HSA-9026780. The other enzyme of the same conjugation: LTC4S makes
MCTR1 too, and now the two of them and the hydrolase all pull on one
epoxide.

l05b_gstm4_mctr1 built the GSTM4 branch of this step and flagged this
one as the alternative the same work reports. The event exists
separately, so it is built separately, with the same chemistry component
reused and no second product pool: both enzymes form the one MCTR1 pool
declared there, which is what the molecule's identity requires.

Evidence, and what it does not settle. Dalli, Serhan and colleagues
identified both enzymes for this conjugation in human macrophages (PMID
27791009, with PMID 26881986 and PMID 25324525 for the pathway and the
earlier characterization). Which of them carries the flux in a given
cell is not settled there and is not claimed here: in this cell the
split follows from the two assumed abundances and the one shared
glutathione pool, so it is an illustration of competition, not a
prediction of contribution.

The molecular form. The event names the LTC4S trimer. The enzyme
(Q16873) is a MAPEG-family homotrimer in the nuclear envelope and ER
membrane with its sites at the subunit interfaces, so unlike the soluble
GSTM4 dimer it works at a membrane face. As in l11_copii and the other
modules here, cytosol indexes that face, and one U is one trimer, with
turnover counted per trimer rather than per interface site; that is the
accounting choice to revisit if site occupancy matters.

What limits it, and what sees the change. The same two inputs as the
GSTM4 branch, and now more sharply: the 13S,14S-epoxy maresin that
l10_alox12_maresin owns is drawn on by four components once this lands,
the EPHX2 hydrolysis to maresin 2, the non-enzymatic opening, the GSTM4
conjugation and this one, all under that module's single policy; and
reduced glutathione from the pool l06_cth owns, which the GPX1 reduction
upstream of this very substrate also spends, under the policy l01_sqor
holds. One glutathione leaves the free pool for good per conjugate, as
there. Downstream, MCTR1 remains terminal in this cell, since the GGT
and dipeptidase steps to MCTR2 and MCTR3 are separate events.

Not modeled. This enzyme's canonical reaction, glutathione transfer to
leukotriene A4, is absent because no LTA4 pool exists in this cell; if
one is added, that reaction belongs with its own event, and this
module's enzyme stock is the one it should reuse.

Implemented and parse-checked only. Not exercised in a run.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05b_gstm4_mctr1 import MaresinConjugation, product as mctr1
from runs.contributions.l06_cth import gsh
from runs.contributions.l10_alox12_maresin import epoxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrimericConjugation(MaresinConjugation):
    source = (
        "R-HSA-9026780 with PMID 27791009: the LTC4S trimer transfers "
        "glutathione to 13S,14S-epoxy-DHA to give MCTR1. The same "
        "component as the GSTM4 branch in l05b_gstm4_mctr1, with its "
        "assumed 1/(U T) at unit enzyme and epoxide and its 1 U "
        "glutathione midpoint kept identical, so the two enzymes are "
        "distinguished here only by abundance and not by a rate nobody "
        "measured. Measured: the enzymes and the chemistry, not the "
        "kinetics. The trimer is read and retained, so its three "
        "interface sites are not resolved. One epoxide and one "
        "glutathione spent per conjugate, water and protons buffered."
    )


# Declared and owned here: the LTC4S trimer, with its one supply and one
# loss. The product keeps its owner (l05b_gstm4_mctr1), the epoxide
# l10_alox12_maresin with its policy, and the reduced glutathione
# l06_cth. Nothing draws on a pool declared here, so it needs no policy.
enzyme = cell.stock(cytosol, "active_ltc4s_trimer", U)
# LTC4S forms a 3-chain enzyme. Mature LTC4S counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
ltc4s_assembly = homomer(
    "LTC4S", cytosol, enzyme, ((1, 1, 2), (1, 2, 3)),
    particles=True, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q16873 (LTC4S), RHEA:17617, PMID 17632546, 17632548. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    TrimericConjugation(enzyme=enzyme, substrate=epoxide, thiol=gsh, conjugate=mctr1,
                        ).named("l05b_ltc4s_mctr1_conjugation"),
    synthesis(ltc4s_assembly.chain, 3 * (0.05 * U / T), source=(
        "Unknown, not zero: no LTC4S abundance was supplied for this cell "
        "type. A synthetic supply balancing 1 U trimer against the loss "
        "below, matched to the GSTM4 dimer reference so neither enzyme is "
        "given an unearned advantage. It absorbs transcription, "
        "translation, membrane insertion and trimerization."
    )),
    degradation(enzyme, 0.05 / T, source=(
        "Assume a 20 T mean lifetime, as for the GSTM4 dimer, so the two "
        "branches differ only where the evidence does."
    )),
)
# Reference abundance, not a measurement. With both enzymes present the
# epoxide is divided four ways and the glutathione three ways at least;
# removing either enzyme shows how much of the conjugate that one
# carries, and removing both returns the epoxide to maresin 2 and the
# opened isomers.
start: dict[Stock, Quantity] = {enzyme: 1 * U}
parts = (*parts, *ltc4s_assembly.parts)
start.update(ltc4s_assembly.start)
