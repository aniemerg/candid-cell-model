"""R-HSA-5655955. OLAH cuts the growing chain off FASN at ten carbons, so
the same synthase makes a medium-chain acid instead of palmitate.

Reactome hydrolyses the decanoyl-FASN dimer to decanoate and the free
dimer. Libertini and Smith 1978 (J Biol Chem 253:1393-401, PMID 627544)
purified the lactating rat mammary thioesterase that modifies the
product specificity of fatty acid synthetase, which is what this enzyme
does: it does not change the chemistry of chain building, it decides
where the chain stops. Tai, Pazirandeh and Smith 1987 (J Biol Chem
262:1570-4, PMID 3805044) then showed the interaction of thioesterase II
with the synthase depends on acyl chains being present on the synthase,
so the enzyme engages the loaded synthase and not the empty one.

What this joins. l02_fasn runs one processive route that restricts the
output to C16:0 and feeds the free palmitate that ACSL1 activates. It
holds no acyl intermediates, so there is no decanoyl-FASN state to
hydrolyse on its own. This adds the terminating branch as one lumped
cycle on the same dimer, with the four-round C10 stoichiometry in place
of the seven-round C16 one, which is the honest way to represent a
decision made at an intermediate the cell does not resolve. Its product
is the cytosolic decanoate that l06_acot7_c10 also forms from
decanoyl-CoA, and from there the medium-chain route of l06_decanoyl and
the CPT1, CACT and CPT2 carnitine esters already carry C10.

Which free partner becomes limiting, and what sees it. Three things the
palmitate route also needs. The active FASN dimer, read as catalyst by
both branches, so a thioesterase cohort re-routes the same enzyme rather
than adding capacity. Malonyl-CoA, which the elongase of l10_elovl2 and
the decarboxylase of l10_mlycd already spend alongside FASN and which
gets its one share in l02_fasn with this change. And cytosolic NADPH,
shared with TXNRD1 and every reductive route in this cell: because the
C10 branch needs eight reducing equivalents where C16 needs fourteen,
diverting flux here frees NADPH per acid made, which is the measurable
consequence of the switch. Downstream, palmitate falls and decanoate
rises, so ACSL1 sees less C16 while the medium-chain carnitine shuttle
and ACOT7 see more C10.

Counts. One acetyl-CoA primer, four malonyl-CoA and eight NADPH per
decanoate, giving eight NADP, five CoA and four CO2. Ten carbons: two
from the primer and two from each of four rounds. The dimer is retained.
Water and protons are buffered, as in l02_fasn.

What the lumped branch absorbs. Every acyl-FASN intermediate, the
acyl-dependent docking PMID 3805044 measured, and the competition
between chain extension and hydrolysis at each round; a run that raises
the OLAH cohort is moving that whole decision at once. The thioesterase
cohort is optional and starts empty, because this activity is
tissue-restricted and the cell has no transcription for it.

Optional context. With an acetyl-CoA and malonyl-CoA pulse, compare
palmitate, decanoate and NADPH left at 0 and 0.5 U OLAH, and follow the
C10 carnitine esters and ACOT7. Implemented from the equations and
parse-checked only. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l02_fasn import active as fasn, malonyl
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_acot7_c10 import acid as decanoate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MediumChainTermination(Component):
    source = (
        "R-HSA-5655955, OLAH Q9NV23 on the FASN P49327 dimer. Measured, "
        "PMID 627544: the purified mammary thioesterase modifies the "
        "product specificity of fatty acid synthetase, which is the whole "
        "basis for a second, shorter product from one synthase. Measured, "
        "PMID 3805044: the interaction needs acyl chains on the synthase, "
        "so the branch depends on the working synthase rather than on the "
        "free enzyme; neither paper gives a rate for the human enzyme or "
        "a partition between chain lengths. Borrowed from l02_fasn: the "
        "effective completed-chain form, linear in each input at low "
        "load, with its convention that unit stocks give one unit of "
        "reductant demand per T, which here means a coefficient of "
        "1/(8 U U U T) against its 1/(14 U U U T), since four rounds take "
        "eight NADPH rather than fourteen. Assumed: the branch is "
        "first-order in the thioesterase, so the two routes partition in "
        "proportion to OLAH, and the C10 chain is released as the free "
        "acid rather than a CoA ester, as Reactome has it. Not modeled: "
        "the other chain lengths this thioesterase family releases, the "
        "ACOT and TE domain routes to the same acid, and any effect on "
        "the dimer's own stability."
    )
    active: Stock = reads_amount(U)
    thioesterase: Stock = reads_amount(U)
    primer: Stock = reads_amount(U)
    extender: Stock = reads_amount(U)
    reductant: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(1 / (8 * U * U * U * U * T), nonnegative=True)
    chain = cycle(
        rate=activity * active * thioesterase * primer * extender * reductant,
        per_cycle=[spend(1, primer), spend(4, extender), spend(8, reductant),
                   form(8, oxidized), form(5, free), form(1, acid), form(4, gas)],
        publish_extent=True,
    )


# One new stock, declared and started here only: the thioesterase cohort.
# The FASN dimer, malonyl-CoA, acetyl-CoA, CoA, NADPH, NADP, CO2 and the
# decanoate all belong to l02_fasn, l01_naa80, l05_txnrd1, l03_bbox1 and
# l06_acot7_c10, with the policies their owners carry; malonyl-CoA gets
# its missing share in l02_fasn with this change.
olah = cell.stock(cytosol, "active_olah", U)
parts: tuple[Component, ...] = (
    MediumChainTermination(active=fasn, thioesterase=olah, primer=donor, extender=malonyl,
                           reductant=nadph, oxidized=nadp, free=coa, acid=decanoate,
                           gas=gas).named("l10b_olah_medium_chain_termination"),
    synthesis(olah, 0 * U / T,
              source="Optional tissue-restricted cohort. No transcription for this gene in this cell."),
    degradation(olah, 0.05 / T, source="Borrow the 20 T lifetime l02_fasn assumes for the dimer."),
)
start: dict[Stock, Quantity] = {olah: 0 * U}
