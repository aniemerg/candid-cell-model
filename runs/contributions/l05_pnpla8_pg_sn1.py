"""R-HSA-1482920. The other position: PG hydrolyzed to 2-acyl LPG,
the branch l05_pnpla8_pg named and left unresolved.

That file took the sn-2 branch of this remodelling set, PG 34:1 to
1-palmitoyl LPG and free oleate, with PNPLA8 as the catalyst in
place of the secreted enzyme Reactome lists, because the only PG in
this cell is the matrix pool at the inner membrane. The same
reasoning and the same substitution apply here and are not repeated;
read that file for the evidence and for what the substitution
assumes. PMID 20705608 is this event's reference.

The reason the branch belongs on the same enzyme: UniProt Q9NP80
reports that PNPLA8 cleaves saturated and monounsaturated acyl
chains at nearly equal rates from either sn-1 or sn-2 of a diacyl
phospholipid (PubMed 15908428, Yan et al.). PG 34:1 carries 16:0 at
sn-1 and 18:1 at sn-2, so both are chains that entry covers, and
"nearly equal rates" is taken here as equal: the same borrowed
0.5/(U T) and full eligibility as the sn-2 branch, so a supplied PG
cohort splits about evenly between the two lyso species.

What limits the step: the same inner-membrane PG 34:1, now drawn by
five demands, and the same phospholipase, which is read and retained
by both branches. What the product changes next: this branch
releases the 16:0 chain into the palmitate pool that SERAC1 chain
exchange already feeds and that CPT1, PIGW and ACSL1 draw on
through l05_pnpla2, rather than the oleate pool the sn-2 branch
feeds. So which position is cut decides which fatty acid the cell
gets back from a PG, while both cost the same PG that cardiolipin
formation, PG 36:1 remodelling and tafazzin transacylation want. The
2-acyl lyso product is counted separately from the 1-acyl one, since
re-acylation would restore a different PG species; neither has a
consumer in this cell yet, which is left open rather than set to
zero.

Also fixed at its source: the PG share ceiling in l01_serac1 goes
from four unit demands to five, counting this branch.

Absorbed or unresolved: the two branches are given equal rates, so
any real preference between the positions is not represented; a
measured ratio would replace it. As in the sn-2 branch the free
chain is released to the cytosolic pool with no transfer step across
the inner membrane, and the enzyme's ER and peroxisomal fractions
stay out. The default cell is unchanged, since PG starts empty.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_serac1 import pg34
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l05_pnpla8_pg import MembranePgHydrolysis, enzyme
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MembranePgSnOneHydrolysis(MembranePgHydrolysis):
    source = (
        "UniProt Q9NP80 with PubMed 15908428: cleavage from sn-1 or "
        "sn-2 at nearly equal rates for saturated and monounsaturated "
        "chains, taken as equal. Inherits the l10_abhd3 cleavage law "
        "and the 0.5/(U T) activity of the sn-2 branch. One backbone "
        "per PG, one 16:0 chain released, enzyme retained."
    )


lyso = cell.stock(matrix, "inner_membrane_lpg_18_1", U)
parts: tuple[Component, ...] = (
    MembranePgSnOneHydrolysis(active=enzyme, pc=pg34, lyso=lyso,
                              acid=palmitate).named("l05_pnpla8_pg_sn1_hydrolysis"),
    # PG keeps its one policy in l01_serac1, whose ceiling this change
    # raises again. The enzyme is read, not drawn. The new lyso pool is
    # only formed here and the palmitate pool keeps its owner's policy.
)
start: dict[Stock, Quantity] = {lyso: 0 * U}
