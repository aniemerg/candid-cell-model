"""R-HSA-1602368. Phosphatidylglycerol is hydrolyzed to 1-acyl LPG,
which makes PG a contested lipid instead of a one-way input.

What limits the step in this cell: the inner-membrane PG 34:1 pool of
l01_serac1, which SERAC1 chain exchange, CRLS1 cardiolipin formation
and tafazzin transacylation already draw on, and the membrane
phospholipase itself. What the product changes next: PG spent here is
PG that does not become cardiolipin, is not remodeled to PG 36:1 and
does not donate its sn-2 chain to tafazzin's LPA acceptor, so
cardiolipin output falls as the phospholipase rises. The lyso product
is the same 1-palmitoyl species tafazzin leaves behind, so the two
routes now feed one LPG pool, and the released 18:1 chain joins the
cytosolic oleate pool of l01_lipe.

Catalyst. Reactome lists PLA2G12A, a secreted group XIIA enzyme, as
the catalyst group. The only PG in this cell is the matrix pool at
the inner membrane, which a secreted enzyme cannot reach, so that
assignment is not used here, as l06_spla2_pe did not use it for a
surface substrate either, for a different reason. The catalyst used
instead is PNPLA8, calcium-independent phospholipase A2-gamma.
UniProt Q9NP80: a calcium-independent, membrane-bound phospholipase
of the mitochondrion membrane (PubMed 17213206, Mancuso et al.) and
the peroxisome and ER membranes; it hydrolyses saturated and
monounsaturated acyl chains at nearly equal rates from either sn-1
or sn-2 of a diacyl phospholipid (PubMed 15908428, Yan et al.) and
weakly attacks polyunsaturated chains at sn-2; in mitochondria it
releases chains from cardiolipin (PubMed 28442572, Liu et al.),
which is itself two phosphatidylglycerol units joined. PG 34:1 is
16:0 with 18:1, exactly the saturated and monounsaturated chains
that entry reports it cleaves at nearly equal rates.

What is assumed in that substitution: phosphatidylglycerol is not a
named substrate of PNPLA8 in that entry, so taking its cardiolipin
and PE activity across to the PG that cardiolipin is built from is
an assumption, replaceable by a measured PG rate or by another
mitochondrial phospholipase. The sn-2 position is taken from the
event, which names 1-acyl LPG as the product; since the enzyme
cleaves either position at nearly equal rates, the alternative
2-acyl product and its palmitate are not excluded, only unresolved.
No rate is converted from any assay. The 0.5/(U T) hydrolysis and
the reused cleavage component come from l10_abhd3, a 2 T mean wait
at unit enzyme, with water and protons implicit as there.

Also fixed at its source: the PG share in l01_serac1 was sized for
two unit demands and PG now has four, counting tafazzin and this
route, so its ceiling is raised there and the shared CDP-DAG and
stearoyl-CoA ceilings are left where they were.

Absorbed or unresolved: the PNPLA8 pool is one matrix-facing enzyme
equivalent, with its ER and peroxisomal fractions and its lysoPC
hydrolase activity left out; calcium independence means no gate is
applied; the free 18:1 chain is released to the cytosolic pool
without a transfer step across the inner membrane. LPG still has no
consumer in this cell, as l03_tafazzin left it; re-acylation back to
PG is open, not set to zero. PG 36:1 is left to SERAC1 and CRLS1.
The default cell is unchanged, since PG starts empty and the route
runs only when PG is supplied. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_lipe import oleate
from runs.contributions.l01_serac1 import pg34
from runs.contributions.l03_tafazzin import lpg
from runs.contributions.l10_abhd3 import MyristoylCleavage
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MembranePgHydrolysis(MyristoylCleavage):
    source = (
        "UniProt Q9NP80 with PubMed 15908428 and 28442572 for the "
        "chain and head-group range, PubMed 17213206 for the "
        "mitochondrial membrane. Borrow the l10_abhd3 cleavage law and "
        "its 0.5/(U T) activity, a 2 T mean wait at unit enzyme, with "
        "full eligibility for this saturated and monounsaturated "
        "substrate. One backbone per PG and one chain per release. The "
        "enzyme is retained. Water and protons implicit."
    )


enzyme = cell.stock(matrix, "inner_membrane_pnpla8", U)
parts: tuple[Component, ...] = (
    MembranePgHydrolysis(active=enzyme, pc=pg34, lyso=lpg,
                         acid=oleate).named("l05_pnpla8_pg_hydrolysis"),
    # PG keeps its one policy in l01_serac1, whose ceiling this change
    # raises. The LPG pool and the oleate pool are only formed here.
    synthesis(enzyme, 0.05 * U / T, source="Assume balanced membrane delivery, as for tafazzin."),
    degradation(enzyme, 0.05 / T, source="Borrow the 20 T lifetime used for tafazzin and CRLS1."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
