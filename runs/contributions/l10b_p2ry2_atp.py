"""R-HSA-9860787. P2RY2 binds extracellular ATP, the ligand l06_p2ry2
assumed away, and takes it from the P2X1 channel to do so.

Reactome places this in the high-laminar-flow pathway, where flow makes
endothelial cells release ATP that acts back on P2RY2. l06_p2ry2 holds
the receptor and runs its Gq route on UTP, with the explicit assumption
that ATP is absent outside. That assumption is what this removes.

What was measured. Nicholas et al. 1996 (Mol Pharmacol 50:224-9, PMID
8700127) compared three phospholipase C-activating P2 receptors and
identified P2Y2 as the ATP- and UTP-specific one, against a UTP-selective
and a UDP-selective receptor, so for this receptor the two nucleotides
are the pair that matters and neither is the odd one out. Erb et al. 1995
(J Biol Chem 270:4185-8, PMID 7876172) mapped agonist potency and
specificity of the P2U purinoceptor to positively charged residues in
transmembrane helices 6 and 7, which is the structural basis for that
dual specificity but gives no constant usable here.

Which free partner becomes limiting, and what sees it. Two at once.
Extracellular ATP, which l06_p2rx1 already spends to gate the P2X1
channel and its sodium flux, so the metabotropic and ionotropic arms of
purinergic signalling now draw on one released-nucleotide pool and that
pool gets its share in its owner's file. And the free surface receptor,
which UTP also engages, so the two nucleotides compete for one receptor
and that pool gets its share in l06_p2ry2. Downstream, this occupied
state drives the same Gq route: PLC-beta cleaving PIP2 to DAG and IP3,
shared with BDKRB2 and MCHR2 occupancy, so IP3 release and DGKA demand
rise from a second ligand. The occupied receptor is also what the
Ser241 phosphorylation of l10b_pdpk1_s241 reads as the flow context, so
released ATP now reaches PDK1, AKT and eNOS by the route Reactome places
it on; that module reads the UTP-bound state, and this one is its
counterpart, which a later change could pool.

The Gq form. The receptor's own component scales its PLC contribution by
the increment that occupancy adds to a saturating response already
carrying the other Gq receptors. This branch reuses that form unchanged
and adds the UTP-bound state of the same receptor to its denominator, so
the two nucleotide-bound states do not each claim a full response. The
reverse, adding this state to the UTP branch's denominator, would need a
matching change in the other module and is left to its owner.

Counts. Free plus ATP-bound plus UTP-bound receptor is conserved, and
free plus bound ATP is conserved, as in the UTP branch. One PIP2 gives
one DAG and one IP3.

Optional context. With external ATP supplied, compare IP3 and DAG from
the ATP and UTP branches at fixed receptor, follow P2X1 sodium entry as
the two receptors compete for the nucleotide, and follow active PDK1 and
eNOS Ser1177. Implemented from the equations and parse-checked only. No
run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, reads_amount, spend
from runs.contributions import l05_bdkrb2 as b
from runs.contributions.l01_mchr2 import bound as mch
from runs.contributions.l06_p2ry2 import UridineResponse, bound as utp_bound, free as receptor
from runs.contributions.l06_p2rx1 import atp as outside_atp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdenineResponse(UridineResponse):
    source = (
        "R-HSA-9860787, P2RY2 P41231. Measured, PMID 8700127: P2Y2 is the "
        "ATP- and UTP-specific receptor of the three PLC-activating P2 "
        "receptors compared there, which is why the same 1/(U T) capture "
        "and 0.5/T release the UTP branch borrowed from MCHR2 are reused "
        "here unchanged rather than scaled; that paper reports selectivity "
        "between receptors, not an affinity for either nucleotide at this "
        "one. Measured, PMID 7876172: transmembrane 6 and 7 basic residues "
        "set agonist potency and specificity, which supports one site "
        "serving both nucleotides and so one shared free-receptor pool. "
        "Inherited from l06_p2ry2: reversible 1:1 engagement, the closed "
        "receptor pulse, and the effective Gq coupling with its 1 U "
        "half-response, with the UTP-bound state added to the occupancy "
        "denominator so the two bound states share one response. Assumed: "
        "equal efficacy of the two nucleotides at the Gq step, and that "
        "the released nucleotide stays at the surface interface, as the "
        "UTP branch assumes. Not modeled: hydrolysis of the released ATP "
        "by ectonucleotidases, desensitization, and the ADP and UDP "
        "products that other P2Y receptors would read."
    )
    other: Stock = reads_amount(U)
    _base = 1 * U + UridineResponse.kinins + UridineResponse.melanin_concentrating + other
    _increment = (1 * U) / _base * UridineResponse.engaged / (_base + UridineResponse.engaged)
    cleave = cycle(
        rate=b.response.activity * UridineResponse.plc * UridineResponse.lipid * _increment,
        per_cycle=[spend(1, UridineResponse.lipid), form(1, UridineResponse.dag),
                   form(1, UridineResponse.ip3)],
        publish_extent=True,
    )


# One new stock, declared and started here only: the ATP-bound receptor.
# The free receptor and the UTP-bound state belong to l06_p2ry2, the
# extracellular ATP to l06_p2rx1, and PLC-beta, PIP2, DAG and IP3 to
# l05_bdkrb2. Both contested pools get their share in their own owners'
# files with this change. The new state is spent only by its release.
engaged = cell.stock(cytosol, "atp_p2ry2", U)
parts: tuple[Component, ...] = (
    AdenineResponse(receptor=receptor, ligand=outside_atp, engaged=engaged, other=utp_bound,
                    kinins=b.occupied, melanin_concentrating=mch, plc=b.plc, lipid=b.pip2,
                    dag=b.dag, ip3=b.ip3).named("l10b_p2ry2_atp_response"),
)
start: dict[Stock, Quantity] = {engaged: 0 * U}
