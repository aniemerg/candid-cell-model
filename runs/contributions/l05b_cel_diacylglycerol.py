"""R-HSA-192430. The triacylglycerol cut by CEL is already in the cell,
so this deepens the next cut by the same enzyme: the diacylglycerol it
leaves behind becomes the 2-monoacylglycerol the rest of the cell uses.

Event: Reactome human release 99, R-HSA-192430, triacylglycerol
digestion by CEL (P19835), reference PMID 7350912 (Lombardo, Guy and
Figarella 1980, Biochim Biophys Acta: purification and characterization
of the carboxyl ester hydrolase of human pancreatic juice; its companion
PMID 7350913 covers the cholesterol ester branch used in
l05b_cel_sterol_ester). Not duplicated here: l11_cel already hydrolyzes
one accessible palmitoyl ester of an external triacylglycerol, releasing
palmitate and leaving external diacylglycerol, and it owns the enzyme's
one supply and one loss. That residue had no consumer, and the
2-monoacylglycerol l05b_cel_monoacylglycerol digests had no producer.
This closes that gap with the same enzyme's next cut.

Measured. PMID 2318975 (Bernback, Blackberg and Hernell 1990, J Clin
Invest 85:1221-6): with colipase-dependent lipase, bile salt-stimulated
lipase, the same gene product as pancreatic CEL, contributes to
digesting di- and triacylglycerol as well as monoacylglycerol, and
needs bile salt present. So the limiting inputs for this step are the
diacylglycerol the upstream cut supplies and the luminal bile salt that
activates the enzyme, both of which are stocks here.

Assumed, and replaceable: the tracer. l11_cel assumes an exposed
palmitoyl ester, so this follows a dietary triacylglycerol with
palmitoyl esters at the outer positions and oleoyl at sn-2, the common
arrangement for dietary fat. The first cut takes one palmitate (l11_cel)
and this cut takes the second, leaving 2-oleoylglycerol, which is the
isomer l06_gpr119 insists on for its agonist. CEL is not positionally
specific, so some turnovers would instead leave a 1-monoacylglycerol;
that branch ratio is not resolved, and one isomer is carried as the
tracer. Across the three steps one triacylglycerol tracer yields two
palmitate, one oleate and one glycerol, so the acyl count closes.

What another component sees. The product is both a signal and a
substrate. As a signal it occupies GPR119 (l06_gpr119), raising Gs
exchange, cAMP and the amplified GIP release in l05_progip. As a
substrate it is what l05b_cel_monoacylglycerol finishes into glycerol
and oleate. One enzyme therefore makes the lipid sensing ligand at this
step and clears it at the next, and which way the pool moves depends on
how much accessible diacylglycerol and active CEL are present. The
palmitate released here joins the l08_fabp1 bath, as in l11_cel.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05b_cel_sterol_ester import luminal_bile
from runs.contributions.l06_gpr119 import lipid as luminal_2og
from runs.contributions.l08_fabp1 import bath
from runs.contributions.l11_cel import dag, enzyme


class DiacylglycerolDigestion(Component):
    source = (
        "R-HSA-192430 and PMID 2318975 for this enzyme acting on "
        "diacylglycerol; PMID 7350912 for the broad carboxyl ester "
        "hydrolase activity of the purified human enzyme. Borrowed from "
        "l11_cel, the owner of the external active CEL pool: 1/(U T) "
        "activity and a 1 T mean wait at unit active enzyme, so the "
        "glyceride cuts share one scale. The relative rates of the "
        "tri-, di- and monoacylglycerol branches are not resolved in "
        "these sources. Borrowed from l05b_cel_sterol_ester: the bile "
        "salt gate and its 1 U midpoint, read from the one luminal bile "
        "salt pool, with no bile-salt-free floor; U is arbitrary, so no "
        "millimolar figure is claimed. The denominator cannot vanish: "
        "half is 1 U. Water and protons buffered, and the bile salt is "
        "an activator that is not consumed. What the effective form "
        "absorbs: the enzyme is read and never occupied, as in l11_cel, "
        "so the substrates do not compete for CEL here and no "
        "enzyme-substrate complex is counted; interfacial binding and "
        "micellar presentation sit inside the gate. One ester bond per "
        "turnover gives one monoacylglycerol and one palmitate."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    residue: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=activity * enzyme * substrate * activator / (half + activator),
        per_cycle=[spend(1, substrate), form(1, residue), form(1, acid)],
        publish_extent=True,
    )


# No new stock. The external diacylglycerol and the enzyme keep their
# owner (l11_cel), the 2-oleoylglycerol pool l06_gpr119, the palmitate
# bath l08_fabp1 and the luminal bile salt l05b_cel_sterol_ester. This is
# the only component that draws on the diacylglycerol, and the bile salt
# is read, not spent, so no policy is added to another module's stock.
parts: tuple[Component, ...] = (
    DiacylglycerolDigestion(
        enzyme=enzyme, substrate=dag, activator=luminal_bile,
        residue=luminal_2og, acid=bath,
    ).named("l05b_cel_diacylglycerol_hydrolysis"),
)
# To exercise the chain, pulse the l11_cel accessible triacylglycerol with
# external active CEL and canalicular taurocholate, and watch the
# 2-oleoylglycerol pool rise from this cut and then fall as
# l05b_cel_monoacylglycerol finishes it. With the bile salt supply off
# neither cut proceeds and the residue stays as diacylglycerol.
start: dict[Stock, Quantity] = {}
