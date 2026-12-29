"""SLC5A8 lets iodide out of the thyrocyte down its gradient, on the
same surface cohort that symports pyruvate (R-HSA-429767, Reactome
human release 99, "Passive I- efflux mediated by SLC5A8").

What limits it, and what the product goes on to do. The limiting
partner is the transporter cohort itself, and it is already spoken for:
l11_smct1 declares one surface SLC5A8 pool and uses it to bring
pyruvate in with two sodium ions, feeding the pyruvate that reaches
PDH. This reaction uses the same protein, so iodide efflux and
monocarboxylate uptake draw on one cohort, and raising either demand
lowers the other. On the product side the cell already holds the whole
route: NIS brings iodide in across the basolateral membrane
(l11_nis), CLN7 competes for it from the lysosome (l08_cln7), pendrin
carries it into the follicular lumen (l08_pendrin), and TPO organifies
lumenal iodide onto thyroglobulin tyrosines to make
monoiodotyrosine and diiodotyrosine (l06_tpo). Apical exit had exactly
one route. This adds the second, so the iodide delivered here is
iodide TPO can organify, and the cytosolic pool it comes from is the
one pendrin and CLN7 are also drawing on.

Passive, so the gradient is the other thing that limits it. Reactome
names the reaction passive and gives it no coupled ion, which is the
substantive difference from everything else SLC5A8 does: the symport in
l11_smct1 is driven by two sodium ions and this is not. It is written
with the same downhill helper l08_glut1 supplies and l08_cact_uniport
uses, so the net flux is whatever the standing cytosolic and
follicular amounts make it and no stock allocation can reverse it.
With equal amounts on the two sides there is no flux at all, which is
the honest statement of a passive route.

Evidence, and a contested assignment stated plainly. PMID 12107270
(Rodriguez et al. 2002) is the event's single reference and the origin
of the apical iodide transporter assignment for SLC5A8 in thyrocytes.
Since then the protein has been characterised chiefly as the
sodium-coupled monocarboxylate transporter SMCT1, which is what
l11_smct1 models from its own IDA evidence, and the iodide role has not
been as well replicated. So this route is implemented as what Reactome
curates -- a conditional alternative on a protein whose main job is
elsewhere -- and not as an established flux. Nothing downstream is
claimed for it beyond the organification the cell already runs. No
rate, permeability or selectivity ratio is reported in the event, so
the permeability is assumed, set at 0.1/(U T), a tenth of the
monocarboxylate scale the same cohort runs at, which puts the
contested route well below the established one at matched occupancy.
That single coefficient absorbs the membrane potential, any
stoichiometry the reaction might really have, and the apical surface
fraction. It is the first thing to change if the assignment is
confirmed or dropped: at zero this module moves nothing and the cell is
as it was.

What changes over time, and the opposing changes. Cytosolic iodide
falls while follicular iodide rises whenever the cytosol is the fuller
side, and the reverse when the lumen is, since one permeability serves
both directions. Nothing else is consumed: no sodium, no ATP, and the
transporter is read and retained.

Ownership: l11_smct1 keeps the transporter, its supply and its loss;
l08_cln7 keeps the cytosolic iodide pool and l08_pendrin its policy and
the follicular pool; this module declares nothing and owns only the two
passage flows.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_cln7 import iodide
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l08_pendrin import lumen_i
from runs.contributions.l11_smct1 import active


class IodidePassage(Component):
    """Net downhill iodide movement on the SLC5A8 cohort.

    Both directions share one permeability, so equal amounts give no
    flux. The transporter is read and retained; no ion is coupled.
    """

    source = (
        "R-HSA-429767, passive efflux with no coupled ion, from "
        "PMID 12107270, the apical iodide transporter assignment for "
        "SLC5A8 in thyrocytes. No rate is reported. Assume 0.1/(U T) "
        "per surface U, a tenth of the monocarboxylate symport scale "
        "the same cohort runs at in l11_smct1, keeping this contested "
        "route below the established one. Voltage implicit; the "
        "downhill helper of l08_glut1 prevents reversal by allocation."
    )
    transporter: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _scale = permeability * transporter
    efflux = flow(source=cyt, target=lumen,
                  rate=_scale * downhill.of(cyt, lumen), publish_total=True)
    influx = flow(source=lumen, target=cyt,
                  rate=_scale * downhill.of(lumen, cyt), publish_total=True)


# No new stock: the transporter and both iodide pools are declared
# elsewhere, so nothing starts here.
parts: tuple[Component, ...] = (
    IodidePassage(transporter=active, cyt=iodide, lumen=lumen_i).named("l08_slc5a8_iodide_passage"),
)
# Illustrative: with NIS supplying cytosolic iodide, compare follicular
# iodide, MIT and DIT with this route open and closed, and against
# varying pendrin, then add an external pyruvate pulse to see the two
# demands on one SLC5A8 cohort. Count each iodide once across outside,
# cytosolic, lysosomal, follicular and organified forms.
start: dict[Stock, Quantity] = {}
