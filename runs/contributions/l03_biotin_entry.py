"""GP-P05165-0004658. Biotin reaches the matrix, so PCCA can be biotinylated.

PMID 6765947 is the primary evidence for human propionyl-CoA
carboxylase activity (GO:0004658) behind this annotation. The reaction
is already in l10_propionyl, PCCB hexamer assembly with alpha
recruitment in l03_pccb, and biotinylation of apo PCCA by matrix HLCS
in l03_hlcs. The step missing is the one before all of them: matrix
biotin had no source at all, so HLCS could not act and the assembled
holoenzyme could only be supplied as a start amount.

Here cytosolic biotin, which l10_biocytin releases from biocytin
through BTD, crosses into the matrix. The human mitochondrial biotin
carrier is not identified, so this is one effective permeation in both
directions, not a named transporter: unknown carrier, not zero flux.

Another component sees a route from vitamin to carboxylase. Biotin
that reaches the matrix lets HLCS make biotinylated PCCA, which with
the PCCB hexamer gives holoenzyme, which carboxylates propionyl-CoA
toward succinyl-CoA. Cytosolic HLCS and apo ACC2 draw on the same
cytosolic biotin, so matrix entry competes with fatty acid synthesis
control. Both biotin pools start empty and nothing supplies the
cytosolic one in the reference cell, so the default state is
unchanged; the route runs once BTD and biocytin are supplied.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_hlcs import biotin as inside
from runs.contributions.l06_hlcs_acc2 import biotin as outside


class BiotinPermeation(Component):
    source = (
        "Assumed. No human mitochondrial biotin carrier is established "
        "and no flux was measured, so use one symmetric 0.1/T effective "
        "permeation, a 10 T equilibration, slower than the 1/T transfer "
        "steps of l03_hlcs. Equal effective volumes, as for the other "
        "matrix exchanges. No counter-substrate and no energy debit."
    )
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    permeability = parameter(0.1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=permeability * outside, publish_total=True)
    leave = flow(source=inside, target=outside, rate=permeability * inside, publish_total=True)


parts: tuple[Component, ...] = (
    BiotinPermeation(inside=inside, outside=outside).named("l03_biotin_matrix_permeation"),
)
# Cytosolic biotin keeps its policy with its owner in l06_hlcs_acc2 and
# matrix biotin is drawn only by HLCS in l03_hlcs. Illustrative: pulse
# biocytin with BTD present and compare biotinylated PCCA, assembled PCC
# and succinyl-CoA against apo ACC2 loading.
start: dict[Stock, Quantity] = {}
