"""R-HSA-8869568. Nucleophosmin binds the AP-2alpha homodimer.

Liu 2007 (PMID 17318229, retinoic acid induced differentiation)
reports that AP-2alpha forms a complex with nucleophosmin, that
the complex is recruited to certain retinoic acid responsive
promoters through the AP-2alpha consensus sequence, including the
nucleophosmin gene itself, and that nucleophosmin acts there as a
corepressor that engages histone deacetylases. Knocking it down
relieves the repression. No affinity, stoichiometry or rate is
given.

Model the association. One shuttling NPM1 of l05_nmd3 and one
AP-2alpha homodimer of l07_tfap2a form a reversible complex. Every
AP-2alpha element in the cell so far is an activating one: the
RB1 footprint at CDH1 and the TGFA, ESR1 and CGA elements. The
complex is the repressive form, so it is not admitted to those.
A dimer held by NPM1 is therefore a dimer those elements do not
get, and their outputs fall. That is the consequence carried here.

Both partners are optional and absent by default, so which limits
depends on the two supplies. Each complex also withholds one NPM1
from late pre-60S export, the SURF6, DDX31, NPM3, CENPW and RPS9
contacts and its own free loss, and two AP-2alpha from dimer
dissociation and so from monomer turnover.

Not built. Recruitment of the complex to repressed promoters
(R-HSA-8869558, R-HSA-8869566) needs a target. The one named in
the abstract is the NPM1 gene, which this cell holds only as an
optional supply. Deacetylase engagement there is likewise left
out. Whether retinoic acid is needed for the association itself is
not stated, so no ligand gate is applied. NPM1 is counted as one
effective unit, not as its oligomer.

Conditional on AP-2alpha and shuttling NPM1. At matched AP-2alpha
supply compare CDH1, TGFA, ESR1 and CGA outputs and pre-60S export
with and without NPM1. Count two AP-2alpha and one NPM1 per
complex. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_nmd3 import npm1
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_tfap2a import dimer
from runs.nuclear_inventory import cell, nucleus


class CorepressorPair(NucleosomeContact):
    source = (
        "PMID 17318229 for the complex. One NPM1 unit per homodimer. "
        "Assume 1/(U T) capture and 2 T residence, the scale used for "
        "the other AP-2alpha contacts. Release returns both intact."
    )


held = cell.stock(nucleus, "tfap2a_homodimer_npm1", U)
# The dimer and shuttling NPM1 each have one policy with their owners
# (l07_tfap2a, l05_rps9). Release here and the HSPD1 promoter contact
# of l04_hspd1_npm1 both draw the complex, so its one policy sits here.
parts: tuple[Component, ...] = (
    CorepressorPair(reader=npm1, free=dimer, bound=held).named("l07b_tfap2a_npm1_pair"),
    RemodelerAccess(pool=held).named("l07b_tfap2a_npm1_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
