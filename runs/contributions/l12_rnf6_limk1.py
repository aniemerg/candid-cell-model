"""Q9Y252 to P53667. RNF6 sets LIMK1 levels, and cofilin responds.

PMID 16204183 (Tursun et al., Genes Dev 2005;19:2307-2319) is the record
behind this signed edge and it names the step: the RING finger ubiquitin
ligase Rnf6 binds LIM kinase 1, polyubiquitinates it and targets it for
proteasomal degradation, which is how local LIMK1 levels are set in
axonal growth cones. The negative sign is therefore proteolysis, not
inhibition of the kinase, and it needed resolving: a signed edge alone
fixes neither contact nor context nor rate.

Locations reconciled. UniProt places RNF6 in the nucleus and LIMK1 in
the cytoplasm, and l09_rnf6 is explicitly restricted to the nuclear
androgen receptor pool. The source works in growth cones, so this module
declares a separate cytoplasmic RNF6 cohort rather than reaching into
that nuclear stock, the same separation l12_ofd1 makes against the
centriolar OFD1 of l12_c2cd3. The two cohorts share no stock, and the
nuclear route is untouched.

What changes for a downstream partner of LIMK1. l12_rock2 owns both
LIMK1 states and keeps the total kinase fixed; nothing retires LIMK1 in
this cell. Here cytoplasmic RNF6 tags inactive LIMK1 with one charged
ubiquitin package from the shared cytosolic donor of l09_fem1a, the
tagged kinase takes a proteasome slot from the shared capacity of
l09_turnover and is processed to peptide equivalents. So less LIMK1 is
left for ROCK2 to phosphorylate at Thr508, less active LIMK1 marks
cofilin Ser3 in l12_limk1, more free cofilin remains, and the cofilin-
driven release of filament to the ACTB monomer pool rises, with TESK1
and SSH1 seeing the same cofilin pools. The tagged kinase and the
proteasome slot it occupies are counted once each toward LIMK1 and
toward the shared proteasome capacity.

Values. Measured in the source: the Rnf6-LIMK1 contact, the
polyubiquitination, the proteasome dependence and the effect on local
LIMK1 levels and neurite outgrowth. Not in it: any rate, chain length,
or which LIMK1 state is the substrate. Borrowed: Tagging from l09_spop
at its 1/(U^2 T) commitment, Delivery from l09_erad at 0.5/(U T) and
Process from l09_turnover, the same chain l09_kbtbd7 uses for its
cytosolic CRL3 client, and a 0.1/T idle ligase lifetime from the nuclear
RNF6 cohort. Assumed: that the inactive pool is the substrate, which
keeps the active kinase doing its one job and is the conservative choice
since the paper does not separate the states; that one package per
client is enough for commitment; and an effective supply for the
cytoplasmic cohort, because no Translation in this cell makes RNF6 and
its growth-cone amount is unknown, not zero.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_rock2 import limk
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GrowthConeTagging(Tagging):
    source = (
        "PMID 16204183: Rnf6 binds and polyubiquitinates LIMK1 and "
        "targets it for proteasomal degradation. Direction only; no "
        "rate is taken from it. Keep the l09_spop 1/(U^2 T) commitment "
        "and one charged package per client, as in the cytosolic CRL3 "
        "route of l09_kbtbd7. Chain length and multivalency stay pooled "
        "in that coefficient. The ligase is retained and keeps tagging."
    )


ligase = cell.stock(cytosol, "growth_cone_rnf6", U)
tagged = cell.stock(cytosol, "rnf6_tagged_limk1", U)
busy = cell.stock(cytosol, "proteasome_limk1", U)
products = cell.stock(cytosol, "limk1_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    GrowthConeTagging(ligase=ligase, donor=donor, client=limk,
                      tagged=tagged).named("l12_rnf6_tag_limk1"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l12_deliver_limk1"),
    Process(bound=busy, free=free, products=products).named("l12_process_limk1"),
    Access(pool=ligase).named("l12_growth_cone_rnf6_access"),
    Access(pool=tagged).named("l12_tagged_limk1_access"),
    synthesis(ligase, 0 * U / T, source=(
        "Optional cytoplasmic RNF6 cohort, off by default. No Translation "
        "makes RNF6 in this cell and the growth-cone amount is unknown, "
        "not zero. Separate from the nuclear pool of l09_rnf6."
    )),
    degradation(ligase, 0.1 / T, source=(
        "Borrow the 10 T idle ligase lifetime used for the nuclear RNF6 "
        "cohort in l09_rnf6. Not a measured RNF6 half-life."
    )),
)
# inactive_limk1 is spent by ROCK2 activation in l12_rock2 and by this
# tagging, so its owner now carries the one allocation policy for it.
# The cytosolic donor and the proteasome capacity keep their own owners.
# Compare active LIMK1, marked cofilin and filament release to monomer
# across cytoplasmic RNF6 at fixed ROCK2 and cofilin.
start: dict[Stock, Quantity] = {s: 0 * U for s in (ligase, tagged, busy, products)}
